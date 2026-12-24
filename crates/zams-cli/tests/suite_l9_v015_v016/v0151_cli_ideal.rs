//! Cross-command regressions for the v0.15.1 CLI execution plan.
#![forbid(unsafe_code)]
#[path = "../support/analysis_command.rs"]
mod analysis_command;
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{fs, path::PathBuf, process::Command};

struct Bench(PathBuf);
impl Bench {
    fn new() -> Self {
        Self(test_dir::create("ideal-cli"))
    }
    fn write(&self, path: &str, body: impl AsRef<[u8]>) {
        fs::write(self.0.join(path), body).unwrap();
    }
    fn deck(&self, body: &str) {
        self.write("case.ckt", format!("fixture\n{body}\n.end\n"));
    }
    fn text(&self, path: &str) -> String {
        fs::read_to_string(self.0.join(path)).unwrap()
    }
    fn run(&self, args: &[&str], ok: bool) -> (String, String) {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .env_remove("ZAMS_NGSPICE_COMPAT")
            .args(analysis_command::args(args[0]))
            .args(&args[1..])
            .output()
            .unwrap();
        let stdout = String::from_utf8(output.stdout).unwrap();
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert_eq!(output.status.success(), ok, "{args:?}\n{stdout}\n{stderr}");
        (stdout, stderr)
    }
    fn ok(&self, args: &[&str]) -> String {
        self.run(args, true).0
    }
    #[cfg(unix)]
    fn compile(&self, name: &str, source: &str) {
        self.write("fixture.c", source);
        let mocks = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
        assert!(Command::new("cc")
            .current_dir(&self.0)
            .args(["-shared", "-fPIC", "-I"])
            .arg(mocks)
            .args(["fixture.c", "-lm", "-o", name])
            .status()
            .unwrap()
            .success());
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
const DIVIDER: &str = "V1 in 0 2 AC 1\nR1 in out 1k\nR2 out 0 1k";

#[test]
fn additive_saves_and_device_observables_are_bound_at_the_card() {
    let b = Bench::new();
    for card in [
        ".save v(out)",
        ".print tran v(out)",
        ".probe tran v(out)",
        ".control\nsave v(out)\nrun\n.endc",
    ] {
        b.deck(&format!(
            "{DIVIDER}\n.option savecurrents\n.tran 1n 3n\n{card}"
        ));
        b.ok(&["-b", "case.ckt", "--raw-ascii"]);
        let raw = b.text("case.raw");
        assert!(
            raw.contains("v(out)") && raw.contains("i(v1)") && !raw.contains("v(in)"),
            "{raw}"
        );
    }
    b.deck(&format!(
        "{DIVIDER}\n.option savecurrents\n.save all @r1[i]\n.op\n.tran 1n 2n"
    ));
    b.ok(&["case.ckt", "-o", "data.csv"]);
    let data = b.text("data.csv");
    for key in ["v(out)", "v(in)", "i(v1)", "i(@r1[i])"] {
        assert_eq!(data.matches(key).count(), 1, "{data}");
    }
    assert!(data.contains("0.001"), "{data}");
    b.deck(&format!(
        "{DIVIDER}\n.save @r1[nonexistent]\n.op\n.tran 1n 2n"
    ));
    for args in [
        &["-b", "case.ckt"][..],
        &["sim", "case.ckt"],
        &["op", "case.ckt"],
    ] {
        let err = b.run(args, false).1;
        assert!(
            err.contains("case.ckt:5") && err.contains("nonexistent"),
            "{err}"
        );
    }
}

#[test]
fn standalone_waveform_sinks_share_device_bindings() {
    let b = Bench::new();
    b.deck(&format!(
        "{DIVIDER}\n.dc V1 0 2 1\n.ac lin 2 1 2\n.tran 1n 3n\n.save v(out) @r1[i]"
    ));
    for command in ["sim", "dc", "ac"] {
        b.ok(&[command, "case.ckt", "--raw-out", "data.raw", "--raw-ascii"]);
        let raw = b.text("data.raw");
        assert!(
            raw.contains("v(out)") && raw.contains("i(@r1[i])") && !raw.contains("v(in)"),
            "{command} {raw}"
        );
    }
}

#[test]
fn scoped_step_rejects_phantom_axes_but_accepts_free_expressions() {
    let b = Bench::new();
    for name in ["rv_typo", "private"] {
        b.deck(&format!(".param rv=2k\n.subckt cell p params: private=1k\nRload p 0 {{private}}\n.ends\nV1 in 0 1\nX1 in cell\n.step param {name} list 1 2\n.op"));
        let err = b.run(&["case.ckt"], false).1;
        assert!(
            err.contains(name) && err.contains("case.ckt:8") && err.contains(".step"),
            "{err}"
        );
        if name == "private" {
            assert!(err.contains(".subckt cell"), "{err}");
        }
    }
    b.deck(".step param drive list 1 2\nV1 in 0 {drive}\n.op");
    assert!(b
        .ok(&["dc", "case.ckt", "--probe", "v(in)"])
        .contains("2,2"));
}

#[test]
fn ordered_batch_executes_transfer_sensitivity_and_fourier() {
    let b = Bench::new();
    b.deck("V1 in 0 SIN(0 1 1k)\nR1 in out 1k\nR2 out 0 1k\n.op\n.tf v(out) V1\n.sens v(out)\n.tran 10u 2m\n.four 1k v(out)");
    let result = b.ok(&["-b", "case.ckt", "--json", "--raw-ascii"]);
    let mut rest = result.as_str();
    for kind in ["op", "tf", "sens", "tran", "four"] {
        rest = rest
            .split_once(&format!(r#""analysis":"{kind}""#))
            .unwrap_or_else(|| panic!("{result}"))
            .1;
    }
    assert!(
        result.contains(r#""gain":0.5"#) && result.contains("thd_percent"),
        "{result}"
    );
    assert_eq!(b.text("case.raw").matches("Plotname:").count(), 5);
    b.deck("* stability\nV1 in out 0\nR1 in 0 1k\nR2 out 0 1k\n.stb v1 lin 1 1 1");
    b.ok(&["case.ckt"]);
    for bad in [
        ".pz out 0 in 0 vol pz",
        ".control\nac lin 1 1 1\nmeas tran bad max v(out)\n.endc",
    ] {
        b.deck(&format!("{DIVIDER}\n.op\n{bad}"));
        let err = b.run(&["case.ckt"], false).1;
        assert!(
            err.contains("batch analysis") || err.contains("matching analysis"),
            "{err}"
        );
    }
    b.deck(&format!(
        "{DIVIDER}\n.op\n.control\nmeas dc bad max v(out)\nop\n.endc"
    ));
    assert!(b.run(&["case.ckt"], false).1.contains("must follow"));
}

#[test]
fn incompatible_time_sinks_fail_before_circuit_build() {
    let b = Bench::new();
    for card in [".ac lin 2 1 2", ".dc V1 0 2 1"] {
        b.deck(&format!("pre_osdi missing.osdi\n{DIVIDER}\n{card}"));
        for file in ["bad.zwf", "bad.fst", "bad.vcd"] {
            let err = b.run(&["case.ckt", "-o", file], false).1;
            assert!(
                err.contains(".tran") && err.contains(file) && !err.contains("missing.osdi"),
                "{err}"
            );
            assert!(!b.0.join(file).exists());
        }
    }
}

#[test]
fn unresolved_measurements_publish_every_result_before_failure() {
    let b = Bench::new();
    for (analysis, card) in [
        ("dc", ".dc V1 0 2 1"),
        ("ac", ".ac lin 2 1 2"),
        ("tran", ".tran 1n 3n"),
    ] {
        b.deck(&format!("{DIVIDER}\n{card}\n.meas {analysis} absent find v(out) at=99\n.meas {analysis} peak max v(out)"));
        for file in ["data.raw", "data.json", "data.csv"] {
            let (out, err) = b.run(&["case.ckt", "--json", "-o", file], false);
            assert!(
                out.contains(r#""absent":null"#)
                    && out.contains(r#""peak":"#)
                    && err.contains("absent"),
                "{out} {err}"
            );
            assert!(b.0.join(file).metadata().unwrap().len() > 0);
            if file.ends_with("json") {
                assert_eq!(b.text(file), out);
            }
        }
        let args = if analysis == "tran" {
            b.run(&["case.ckt", "-o", "data.zwf"], false);
            assert!(b
                .ok(&["wave", "query", "data.zwf", "--probe", "v(out)"])
                .contains("v(out)"));
            vec!["sim", "case.ckt", "--json-out", "-", "--raw-out", "sim.raw"]
        } else {
            vec![
                analysis,
                "case.ckt",
                "--format",
                "json",
                "--raw-out",
                "sim.raw",
            ]
        };
        let (out, err) = b.run(&args, false);
        assert!(
            out.contains(r#""absent":null"#)
                && out.contains("measurement_diagnostics")
                && err.contains("peak ="),
            "{out} {err}"
        );
        assert!(b.0.join("sim.raw").metadata().unwrap().len() > 0);
    }
}

#[test]
fn sweep_coordinates_survive_json_csv_and_zwf() {
    let b = Bench::new();
    b.deck(".param rv=1k\n.step param rv list 1k 2k\nI1 0 out 1m\nRload out 0 {rv}\n.tran 1n 2n");
    let result = b.ok(&["case.ckt", "--json", "-o", "data.csv"]);
    for value in ["1000", "2000"] {
        assert!(
            result.contains(&format!("\"coordinates\":{{\"rv\":{value}")),
            "{result}"
        );
    }
    let data = b.text("data.csv");
    assert!(
        data.starts_with("rv,time_s,v(out)\n1000,") && data.contains("\n2000,"),
        "{data}"
    );
    assert_eq!(data.matches("time_s").count(), 1);
    b.ok(&["case.ckt", "-o", "data.zwf"]);
    let out = b.ok(&[
        "wave", "export", "data.zwf", "--format", "csv", "--probe", "v(out)",
    ]);
    assert!(out.contains("rv") && out.contains("2000"), "{out}");
}

#[test]
fn canonical_pex_blocks_are_unique_and_internal_parallel_elements_survive() {
    let b = Bench::new();
    for (file, valid, duplicate, first, second) in [
        (
            "n.spef",
            "*R_UNIT 1 OHM\n*NAME_MAP\n*1 OUT\n*D_NET *1 0\n*RES\n1 out n 3\n2 out n 4\n*END\n",
            "*D_NET out 0 *END",
            4,
            9,
        ),
        (
            "n.dspf",
            "*|NET OUT 0\nR1 out n 3\nR2 out n 4\n",
            "*|NET out 0",
            1,
            4,
        ),
    ] {
        let args = ["rc", "--netlist", file];
        b.write(file, valid);
        assert!(b.ok(&args).contains("resistors=2"));
        b.write(file, format!("{valid}{duplicate}"));
        let err = b.run(&args, false).1;
        for word in [
            "duplicate".into(),
            format!("line {first}"),
            format!("line {second}"),
        ] {
            assert!(err.contains(&word), "{err}");
        }
    }
}

#[test]
fn source_encoding_is_shared_by_decks_pwl_touchstone_and_pex() {
    let b = Bench::new();
    b.write("wave.dat", b"\xef\xbb\xbf0 0\n1n 1 # 25\xb0C\n");
    b.write("case.ckt",b"\xef\xbb\xbffixture 10\xb5F\nV1 in 0 PWL FILE=wave.dat\nR1 in 0 1k\n.tran 0.5n 1n\n.save v(in)\n");
    assert!(b.ok(&["sim", "case.ckt"]).contains("v(in)"));
    b.write("net.dspf", b"\xef\xbb\xbf* 25\xb0C\nR1 n 0 1k\n");
    assert!(b
        .ok(&["rc", "--netlist", "net.dspf"])
        .contains("resistors=1"));
    b.write(
        "load.s1p",
        b"\xef\xbb\xbf# GHz S RI R 50\n! 25\xb0C\n1 -0.25 0\n2 -0.25 0\n",
    );
    b.deck("P1 in 0\nYload in 0 nport file=\"load.s1p\"\n.sp lin 1 1g 1g");
    assert!(b.ok(&["sp", "case.ckt"]).contains("-0.25"));
    for bom in [[0xff, 0xfe], [0xfe, 0xff]] {
        b.write("case.ckt", bom);
        assert!(b.run(&["case.ckt"], false).1.contains("UTF-16"));
    }
}

#[test]
fn positional_decks_do_not_depend_on_filename_extensions() {
    let b = Bench::new();
    b.write(
        "ports.net",
        "ports\nP1 a 0 port=1 z0=50\nP2 b 0 port=2 z0=50\nR1 a b 10\n.sp lin 4 1meg 4meg 0\n.end\n",
    );
    assert_eq!(
        b.ok(&["sp", "ports.net"]),
        b.ok(&["sp", "--netlist", "ports.net"])
    );
    for (cmd, args) in [
        ("hb", vec!["--probe", "v(out)"]),
        ("pss", vec!["--period", "1", "--probe", "v(out)"]),
        (
            "pac",
            vec![
                "--period",
                "1",
                "--probe",
                "v(out)",
                "--source",
                "Vin",
                "--frequency",
                "0.1",
            ],
        ),
        (
            "pnoise",
            vec!["--period", "1", "--probe", "v(out)", "--frequency", "0.1"],
        ),
        ("check", vec!["--probe", "v(out)"]),
        ("sim", vec!["--probe", "v(out)"]),
    ] {
        let file = "circuit.unusual";
        b.write(file, include_str!("../schema_v1/driven.sp"));
        let positional = b.ok(&[&[cmd, file][..], &args].concat());
        let explicit = b.ok(&[&[cmd, "--netlist", file][..], &args].concat());
        assert_eq!(
            positional.split(" wall_s=").next(),
            explicit.split(" wall_s=").next()
        );
    }
}

#[test]
fn hot_johnson_density_tracks_local_kelvin_in_shooting() {
    let b = Bench::new();
    let mut cold: Option<f64> = None;
    for resistor in [
        "R1 in out 1k",
        "R1 in out 1k dtemp=80",
        "R1 in out 1k temp=107",
        ".model rm r(rsh=1000)\nR1 in out rm l=1u w=1u dtemp=80",
    ] {
        b.deck(&format!("Vin in 0 SIN(0 1 1meg)\n{resistor}\n.tran 10n 1u"));
        let out = b.ok(&[
            "pnoise",
            "case.ckt",
            "--period",
            "1u",
            "--frequency",
            "100k",
            "--probe",
            "v(out)",
        ]);
        let value: f64 = out
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        // Shooting quadrature affects both absolute densities equally.
        let expected = if let Some(reference) = cold {
            assert!(
                (value / reference - 380.15_f64 / 300.15).abs() < 1e-10,
                "{resistor}: {out}"
            );
            380.15
        } else {
            cold = Some(value);
            300.15
        };
        assert!(
            (value / (4. * 1.380649e-23 * expected * 1000.) - 1.).abs() < 2e-5,
            "{resistor}: {out}"
        );
    }
}

#[test]
fn nonlinear_algebraic_projection_is_independent_of_unrelated_tones() {
    let b = Bench::new();
    for extra in ["", "Vextra unused 0 SIN(0 1 1k)"] {
        b.deck(&format!("V1 in 0 PWL(0 0 1m 1)\nB1 out 0 V={{v(in)^4}}\nR1 out 0 1k\n{extra}\n.tran 10u 1m 0 1m\n.save v(out)"));
        let out = b.ok(&["sim", "case.ckt"]);
        for row in out.lines().skip(1) {
            let (time, value) = row.split_once(',').unwrap();
            let expected = (time.parse::<f64>().unwrap() * 1e3).powi(4);
            assert!(
                (value.parse::<f64>().unwrap() - expected).abs() < 1e-9,
                "{row} expected {expected}"
            );
        }
    }
}

#[cfg(unix)]
#[test]
fn repeated_osdi_paths_preserve_commas_and_native_opvars() {
    let b = Bench::new();
    b.compile(
        "model,one.osdi",
        include_str!("../../../zams-osdi/tests/osdi_mock/mock_resistor.c"),
    );
    b.compile(
        "two.osdi",
        include_str!("../../../zams-osdi/tests/osdi_mock/mock_simparam.c"),
    );
    b.deck(".model rm resistor\n.model sm simparam\nV1 in 0 1\nNr in 0 rm\nNs in 0 sm\n.op\n.save @nr[current]");
    let out = b.ok(&[
        "op",
        "case.ckt",
        "--osdi",
        "model,one.osdi",
        "--osdi",
        "two.osdi",
    ]);
    assert!(
        out.contains("@nr[current]") && out.contains("0.001"),
        "{out}"
    );
    b.ok(&[
        "-b",
        "case.ckt",
        "--osdi",
        "model,one.osdi",
        "--osdi",
        "two.osdi",
        "--raw-ascii",
    ]);
    assert!(b.text("case.raw").contains("@nr[current]"));
}

#[cfg(unix)]
#[test]
fn shooting_private_arena_uses_all_three_newton_tolerances() {
    let b = Bench::new();
    // Qualification may probe an unconfigured model before the orbit.
    // Check the setup of the final (private noise) instance explicitly.
    let source=include_str!("../../../zams-osdi/tests/osdi_mock/mock_simparam.c")
        .replace("#include \"device.h\"","#include \"device.h\"\n#include <stdio.h>")
        .replace("setup_instance(h, i, m, temp, nt, p, out);",
        r#"setup_instance(h, i, m, temp, nt, p, out);
           fprintf(stderr, "arena_tolerances=%g,%g,%g\n", simparam(p,"reltol",0.),simparam(p,"abstol",0.),simparam(p,"vntol",0.));"#);
    b.compile("tolerances.osdi", &source);
    b.deck(".options reltol=2e-4 abstol=2e-12 vntol=2e-6\n.model sm simparam\nV1 in 0 SIN(0 1 1meg)\nR1 in out 1k\nNs out 0 sm\n.tran 10n 1u");
    let (_, log) = b.run(
        &[
            "pnoise",
            "case.ckt",
            "--period",
            "1u",
            "--frequency",
            "100k",
            "--probe",
            "v(out)",
            "--osdi",
            "tolerances.osdi",
        ],
        true,
    );
    let setups = log
        .lines()
        .filter(|line| line.starts_with("arena_tolerances="))
        .collect::<Vec<_>>();
    assert!(
        setups.len() >= 2
            && setups
                .iter()
                .rev()
                .take(2)
                .all(|s| *s == "arena_tolerances=0.0002,2e-12,2e-06"),
        "{log}"
    );
}

const TINY_RC: &str =
    "V1 in 0 pulse(0 1 1p 5p 5p 50p 120p)\nR1 in out 1k\nC1 out 0 1f\n.tran 1p 120p";

#[test]
fn explicit_fast_accuracy_is_shared_by_sim_and_batch_but_never_mx() {
    let b = Bench::new();
    b.deck(TINY_RC);
    let sim = ["sim", "--netlist", "case.ckt", "--probe", "v(out)"];
    let run = |extra: &[&str]| b.run(&[&sim[..], extra].concat(), true);
    let (normal, log) = run(&[]);
    assert!(!log.contains("accuracy="));
    let (fast, log) = run(&["--accuracy", "fast"]);
    assert!(
        log.contains("accuracy=fast chgtol=1e-14 trtol=7e0"),
        "{log}"
    );
    assert_ne!(fast, normal);
    let (_, log) = b.run(&["case.ckt", "--accuracy", "fast"], true);
    assert!(
        log.contains("accuracy=fast chgtol=1e-14 trtol=7e0"),
        "{log}"
    );
    b.run(&["case.ckt", "--accuracy", "turbo"], false);
    let (mx, _) = run(&["--preset", "mx"]);
    let (mx_fast, log) = run(&["--preset", "mx", "--accuracy", "fast"]);
    assert_eq!(mx_fast, mx);
    assert!(log.contains("accuracy=mx ignoring"));
    b.deck(&format!("{TINY_RC}\n.options chgtol=1e-14 trtol=7"));
    let (custom, log) = run(&[]);
    assert!(
        log.contains("accuracy=custom chgtol=1e-14 trtol=7e0"),
        "{log}"
    );
    assert_eq!(custom, fast);
    b.deck(&format!("{TINY_RC}\n.options chgtol=1e-14"));
    assert_eq!(run(&["--preset", "mx"]).0, mx);
    for value in ["-1", "0"] {
        b.deck(&format!("{TINY_RC}\n.options chgtol={value}"));
        let (_, log) = b.run(&[&sim[..], &["--preset", "mx"]].concat(), false);
        assert!(log.contains("chgtol must be finite and positive"), "{log}");
    }
}

#[test]
fn fast_accuracy_preserves_explicit_deck_tolerances() {
    let b = Bench::new();
    let sim = ["sim", "--netlist", "case.ckt", "--probe", "v(out)"];
    for (options, charge, truncation) in [
        ("trtol=1", "1e-14", "1e0"),
        ("chgtol=2e-15", "2e-15", "7e0"),
        ("trtol=1 chgtol=2e-15", "2e-15", "1e0"),
    ] {
        b.deck(&format!("{TINY_RC}\n.options {options}"));
        let (fast, log) = b.run(&[&sim[..], &["--accuracy", "fast"]].concat(), true);
        let expected = format!("chgtol={charge} trtol={truncation}");
        assert!(log.contains(&expected), "{log}");
        b.deck(&format!("{TINY_RC}\n.options {expected}"));
        assert_eq!(fast, b.ok(&sim));
    }
}

#[test]
fn fast_accuracy_checkpoint_requires_matching_tolerances() {
    let b = Bench::new();
    b.deck(TINY_RC);
    let sim = [
        "sim",
        "--netlist",
        "case.ckt",
        "--probe",
        "v(out)",
        "--profile",
    ];
    let fast = &["--accuracy", "fast"][..];
    let save = ["--save-state", "state", "--save-at", "30p"];
    let restart = ["--restart", "state"];
    let digest = |log: &str| {
        log.split_whitespace()
            .find_map(|s| s.strip_prefix("trajectory_hash="))
            .map(|s| u64::from_str_radix(s, 16).unwrap())
            .unwrap()
    };
    for (mode, other) in [(fast, &[][..]), (&[][..], fast)] {
        let (full, saved) = b.run(&[&sim[..], mode, &save].concat(), true);
        let (tail, resumed) = b.run(&[&sim[..], mode, &restart].concat(), true);
        let samples = tail.split_once('\n').unwrap().1;
        assert!(!samples.is_empty() && full.ends_with(samples));
        assert_eq!(digest(&saved), digest(&resumed));
        let (output, error) = b.run(&[&sim[..], other, &restart].concat(), false);
        assert!(output.is_empty());
        assert!(error.contains("configuration mismatch"), "{error}");
    }
}
