//! Exercise real CLI parsing with isolated environment, home and persistent cache.
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
use super::success;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Deck(PathBuf);

impl Drop for Deck {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Deck {
    fn new() -> Self {
        Self(crate::test_dir::create("drop in"))
    }
    fn write(&self, file: &str, text: &str) {
        let path = self.0.join(file);
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(path, text).unwrap();
    }
    fn cli(&self) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0)
            .env("HOME", &self.0)
            .env("ZAMS_CACHE_DIR", self.0.join("cache"))
            .env("ZAMS_OSDI_DIR", self.0.join("bundle"));
        for key in [
            "PDK_ROOT",
            "PDK",
            "VOLARE_HOME",
            "CIEL_HOME",
            "IHP_PDK_ROOT",
            "IHP_OPEN_PDK",
        ] {
            cmd.env_remove(key);
        }
        cmd
    }
    fn analysis(&self, kind: &str) -> Command {
        let mut cmd = self.cli();
        cmd.args([kind, "--netlist", "dut.sp", "--probe", "v(out)"]);
        cmd
    }
}

fn failure(output: Output, expected: &str) {
    let err = String::from_utf8_lossy(&output.stderr);
    assert!(
        !output.status.success() && output.stdout.is_empty(),
        "{output:?}"
    );
    assert!(err.contains(expected), "{err}");
}

fn volts(cmd: &mut Command) -> f64 {
    let csv = success(cmd.output().unwrap());
    csv.lines().nth(1).unwrap().parse().unwrap()
}

#[test]
fn issue_438_x_arguments_shadow_the_caller_with_or_without_a_buffer() {
    let d = Deck::new();
    let bias = "Bias pair
.param bias=1
.subckt pair a b params: bias=2 ref={bias/2}
Va a 0 {bias}
Vb b 0 {ref}
.ends pair
X1 hi lo pair bias=3 ref={bias/2}
.tran 1n 2n
.end
";
    d.write("bias.sp", bias);
    d.write(
        "copy.sp",
        &bias.replace(".tran", "Ecopy copy 0 hi 0 1\n.tran"),
    );
    let ngspice = Command::new("ngspice").arg("--version").output().is_ok();
    for file in ["bias.sp", "copy.sp"] {
        let mut sim = d.cli();
        sim.args(["sim", "--netlist", file, "--probe", "v(hi),v(lo)"]);
        let csv = success(sim.output().unwrap());
        assert_eq!(
            csv,
            "time_s,v(hi),v(lo)
1.00000000000000006e-9,3.00000000000000000e0,1.50000000000000000e0
2.00000000000000012e-9,3.00000000000000000e0,1.50000000000000000e0
",
            "{file}"
        );
        if ngspice {
            // Use the executable on PATH, outside the empty fixture bundle.
            sim.env_remove("ZAMS_OSDI_DIR");
            assert_eq!(success(sim.arg("--verify-ngspice").output().unwrap()), csv);
        }
    }
}

#[test]
fn issue_438_argument_order_is_independent_of_name_and_resolution_order() {
    let d = Deck::new();
    for extra in ["", "Ecopy copy 0 hi 0 1"] {
        d.write(
            "dut.sp",
            &format!(
                "Call order
.param z=1
.subckt cell a b c params: z=2 first=0 last=0
Va a 0 {{z}}
Vb b 0 {{first}}
Vc c 0 {{last}}
.ends
X1 hi before after cell first={{z}} Z={{z+2}} last={{z}}
{extra}
.tran 1n 2n"
            ),
        );
        let output = d
            .cli()
            .args([
                "sim",
                "--netlist",
                "dut.sp",
                "--probe",
                "v(hi),v(before),v(after)",
            ])
            .output()
            .unwrap();
        let csv = success(output);
        let row = csv.lines().nth(1).unwrap();
        let values: Vec<f64> = row.split(',').skip(1).map(|v| v.parse().unwrap()).collect();
        assert_eq!(values, [3., 1., 3.]);
    }
}

#[test]
fn issue_407_subckt_scale_selects_the_short_mos1_bin() {
    let d = Deck::new();
    let deck = "simulator lang=spectre
subckt cell (d g)
simulator lang=spice
.options scale=0.9
simulator lang=spectre
model nch.1 mos1 type=n vto=0.5 kp=200u lambda=0 lmin=0.3u lmax=0.5u wmin=1u wmax=10u
model nch.2 mos1 type=n vto=0.5 kp=100u lambda=0 lmin=0.5u lmax=1u wmin=1u wmax=10u
M1 (d g 0 0) nch w=2.7u l=0.54u
ends cell
X1 (d g) cell
vd (d 0) vsource dc=1
vg (g 0) vsource dc=1
simulator lang=spice
.temp 27
.options tnom=27 gmin=1e-12 reltol=1e-9 abstol=1e-18 vntol=1e-11
.op
.end";
    let current = |file: &str, text: &str| {
        d.write(file, text);
        volts(d.cli().args(["dc", "--netlist", file, "--probe", "i(vd)"]))
    };
    let top = deck
        .replace("subckt cell (d g)\n", "")
        .replace("model nch.1", "subckt cell (d g)\nmodel nch.1");
    let short = deck.replace("nch w=", "nch.1 w=");
    let shrunk = current("shrink.scs", deck);
    assert!((shrunk + 125e-6).abs() < 2e-12, "{shrunk}");
    assert_eq!(shrunk, current("top.scs", &top));
    assert_eq!(shrunk, current("short.scs", &short));

    // Current alone only constrains W/L. Check the physical dimensions too.
    let sens = success(
        d.cli()
            .args(["sens", "--netlist", "shrink.scs", "--probe", "i(vd)"])
            .output()
            .unwrap(),
    );
    for (key, expected) in [("l", 0.486e-6), ("w", 2.43e-6)] {
        let prefix = format!("\"x1.m1.{key}\",");
        let row = sens
            .lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap();
        let value: f64 = row.split_once(',').unwrap().0.parse().unwrap();
        assert!((value - expected).abs() < 1e-20, "{sens}");
    }
}

#[test]
fn spectre_diode_area_and_m_match_spice() {
    let d = Deck::new();
    let deck = "simulator lang=spectre
V1 (a 0) vsource dc=0.7
D1 (a 0) dmod area=2
model dmod diode is=1e-14
dc1 dc";
    let current = |file: &str, text: &str| {
        d.write(file, text);
        volts(d.cli().args(["dc", "--netlist", file, "--probe", "i(v1)"]))
    };
    let unit = current("d_ok.scs", &deck.replace(" area=2", ""));
    let doubled = current(
        "d_sp.sp",
        "diode\nV1 a 0 0.7\nD1 a 0 dmod area=2\n.model dmod d is=1e-14\n.op\n.end",
    );
    assert!((doubled + 0.0113406).abs() < 1e-7, "{doubled}");
    assert!((doubled - 2. * unit).abs() < 1e-12, "{unit} {doubled}");
    assert_eq!(current("diode_area.scs", deck), doubled);
    // Both multiplicity and area leave the single GMIN shunt unchanged.
    let m_cur = current("diode_m.scs", &deck.replace("area", "m"));
    assert!((m_cur - doubled).abs() < 1e-15, "{m_cur} {doubled}");
}

#[test]
fn spectre_mixed_bjt_matches_spice_collector_current() {
    let d = Deck::new();
    d.write(
        "q_mixed.scs",
        "simulator lang=spice
.model qmod npn bf=100
simulator lang=spectre
Vc (c 0) vsource dc=2
Vb (b 0) vsource dc=0.7
Q1 (c b 0 0) qmod
dc1 dc",
    );
    d.write(
        "q_spice_ctrl.scs",
        "simulator lang=spice
.model qmod npn bf=100
Vc c 0 2
Vb b 0 0.7
Q1 c b 0 0 qmod
.op",
    );
    let current = |file| volts(d.cli().args(["dc", "--netlist", file, "--probe", "i(vc)"]));
    let reference = current("q_spice_ctrl.scs");
    assert!(reference < 0.);
    assert_eq!(current("q_mixed.scs"), reference);
}

#[test]
fn spectre_ac_requires_intervals_over_a_nonzero_span() {
    let d = Deck::new();
    let deck = "simulator lang=spectre
parameters n=0
V1 (in 0) vsource mag=1
R1 (in out) resistor r=1k
C1 (out 0) capacitor c=1u
run ac start=1 stop=1k lin=n";
    let ac = |text: &str| {
        d.write("count.scs", text);
        d.cli()
            .args(["ac", "--netlist", "count.scs", "--probe", "v(out)"])
            .output()
            .unwrap()
    };
    for scale in ["lin", "log"] {
        let text = deck.replace("lin=n", &format!("{scale}=n"));
        failure(ac(&text), "invalid AC point count");
        failure(ac(&text.replace("=n", "=0")), "invalid AC point count");
        let csv = success(ac(&text.replace("n=0", "n=1")));
        let hz: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|l| l.split(',').next().unwrap())
            .collect();
        assert_eq!(hz, ["1", "1000"]);
        assert_eq!(
            success(ac(&text.replace("stop=1k", "stop=1")))
                .lines()
                .count(),
            2
        );
    }
}

#[test]
fn drop_in_expands_quoted_and_unquoted_paths_and_revalidates_cached_edges() {
    let d = Deck::new();
    d.write(
        "common.inc",
        ".lib $PDK_ROOT/${PDK}/corners.lib TT $ section",
    );
    for (kit, value) in [("kitA", 2), ("kitB", 3)] {
        d.write(&format!("PDK tree/{kit}/corners.lib"),
            ".lib ff\n.include $PDK_ROOT/missing.inc\n.endl ff\n.lib tt\n.include '${PDK_ROOT}/$PDK/bias value.inc'\n.endl tt");
        d.write(
            &format!("PDK tree/{kit}/bias value.inc"),
            &format!("V1 out 0 {value}"),
        );
    }
    for header in ["title", "simulator lang=spice"] {
        d.write("dut.sp", &format!("{header}\n.include common.inc\n.end"));
        for (kit, expected) in [("kitA", 2.), ("kitA", 2.), ("kitB", 3.)] {
            assert_eq!(
                volts(
                    d.analysis("dc")
                        .env("PDK_ROOT", d.0.join("PDK tree"))
                        .env("PDK", kit)
                ),
                expected
            );
        }
    }
    for card in [".inc $PDK/corners.inc", ".include \"${PDK}/corners.inc\""] {
        d.write("dut.sp", &format!("title\n{card} $comment\n.end"));
        d.write("kit A/corners.inc", "V1 out 0 4");
        assert_eq!(volts(d.analysis("dc").env("PDK", d.0.join("kit A"))), 4.);
    }
}

#[test]
fn drop_in_discovers_only_the_requested_tree_and_honors_explicit_root() {
    let d = Deck::new();
    for (root, kit) in [
        (".volare", "sky130A"),
        (".ciel", "gf180mcuD"),
        ("IHP-Open-PDK", "ihp-sg13g2"),
    ] {
        d.write(&format!("{root}/{kit}/model.inc"), "V1 out 0 5");
        d.write("dut.sp", "test\n.include $PDK_ROOT/$PDK/model.inc");
        assert_eq!(volts(d.analysis("dc").env("PDK", kit)), 5.);
        d.write(&format!("other/{kit}/model.inc"), "V1 out 0 6");
        assert_eq!(
            volts(
                d.analysis("dc")
                    .env("PDK", kit)
                    .env("PDK_ROOT", d.0.join("other"))
            ),
            6.
        );
    }
    d.write("dut.sp", "test\n.include $PDK_ROOT/../secret.inc");
    d.write("secret.inc", "V1 out 0 9");
    failure(
        d.analysis("dc").output().unwrap(),
        "dut.sp:2: cannot expand",
    );
    d.write("dut.sp", "test\n.include $PDK/secret.inc");
    failure(d.analysis("dc").output().unwrap(), "set PDK");
    d.write(
        "dut.sp",
        "test\n.if 0\n.include $PDK/no.inc\n.endif\nV1 out 0 7",
    );
    assert_eq!(volts(&mut d.analysis("dc")), 7.);
}

#[test]
fn drop_in_control_matches_dot_cards_without_side_effects() {
    let d = Deck::new();
    for header in ["test", "simulator lang=spice"] {
        let base = format!("{header}\nV1 out 0 dc 1 ac 1\nR1 out 0 1k");
        for (analysis, command) in [
            ("dc", "op"),
            ("dc", "dc V1 0 2 1"),
            ("ac", "ac lin 2 1 10"),
            ("sim", "tran 1n 3n"),
        ] {
            d.write("dut.sp", &format!("{base}\n.{command}\n.end"));
            let reference = success(d.analysis(analysis).output().unwrap());
            d.write("dut.sp", &format!("{base}\n.control\nset filetype=ascii wr_vecnames\nsave all\n{command}\nwrite \"a b.raw\" all\nwrdata result.dat v(out)\nquit\n.endc\n.end"));
            assert_eq!(success(d.analysis(analysis).output().unwrap()), reference);
            assert!(!d.0.join("a b.raw").exists() && !d.0.join("result.dat").exists());
        }
        d.write(
            "dut.sp",
            &format!("{base}\n.tran 1n 3n\n.control\nrun\nmeas tran peak max v(out)\nquit\n.endc"),
        );
        let measured = success(
            d.analysis("sim")
                .args(["--json-out", "-"])
                .output()
                .unwrap(),
        );
        assert!(measured.contains("peak"), "{measured}");
    }
}

#[test]
fn drop_in_rejects_scripts_and_bad_output_at_the_command_line() {
    let d = Deck::new();
    for header in ["test", "simulator lang=spice"] {
        d.write(
            "dut.sp",
            &format!("{header}\nV1 out 0 2\n.include batch.inc\n.end"),
        );
        for cmd in [
            "shell touch unsafe",
            "source other",
            "let x=1",
            "setplot tran1",
            "alter V1=3",
            "set temp=4",
            "write \"\"",
            "write x.txt > other",
            "wrdata x.dat",
            "save",
            "save v()",
            "quit now",
        ] {
            d.write("batch.inc", &format!(".control\n* start\nop\n{cmd}\n.endc"));
            failure(
                d.analysis("dc").output().unwrap(),
                &format!("batch.inc:4: unsupported .control command: {cmd}"),
            );
            assert!(!d.0.join("unsafe").exists());
        }
    }
}

#[test]
fn drop_in_accepts_ngspice_batch_output_forms_without_writing_files() {
    let d = Deck::new();
    for header in ["title", "simulator lang=spice"] {
        d.write(
            "dut.sp",
            &format!(
                "{header}\nV1 out 0 2\n.control
set
save allv
save alli
save nosub
save vin vout
save dc
save vdd#branch
save v(out) vin
op
write
write // use the default destination
write out.dat
write x.txt
write ./waves/result.raw all
wrdata \"./waves/a b.dat\" v(out)
quit 0
.endc\n.end"
            ),
        );
        assert_eq!(volts(&mut d.analysis("dc")), 2.);
        for name in ["out.dat", "x.txt", "waves"] {
            assert!(!d.0.join(name).exists());
        }
    }
}

#[test]
fn control_save_expands_keywords_and_deduplicates_bare_vectors() {
    let d = Deck::new();
    for (vectors, expected) in [
        ("all", "v(in),v(out),v(x1.q),i(v1),i(x1.v2)"),
        ("ALLV out", "v(in),v(out),v(x1.q)"),
        ("alli V1#branch", "i(v1),i(x1.v2)"),
        ("allv alli nosub out", "v(in),v(out),i(v1)"),
        ("OUT v(out) V1#branch", "v(out),i(v1)"),
    ] {
        d.write(
            "dut.sp",
            &format!(
                "save vectors
V1 in 0 2
R1 in out 1k
.subckt cell p
V2 q 0 1
R2 p q 1k
.ends
X1 out cell
.tran 1n 3n
.control
save {vectors}
run
.endc
.end"
            ),
        );
        let csv = success(d.cli().args(["sim", "dut.sp"]).output().unwrap());
        assert_eq!(
            csv.lines().next().unwrap(),
            format!("time_s,{expected}"),
            "{vectors}"
        );
    }
}

#[test]
fn drop_in_writes_non_raw_extension_when_no_probe_overrides_it() {
    let d = Deck::new();
    d.write(
        "dut.sp",
        "title\nV1 out 0 2\n.control\nset\nset filetype=ascii\nsave allv alli nosub out\nop\nwrite\nwrite waves.dat v(out)\nquit 0\n.endc\n.end",
    );
    success(
        d.cli()
            .args(["dc", "--netlist", "dut.sp"])
            .output()
            .unwrap(),
    );
    let wave = fs::read_to_string(d.0.join("waves.dat")).unwrap();
    assert!(
        wave.contains("v(out)") && wave.contains("Values:"),
        "{wave}"
    );
}

#[test]
fn drop_in_guarded_control_writes_only_the_selected_branch() {
    for enabled in [0, 1] {
        let d = Deck::new();
        d.write(
            "dut.sp",
            &format!("test\n.param enabled={enabled}\nV1 out 0 2\n.if 1\n.include batch.inc\n.endif\n.end"),
        );
        d.write(
            "batch.inc",
            ".if enabled
.control
set filetype=ascii
save v(out)
op
write on.raw v(out)
quit
.endc
.else
.control
set wr_vecnames
dc V1 0 2 1
wrdata off.dat v(out)
.endc
.endif",
        );
        success(
            d.cli()
                .args(["dc", "--netlist", "dut.sp"])
                .output()
                .unwrap(),
        );
        let on = d.0.join("on.raw");
        let off = d.0.join("off.dat");
        if enabled == 1 {
            assert!(!off.exists());
            let raw = fs::read_to_string(on).unwrap();
            assert!(raw.contains("v(out)") && raw.contains("Values:"), "{raw}");
        } else {
            assert!(!on.exists());
            let data = fs::read_to_string(off).unwrap();
            assert!(data.lines().next().unwrap().contains("v(out)"), "{data}");
            assert_eq!(data.lines().count(), 4, "{data}");
        }
    }
}

#[test]
fn drop_in_control_selection_respects_source_steps_and_alter_scopes() {
    for (body, expected) in [
        // The later source owns the step, so the guard reads the parameter.
        (
            ".param vdd=9
.step vdd list 1 2
.if vdd<5
.include missing.inc
.else
.include batch.inc
.endif
.if 1
Vdd out 0 7
.endif",
            2,
        ),
        // A selected include can supply the source before the guard.
        (
            ".param vdd=9
.step vdd list 1 2
.if 1
.include supply.inc
.endif
.if vdd<5
.include missing.inc
.else
.include batch.inc
.endif",
            2,
        ),
        // The override applies only to its own case.
        (
            ".param edit=0
.if 1
.include batch.inc
.endif
Vdd out 0 1
.alter changed
.param edit=1
.if edit
Vdd out 0 2
.else
.include missing.inc
.endif
.alter original",
            3,
        ),
    ] {
        let d = Deck::new();
        d.write("dut.sp", &format!("cases\n{body}\n.end"));
        d.write("supply.inc", "Vdd out 0 7");
        d.write(
            "batch.inc",
            ".control\nset filetype=ascii\ntran 1n 2n\nwrite cases.raw v(out)\n.endc",
        );
        success(
            d.cli()
                .args(["sim", "--netlist", "dut.sp"])
                .output()
                .unwrap(),
        );
        let raw = fs::read_to_string(d.0.join("cases.raw")).unwrap();
        assert_eq!(raw.matches("Values:").count(), expected, "{raw}");
    }
}

#[test]
fn drop_in_control_only_blocks_keep_order_after_guard_selection() {
    for header in [
        "test",
        "simulator lang=spice",
        "simulator lang=spectre\nsimulator lang=spice",
    ] {
        let d = Deck::new();
        d.write(
            "dut.sp",
            &format!(
                "{header}
V1 out 0 2
.control
set filetype=ascii
op
.endc
.if 0
.control
write dut.sp
quit
.endc
.else
.control
write result.raw v(out)
.endc
.endif
.end"
            ),
        );
        success(
            d.cli()
                .args(["dc", "--netlist", "dut.sp"])
                .output()
                .unwrap(),
        );
        let raw = fs::read_to_string(d.0.join("result.raw")).unwrap();
        assert!(raw.contains("v(out)") && raw.contains("Values:"), "{raw}");
    }
}

#[test]
fn drop_in_mixed_control_keeps_analysis_outputs_and_probe_override() {
    for (kind, analysis) in [("ac", "ac lin 3 1 10"), ("sim", "tran 1n 3n")] {
        let d = Deck::new();
        d.write(
            "dut.sp",
            &format!(
                "simulator lang=spectre
parameters supply=2
V1 (out 0) vsource dc=supply mag=1
simulator lang=spice
R1 out 0 1k
.if 0
.control
{analysis}
write inactive.raw
quit
.endc
.else
.control
set filetype=ascii wr_vecnames
save v(out)
{analysis}
write \"wave file.raw\" v(out)
wrdata wave.dat v(out)
.endc
.endif
.end"
            ),
        );
        let raw = d.0.join("wave file.raw");
        let data = d.0.join("wave.dat");
        success(d.analysis(kind).output().unwrap());
        assert!(!raw.exists() && !data.exists());
        success(
            d.cli()
                .args([kind, "--netlist", "dut.sp"])
                .output()
                .unwrap(),
        );
        assert!(!d.0.join("inactive.raw").exists());
        let wave = fs::read_to_string(raw).unwrap();
        assert!(
            wave.contains("v(out)") && wave.contains("Values:"),
            "{wave}"
        );
        let table = fs::read_to_string(data).unwrap();
        assert!(table.lines().next().unwrap().contains("v(out)"), "{table}");
        assert_eq!(
            table.lines().count(),
            if kind == "sim" { 5 } else { 4 },
            "{table}"
        );
    }
}

#[test]
fn drop_in_control_destinations_must_be_relative_and_stay_below_root() {
    let d = Deck::new();
    for header in ["title", "simulator lang=spice"] {
        d.write(
            "dut.sp",
            &format!("{header}\nV1 out 0 2\n.include batch.inc"),
        );
        for path in [
            "/tmp/out.raw",
            "../out.dat",
            "\"sub/../out.raw\"",
            "sub//../out.raw",
            r"sub\..\out.raw",
            r"C:\waves\out.raw",
            "d:out.dat",
            "./D:out.raw",
            r"\\host\share\out.raw",
            "//host/share/out.raw",
        ] {
            for cmd in ["write", "wrdata"] {
                d.write(
                    "batch.inc",
                    &format!(".control\nop\n{cmd} {path} v(out)\n.endc"),
                );
                failure(
                    d.analysis("dc").output().unwrap(),
                    &format!("batch.inc:3: unsupported .control command: {cmd} {path}"),
                );
            }
        }
        for cmd in ["write /* file */ //host/out", "write \\\n+ //host/out"] {
            d.write("batch.inc", &format!(".control\nop\n{cmd}\n.endc"));
            failure(
                d.analysis("dc").output().unwrap(),
                "batch.inc:3: unsupported .control command: write //host/out",
            );
        }
    }
}

#[test]
fn drop_in_relative_pdk_settings_use_the_invocation_directory() {
    let d = Deck::new();
    d.write("kits/k/bias.inc", "V1 out 0 3");
    d.write("nested/kits/k/bias.inc", "V1 out 0 8");
    for header in ["title", "simulator lang=spice"] {
        d.write("dut.sp", &format!("{header}\n.include nested/inner.inc"));
        d.write("nested/inner.inc", ".include $PDK_ROOT/$PDK/bias.inc");
        assert_eq!(
            volts(d.analysis("dc").env("PDK_ROOT", "kits").env("PDK", "k")),
            3.
        );
        d.write("nested/inner.inc", ".include $PDK/bias.inc");
        assert_eq!(volts(d.analysis("dc").env("PDK", "kits/k")), 3.);
        assert_eq!(
            volts(
                d.analysis("dc")
                    .env("PDK", "kits/k")
                    .env("PDK_ROOT", "nested")
            ),
            3.
        );
    }
}

#[test]
fn drop_in_explicit_pdk_paths_reject_parent_components() {
    let d = Deck::new();
    d.write("kits/k/bias.inc", "V1 out 0 3");
    d.write("bias.inc", "V1 out 0 8");
    for path in [
        "$PDK_ROOT/../bias.inc",
        "$PDK_ROOT/k/../k/bias.inc",
        r"$PDK_ROOT\..\bias.inc",
    ] {
        d.write("dut.sp", &format!("title\n.include {path}"));
        failure(
            d.analysis("dc").env("PDK_ROOT", "kits").output().unwrap(),
            "dut.sp:2: cannot expand",
        );
    }
    d.write("dut.sp", "title\n.include $PDK/../../bias.inc");
    failure(
        d.analysis("dc").env("PDK", "kits/k").output().unwrap(),
        "dut.sp:2: cannot expand",
    );
}

#[cfg(unix)]
#[test]
fn drop_in_pdk_symlinks_must_resolve_inside_the_selected_tree() {
    use std::os::unix::fs::symlink;
    let d = Deck::new();
    d.write("kits/sky130A/bias.inc", "V1 out 0 3");
    d.write("kits-other/bias.inc", "V1 out 0 8");
    symlink("bias.inc", d.0.join("kits/sky130A/local.inc")).unwrap();
    symlink("../../kits-other", d.0.join("kits/sky130A/external")).unwrap();
    d.write("dut.sp", "title\n.include $PDK_ROOT/$PDK/local.inc");
    assert_eq!(volts(d.analysis("dc").env("PDK_ROOT", "kits")), 3.);
    d.write("dut.sp", "title\n.include $PDK_ROOT/$PDK/external/bias.inc");
    for key in ["PDK_ROOT", "VOLARE_HOME"] {
        for kit in [None, Some("sky130A")] {
            let mut cmd = d.analysis("dc");
            cmd.env(key, d.0.join("kits"));
            if let Some(kit) = kit {
                cmd.env("PDK", kit);
            }
            failure(cmd.output().unwrap(), "dut.sp:2: cannot expand");
        }
    }
    d.write("dut.sp", "title\n.include $PDK/external/bias.inc");
    failure(
        d.analysis("dc")
            .env("PDK", d.0.join("kits/sky130A"))
            .output()
            .unwrap(),
        "dut.sp:2: cannot expand",
    );
    d.write("dut.sp", "title\n.include ./$PDK/external/bias.inc");
    failure(
        d.analysis("dc")
            .env("PDK", "kits/sky130A")
            .output()
            .unwrap(),
        "dut.sp:2: cannot expand",
    );
}

#[cfg(unix)]
#[test]
fn drop_in_gf180mcu_install_doctor_bind_and_reject_corrupt_update() {
    let d = Deck::new();
    d.write(
        "bundle/libs.tech/ngspice/sm141064.ngspice",
        ".lib typical\n.include device.inc\n.endl typical",
    );
    d.write(
        "bundle/libs.tech/ngspice/device.inc",
        ".model foo nmos level=54",
    );
    let (engine, sha) = gf180_engine(&d);
    let install = || {
        d.cli()
            .args(["pdk", "install", "gf180mcu"])
            .output()
            .unwrap()
    };
    let doctor = || {
        success(
            d.cli()
                .args(["pdk", "doctor", "--format", "json"])
                .output()
                .unwrap(),
        )
    };
    let path = success(install());
    assert!(PathBuf::from(path.trim()).is_file());
    assert!(doctor().contains(r#""gf180mcu":{"descriptor":"bsim4_ecl","installed":true"#));
    d.write("bundle/bsim4_ecl.osdi.sha256", &"0".repeat(64));
    failure(install(), "SHA-256 mismatch");
    d.write("bundle/bsim4_ecl.osdi.sha256", &sha);
    for alias in ["gf180mcu", "sm141064.ngspice"] {
        d.write(
            "dut.sp",
            &format!("test\n.lib {alias} typical\nVd d 0 1\nR1 d out 1\nM1 out 0 0 0 foo\n.op"),
        );
        let explicit = success(
            d.analysis("dc")
                .arg("--osdi")
                .arg(&engine)
                .output()
                .unwrap(),
        );
        assert_eq!(success(d.analysis("dc").output().unwrap()), explicit);
    }
    let record = fs::read_to_string(d.0.join("cache/pdk/gf180mcu")).unwrap();
    d.write(
        &format!(
            "cache/pdk/{}/device.inc",
            record.split_whitespace().nth(1).unwrap()
        ),
        "* damaged",
    );
    assert!(doctor().contains("model card SHA-256 mismatch"));
    assert_eq!(success(install()), path);
    assert!(!doctor().contains("model card SHA-256 mismatch"));
}

#[cfg(unix)]
fn gf180_engine(d: &Deck) -> (PathBuf, String) {
    let engine = d.0.join("bundle/bsim4_ecl.osdi");
    assert!(Command::new("cc")
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args([
            "-shared",
            "-fPIC",
            "-I../zams-osdi/tests/osdi_mock",
            "-DMODEL_NAME=\"bsim4_ecl\"",
            "tests/pdk/router_model.c",
            "-o"
        ])
        .arg(&engine)
        .status()
        .unwrap()
        .success());
    let hash = Command::new("python3")
        .args([
            "-I",
            "-c",
            "import sys,hashlib; print(hashlib.sha256(open(sys.argv[1], 'rb').read()).hexdigest())",
        ])
        .arg(&engine)
        .output()
        .unwrap();
    let sha = success(hash);
    d.write("bundle/bsim4_ecl.osdi.sha256", &sha);
    (engine, sha)
}

#[cfg(unix)]
#[test]
fn drop_in_gf180mcu_stages_nested_model_files_without_links_or_binaries() {
    use std::os::unix::fs::symlink;
    let d = Deck::new();
    d.write(
        "bundle/models/gf180mcu.lib",
        ".lib typical\n.include corners/tt.lib\n.endl typical",
    );
    d.write("bundle/models/corners/tt.lib", ".include devices/bias.inc");
    d.write("bundle/models/corners/devices/bias.inc", "V1 out 0 7");
    let nested = "bundle/models/corners/devices";
    for name in ["extra.osdi", "extra.so", "extra.dll"] {
        d.write(&format!("{nested}/{name}"), "unused");
    }
    symlink("bias.inc", d.0.join(nested).join("link.inc")).unwrap();
    symlink("devices", d.0.join("bundle/models/corners/linked")).unwrap();
    gf180_engine(&d);
    success(
        d.cli()
            .args(["pdk", "install", "gf180mcu"])
            .output()
            .unwrap(),
    );
    let record = fs::read_to_string(d.0.join("cache/pdk/gf180mcu")).unwrap();
    let corners =
        d.0.join("cache/pdk")
            .join(record.split_whitespace().nth(1).unwrap())
            .join("corners");
    assert!(!corners.join("linked").is_dir());
    assert_eq!(fs::read_dir(corners.join("devices")).unwrap().count(), 1);
    d.write("dut.sp", "title\n.lib gf180mcu typical\n.op");
    assert_eq!(volts(&mut d.analysis("dc")), 7.);
}

#[test]
fn drop_in_spectre_and_spice_language_includes() {
    let d = Deck::new();
    d.write("kits/k/bias.scs", "V1 (out 0) vsource dc=4");
    d.write("kits/k/bias.inc", "V1 out 0 4");
    d.write("kits/k/corners.lib", ".lib tt\nV1 out 0 4\n.endl tt");
    d.write("inner.inc", ".include $PDK_ROOT/$PDK/bias.inc");
    for src in [
        "simulator lang=spice\n.include inner.inc\n.end",
        "simulator lang=spice\n.lib \\\n$PDK_ROOT/k/corners.lib tt\n.end",
        "simulator lang=spice\n.include \\\n${PDK_ROOT}/$PDK/bias.inc\n.end",
        "simulator lang=spectre\nsimulator lang=spice\n.lib $PDK_ROOT/$PDK/corners.lib tt\n.end",
        "simulator lang=spectre\ninclude \"$PDK_ROOT/$PDK/bias.scs\"",
        "simulator lang=spectre\nsimulator lang=spice\n.include ${PDK_ROOT}/$PDK/bias.inc\n.end",
        "simulator lang=spice\n.include $PDK_ROOT/$PDK/bias.inc\n.end",
    ] {
        d.write("dut.sp", src);
        assert_eq!(
            volts(
                d.analysis("dc")
                    .env("PDK_ROOT", d.0.join("kits"))
                    .env("PDK", "k")
            ),
            4.
        );
    }
}

#[test]
fn drop_in_missing_library_diagnostic_preserves_include_site() {
    let d = Deck::new();
    for header in ["title", "simulator lang=spice"] {
        d.write(
            "dut.sp",
            &format!("{header}\n.lib $PDK_ROOT/missing.lib tt"),
        );
        failure(
            d.analysis("dc").env("PDK_ROOT", &d.0).output().unwrap(),
            "dut.sp:2: cannot open include $PDK_ROOT/missing.lib",
        );
    }
}

#[test]
fn drop_in_infers_only_a_unique_kit_for_the_requested_file() {
    let d = Deck::new();
    let root = d.0.join("kits");
    d.write(
        "dut.sp",
        "test\n.lib ${PDK_ROOT}/$PDK/libs.tech/ngspice/corners.lib tt",
    );
    d.write(
        "kits/sky130A/libs.tech/ngspice/corners.lib",
        ".lib tt\nV1 out 0 1\n.endl",
    );
    assert_eq!(volts(d.analysis("dc").env("PDK_ROOT", &root)), 1.);
    d.write(
        "kits/sky130B/libs.tech/ngspice/corners.lib",
        ".lib tt\nV1 out 0 2\n.endl",
    );
    failure(
        d.analysis("dc").env("PDK_ROOT", &root).output().unwrap(),
        "dut.sp:2: ambiguous PDK",
    );
    assert_eq!(
        volts(
            d.analysis("dc")
                .env("PDK_ROOT", &root)
                .env("PDK", "sky130B")
        ),
        2.
    );
}

#[test]
fn drop_in_batch_continuations_preserve_cli_output_and_literal_paths() {
    let d = Deck::new();
    let raw = "Out ; probe.RAW";
    let table = "Data ; plot.dat";
    d.write(raw, "keep raw");
    d.write(table, "keep data");
    for header in ["title", "simulator lang=spice"] {
        let base = format!("{header}\nV1 out 0 1\nR1 out 0 1k");
        d.write(
            "dut.sp",
            &format!("{base}\n.option method=gear maxord=1\n.tran 1n 3n\n.end"),
        );
        let reference = success(d.analysis("sim").output().unwrap());
        d.write("dut.sp", &format!("{base}\n.include batch.inc\n.end"));
        for kind in ["BINARY", "ascii", "\"binary\""] {
            let batch = format!(
                r#".CONTROL
SET filetype = \
* skip a comment
+ {kind}
+ WR_SINGLESCALE
OPTION numdgt=12, method=gear \
 maxord=1
TrAn 1n \
 // .endc
 + 3n
WRITE \
 "{raw}" all
WRDATA '{table}' time
 /* output */
 + v(out,0)
PRINT v(out) \
 + i(V1)
QUIT
.ENDC ; done"#
            );
            d.write("batch.inc", &batch.replace('\n', "\r\n"));
            for _ in 0..2 {
                assert_eq!(success(d.analysis("sim").output().unwrap()), reference);
                assert_eq!(fs::read_to_string(d.0.join(raw)).unwrap(), "keep raw");
                assert_eq!(fs::read_to_string(d.0.join(table)).unwrap(), "keep data");
            }
        }
    }
}

#[test]
fn drop_in_batch_errors_point_to_physical_include_lines() {
    let d = Deck::new();
    for header in ["title", "simulator lang=spice"] {
        d.write(
            "dut.sp",
            &format!("{header}\nV1 out 0 1\n.include commands.inc\n.end"),
        );
        for (command, line, reason) in [
            (
                "LET delta = \\\n+ v(out) - 1",
                4,
                "unsupported .control command: let",
            ),
            ("option numdgt=12\n+ not_an_option=1", 4, "not_an_option"),
            ("option method=", 4, "method"),
            ("option method=bogus", 4, "unsupported transient method"),
            ("option maxord=3", 4, "invalid maxord"),
            ("option filetype=bogus", 4, "filetype"),
            ("set filetype=binary\n+ temp=30", 4, "set"),
            ("print v(out)\n+ > report", 4, "print"),
            ("print v(out", 4, "print"),
            ("write \"out.raw\"all", 4, "whitespace"),
            ("wrdata \"table.dat\"", 4, "vector list"),
            ("write \"unclosed.raw", 4, "unterminated"),
            ("print v(out) \\\n.CONTROL", 5, "nested .control"),
            (
                "print v(out) \\\n* still continuing",
                6,
                "dangling .control",
            ),
            ("+ v(out)", 4, "unexpected .control"),
        ] {
            d.write(
                "commands.inc",
                &format!("* preamble\n.CoNtRoL\n* commands\n{command}\n.EnDc"),
            );
            let output = d.analysis("dc").output().unwrap();
            let err = String::from_utf8_lossy(&output.stderr);
            assert!(err.contains(reason), "{command}: {err}");
            failure(output, &format!("commands.inc:{line}:"));
            assert!(!d.0.join("report").exists());
        }
    }
}

#[test]
fn drop_in_relative_pdk_root_is_stable_across_nested_sections_and_cache_hits() {
    let d = Deck::new();
    d.write(
        "project/wrapper.inc",
        ".LIB \"$PDK_ROOT/$PDK/corners.lib\" TT",
    );
    for (root, value) in [("first tree", 3), ("second tree", 6)] {
        d.write(&format!("{root}/gf180mcuD/corners.lib"),
            ".lib ff\n.inc $PDK_ROOT/missing\n.endl\n.lib tt\n.include $PDK/parts/device.inc\n.endl tt");
        d.write(
            &format!("{root}/gf180mcuD/parts/device.inc"),
            ".lib '${PDK_ROOT}/${PDK}/models/bias lib' typical",
        );
        d.write(
            &format!("{root}/gf180mcuD/models/bias lib"),
            ".lib typical\n.inc ../bias.inc\n.endl",
        );
        d.write(
            &format!("{root}/gf180mcuD/bias.inc"),
            &format!("V1 out 0 {value}"),
        );
    }
    for header in [
        "title",
        "simulator lang=spice",
        "simulator lang=spectre\nsimulator lang=spice",
    ] {
        d.write(
            "dut.sp",
            &format!("{header}\n.include project/wrapper.inc\n.end"),
        );
        for (root, value) in [("first tree", 3.), ("first tree", 3.), ("second tree", 6.)] {
            assert_eq!(
                volts(
                    d.analysis("dc")
                        .env("PDK_ROOT", root)
                        .env("PDK", "gf180mcuD")
                ),
                value
            );
        }
    }
}

#[test]
fn drop_in_discovery_keeps_nested_edges_in_the_selected_kit() {
    for (root, kit, corner) in [
        (".volare", "sky130A", "sky130.lib.spice"),
        (".local/share/ciel", "gf180mcuD", "sm141064.ngspice"),
        ("ciel", "gf180mcuC", "sm141064.ngspice"),
        ("IHP-Open-PDK", "ihp-sg13g2", "cornerMOSlv.lib"),
    ] {
        let d = Deck::new();
        d.write(
            "dut.sp",
            &format!("title\n.lib $PDK_ROOT/$PDK/libs.tech/ngspice/{corner} tt"),
        );
        d.write(
            &format!("{root}/{kit}/libs.tech/ngspice/{corner}"),
            ".lib tt\n.include $PDK/models.inc\n.endl",
        );
        d.write(
            &format!("{root}/{kit}/models.inc"),
            ".inc \"${PDK_ROOT}/$PDK/bias value.inc\"",
        );
        d.write(&format!("{root}/{kit}/bias value.inc"), "V1 out 0 7");
        d.write(".volare/sky130B/models.inc", "V1 out 0 2");
        assert_eq!(volts(&mut d.analysis("dc")), 7.);
        assert_eq!(volts(d.analysis("dc").env("PDK", kit)), 7.);
    }
}

#[test]
fn drop_in_nested_spectre_includes_resolve_pdk_operands() {
    let d = Deck::new();
    d.write(
        "dut.sp",
        "simulator lang=spectre\ninclude \"project/entry.scs\"",
    );
    d.write(
        "project/entry.scs",
        "include \"${PDK_ROOT}/$PDK/models.scs\" section=tt",
    );
    d.write(
        "kits/sky130A/models.scs",
        "section tt\ninclude \"$PDK/bias.scs\"\nendsection tt",
    );
    d.write("kits/sky130A/bias.scs", "V1 (out 0) vsource dc=5");
    assert_eq!(
        volts(
            d.analysis("dc")
                .env("PDK_ROOT", d.0.join("kits"))
                .env("PDK", "sky130A")
        ),
        5.
    );
}

#[test]
fn drop_in_mixed_functions_leave_batch_paths_and_command_lines_intact() {
    let d = Deck::new();
    let deck = r#"simulator lang=spectre
parameters supply=2
simulator lang=spice
.func twice(x) {x*2}
V1 out 0 {twice(supply)}
.CONTROL
set filetype=ascii \
+ wr_singlescale
op
write "twice(1,2).raw"
wrdata "twice(3,4).dat" \
+ v(out)
.ENDC
.end"#;
    d.write("dut.sp", deck);
    assert_eq!(volts(&mut d.analysis("dc")), 4.);
    d.write("dut.sp", &deck.replace("+ v(out)", "+ v(out)\nlet delta=1"));
    failure(
        d.analysis("dc").output().unwrap(),
        "dut.sp:13: unsupported .control command: let",
    );
}

#[test]
fn drop_in_manager_roots_do_not_mix_missing_models_across_kits() {
    for (key, kit) in [
        ("VOLARE_HOME", "sky130A"),
        ("CIEL_HOME", "gf180mcuB"),
        ("IHP_PDK_ROOT", "ihp-sg13g2"),
        ("IHP_OPEN_PDK", "ihp-sg13g2"),
    ] {
        let d = Deck::new();
        d.write("dut.sp", "title\n.include $PDK/entry.inc");
        d.write(
            &format!("manager/{kit}/entry.inc"),
            "* corner\n.inc $PDK/bias.inc",
        );
        d.write(".volare/sky130B/bias.inc", "V1 out 0 8");
        let run = || {
            d.analysis("dc")
                .env(key, d.0.join("manager"))
                .output()
                .unwrap()
        };
        failure(run(), "entry.inc:2: cannot open include $PDK/bias.inc");
        d.write(&format!("manager/{kit}/bias.inc"), "V1 out 0 3");
        assert_eq!(volts(d.analysis("dc").env(key, d.0.join("manager"))), 3.);
    }
}

#[test]
fn drop_in_selected_include_keeps_explicit_kit_and_literal_dollar_directory() {
    let d = Deck::new();
    d.write("project/entry.inc", ".lib $PDK/corner.lib TT");
    d.write(
        "kits/$PDK copy/corner.lib",
        ".lib tt\n.inc '${PDK}/bias.inc'\n.endl",
    );
    d.write("kits/$PDK copy/bias.inc", "V1 out 0 4");
    for header in ["title", "simulator lang=spice"] {
        d.write("dut.sp", &format!("{header}\n.if 0\n.inc $PDK/absent.inc\n.else\n.include project/entry.inc\n.endif\n.end"));
        for kit in [PathBuf::from("kits/$PDK copy"), d.0.join("kits/$PDK copy")] {
            assert_eq!(volts(d.analysis("dc").env("PDK", kit)), 4.);
        }
    }
}

#[cfg(unix)]
#[test]
fn drop_in_volare_active_link_selects_the_nested_variant() {
    let d = Deck::new();
    d.write("dut.sp", "title\n.lib $PDK/corners.lib tt");
    d.write(
        ".volare/versions/selected/gf180mcuD/corners.lib",
        ".lib tt\n.inc $PDK/shared.inc\n.endl",
    );
    d.write(
        ".volare/versions/selected/gf180mcuD/shared.inc",
        "V1 out 0 9",
    );
    d.write(".volare/gf180mcuA/shared.inc", "V1 out 0 1");
    std::os::unix::fs::symlink("versions/selected/gf180mcuD", d.0.join(".volare/gf180mcuD"))
        .unwrap();
    assert_eq!(volts(&mut d.analysis("dc")), 9.);
}

#[test]
fn issue_1916_control_outputs_preserve_spectre_includes_from_spice() {
    let d = Deck::new();
    let divider = "simulator lang=spectre
subckt div (a b)
r1 (a b) resistor r=1k
r2 (b 0) resistor r=3k
ends div";
    d.write("parts/div.inc", divider);
    d.write(
        "parts/options.inc",
        &divider.replace("lang=spectre", "lang=spectre insensitive=yes"),
    );
    d.write("parts/wrapper.inc", ".inc div.inc");
    d.write("parts/guarded.inc", ".if 1\n.inc div.inc\n.endif");
    // A pure SPICE include can still require the batch reader for .func.
    d.write(
        "parts/spice.inc",
        ".func f(x) x*1k
.subckt div a b
R1 a b {f(1)}
R2 b 0 3k
.ends div",
    );
    d.write("parts/guarded-spice.inc", ".if 1\n.inc spice.inc\n.endif");
    d.write("parts/repeated.inc", "simulator lang=spice\n.inc spice.inc");
    d.write(
        "parts/inactive.inc",
        ".if 0\nsimulator lang=spectre\n.endif\n.inc spice.inc",
    );
    d.write(
        "parts/active.inc",
        &format!(".if 1\n{divider}\nsimulator lang=spice\n.endif"),
    );
    d.write(
        "parts/conditional.inc",
        ".if enabled\n.inc options.inc\n.else\n.inc repeated.inc\n.endif",
    );
    for header in [
        "simulator lang=spectre\nv1 (in 0) vsource dc=1\nsimulator lang=spice",
        "simulator lang=spice\nV1 in 0 1",
    ] {
        for enabled in [0, 1] {
            d.write(
                "mixed.scs",
                &format!(
                    "{header}
.include parts/conditional.inc
.param enabled={enabled}
X1 in out div
.control
op
let y = v(out)*2
print y
.endc"
                ),
            );
            let out = success(d.cli().arg("mixed.scs").output().unwrap());
            assert!(out.contains(" = 1.5000000000000000e0"), "{out}");
        }
    }
    for (file, output, command) in [
        ("div.inc", "", "let y = v(out)*2"),
        ("wrapper.inc", "", "save v(out)"),
        ("guarded.inc", "", "let y = v(out)*2"),
        ("div.inc", ".print op v(out)", ""),
        ("div.inc", ".save v(out)", ""),
        ("div.inc", "", "write out.raw v(out)"),
        ("div.inc", "", "wrdata out.dat v(out)"),
        ("spice.inc", "", "let y = v(out)*2"),
        ("guarded-spice.inc", "", "let y = v(out)*2"),
        ("repeated.inc", "", "let y = v(out)*2"),
        ("inactive.inc", "", "let y = v(out)*2"),
        ("active.inc", "", "let y = v(out)*2"),
    ] {
        let probe = if command.starts_with("let") {
            "y"
        } else {
            "v(out)*2"
        };
        d.write(
            "mixed.scs",
            &format!(
                "simulator lang=spectre
v1 (in 0) vsource dc=1
simulator lang=spice
.include \"parts/{file}\"
X1 in out div
{output}
.control
op
{command}
print {probe}
.endc"
            ),
        );
        let out = success(d.cli().arg("mixed.scs").output().unwrap());
        assert!(out.contains(" = 1.5000000000000000e0"), "{out}");
    }
    let data = fs::read_to_string(d.0.join("out.dat")).unwrap();
    assert_eq!(
        data.split_whitespace().last(),
        Some("7.5000000000000000e-1")
    );
    assert!(fs::metadata(d.0.join("out.raw")).unwrap().len() > 0);
}

#[test]
fn issue_1916_control_reports_missing_include_and_library_section() {
    let d = Deck::new();
    d.write("parts.lib", ".lib tt\n.param x=1\n.endl");
    for (include, reason) in [
        (".include absent.inc", "absent.inc"),
        (".lib parts.lib ss", "missing .lib section ss"),
    ] {
        for header in [
            "simulator lang=spice\nV1 out 0 1",
            "simulator lang=spectre\nv1 (out 0) vsource dc=1\nsimulator lang=spice",
        ] {
            d.write(
                "mixed.scs",
                &format!("{header}\n{include}\n.control\nop\nlet y = v(out)\nprint y\n.endc"),
            );
            failure(d.cli().arg("mixed.scs").output().unwrap(), reason);
        }
    }
}

#[test]
fn issue_1916_spice_library_section_takes_precedence_over_spectre_preamble() {
    let d = Deck::new();
    d.write(
        "models.lib",
        "simulator lang=spectre
simulator lang=spice
.lib tt
.param rt=1k
.endl tt",
    );
    let divider = ".lib \"models.lib\" tt
V1 in 0 1
R1 in out {rt}
R2 out 0 3k
.op";
    d.write("plain.sp", &format!("* plain SPICE\n{divider}\n.end"));
    assert_eq!(
        volts(d.cli().args(["dc", "plain.sp", "--probe", "v(out)"])),
        0.75
    );
    d.write(
        "alter.sp",
        &format!("simulator lang=spice\n{divider}\n.alter higher bias\nV1 in 0 2\n.end"),
    );
    let output = d
        .cli()
        .args(["dc", "alter.sp", "--probe", "v(out)"])
        .output()
        .unwrap();
    assert_eq!(success(output), "alter,v(out)\n0,0.75\n1,1.5\n");
}

#[test]
fn issue_1916_spice_header_selects_a_spectre_library_section() {
    let d = Deck::new();
    let sections = "section tt
parameters rt=1k
endsection tt
section ss
parameters rt=3k
endsection ss";
    d.write(
        "corners.lib",
        &format!("simulator lang=spectre\n{sections}"),
    );
    d.write("corners.scs", sections);
    for file in ["corners.lib", "corners.scs"] {
        d.write(
            "dut.sp",
            &format!(
                "simulator lang=spice
.lib \"{file}\" tt
V1 in 0 1
R1 in out {{rt}}
R2 out 0 3k
.op"
            ),
        );
        assert_eq!(volts(&mut d.analysis("dc")), 0.75, "{file}");
    }
}

#[test]
fn issue_1917_spice_directives_after_alter_apply_to_every_epoch() {
    let d = Deck::new();
    let base = "simulator lang=spectre
parameters rr=1k
v1 (in 0) vsource dc=1
r1 (in out) resistor r=rr
simulator lang=spice
R2 out 0 {extra}
simulator lang=spectre";
    let runs = "t1 tran stop=1u step=1n
a1 alter param=rr value=3k
t2 tran stop=1u step=1n";
    let cards = "simulator lang=spice
.Meas tran x max v(out)
.measure tran y min v(out)
.save v(out)
.print tran v(out)
.probe v(out)
.plot tran v(out)
.width out=80
.assert v(out) max=2
.options reltol=1e-4
.param extra=1k
.ic v(in)=1
.temp 27
simulator lang=spectre";
    let run = |body: String| {
        d.write("mixed.scs", &format!("{base}\n{body}"));
        success(d.cli().args(["compat", "mixed.scs"]).output().unwrap());
        let output = d.cli().arg("mixed.scs").output().unwrap();
        let warnings = String::from_utf8_lossy(&output.stderr);
        for card in [".plot", ".width"] {
            assert_eq!(
                warnings.matches(&format!("ignoring {card}")).count(),
                1,
                "{warnings}"
            );
        }
        success(output)
    };
    let after = run(format!("{runs}\n{cards}"));
    assert_eq!(after, run(format!("{cards}\n{runs}")));
    assert!(after.contains("x = 5.00000000e-1"), "{after}");
    assert!(after.contains("x = 2.50000000e-1"), "{after}");
    assert_eq!(after.matches("SOA ").count(), 2);
    d.write(
        "mixed.scs",
        &format!("{base}\n{runs}\nsimulator lang=spice\n.param extra=1k\n.SaVe v(out)\n.PRINT tran v(in)\n.ProBe i(v1)"),
    );
    let csv = success(d.cli().args(["sim", "mixed.scs"]).output().unwrap());
    assert_eq!(csv.lines().next(), Some("alter,time_s,v(out),v(in),i(v1)"));
    for (card, reason) in [
        ("R3 out 0 1k", "expected analysis or alter"),
        (".step param rr list 1k 2k", ".step must precede"),
    ] {
        d.write(
            "mixed.scs",
            &format!("{base}\n{runs}\nsimulator lang=spice\n{card}"),
        );
        failure(d.cli().arg("mixed.scs").output().unwrap(), reason);
    }
}

#[test]
fn issue_910_mixed_control_executes_the_program_in_direct_and_batch_runs() {
    let source = include_str!("../../../../tests/fixtures/issues/0910/repro.scs");
    for batch in [false, true] {
        let d = Deck::new();
        d.write("mixed.scs", source);
        let raw = d.0.join("ctl.raw");
        let compat = success(d.cli().args(["compat", "mixed.scs"]).output().unwrap());
        assert!(
            compat.contains("0 unsupported, 0 silent ignores"),
            "{compat}"
        );
        assert!(!raw.exists());
        let mut cmd = d.cli();
        if batch {
            cmd.arg("-b");
        }
        let out = success(cmd.arg("mixed.scs").output().unwrap());
        assert_eq!(
            out,
            "q = 0.0000000000000000e0\nq = 2.0000000000000000e0\nq = 2.0000000000000000e0\ntran  3 points\n"
        );
        let bytes = fs::read(raw).unwrap();
        let header = String::from_utf8_lossy(&bytes);
        assert!(
            header.contains("No. Points: 3") && header.contains("v(out)"),
            "{header}"
        );
    }

    let d = Deck::new();
    let minimal = source
        .replace("type=pulse val0=0 val1=1 rise=1n", "dc=1")
        .replace(
            "let q=v(out)*2\nprint q\nwrite ctl.raw v(out)",
            "print v(out)",
        );
    d.write("minimal.scs", &minimal);
    let out = success(d.cli().arg("minimal.scs").output().unwrap());
    assert_eq!(out.matches("v(out) = 1.0000000000000000e0").count(), 3);
    assert!(out.ends_with("tran  3 points\n"), "{out}");
}

#[test]
fn issue_910_mixed_run_uses_declarations_and_measures_each_plot_once() {
    let d = Deck::new();
    let source = include_str!("../../../../tests/fixtures/issues/0910/repro.scs")
        .replace("type=pulse val0=0 val1=1 rise=1n", "dc=1 mag=1\nsave out");
    let deck = source.replace(
        "simulator lang=spice",
        "t1 tran stop=2n step=1n\nsimulator lang=spice",
    );
    d.write(
        "mixed.scs",
        &deck.replace(
            "tran 1n 2n",
            "run\nmeas tran peak max v(out)\nset wr_vecnames\nwrdata values.dat v(out)",
        ),
    );
    let out = success(d.cli().arg("mixed.scs").output().unwrap());
    assert_eq!(out.matches("tran  3 points").count(), 1, "{out}");
    assert!(out.contains(".meas peak = 1.00000000e0"), "{out}");
    let data = fs::read_to_string(d.0.join("values.dat")).unwrap();
    assert_eq!(data.lines().next(), Some("time v(out)"));
    assert_eq!(data.lines().count(), 4);

    d.write(
        "mixed.scs",
        &deck.replace("tran 1n 2n", "op\ndc v1 0 1 0.5\nac lin 2 1k 2k\nrun\nrun"),
    );
    let out = success(d.cli().arg("mixed.scs").output().unwrap());
    assert!(
        out.ends_with("op  1 point\ndc  3 points\nac  2 points\ntran  3 points\ntran  3 points\n"),
        "{out}"
    );

    let timed = source
        .replace("tran 1n 2n", "op\ntran 1n 2n")
        .replace("let q=v(out)*2", "let q=time");
    d.write("timed.scs", &timed);
    success(d.cli().args(["compat", "timed.scs"]).output().unwrap());
    let out = success(d.cli().arg("timed.scs").output().unwrap());
    assert!(out.ends_with("op  1 point\ntran  3 points\n"), "{out}");
    d.write("timed.scs", &timed.replace("tran 1n 2n\n", ""));
    let check = d.cli().args(["compat", "timed.scs"]).output().unwrap();
    assert_eq!(check.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&check.stdout).contains("unknown vector time"));

    d.write("missing.scs", &source.replace("tran 1n 2n", "run"));
    failure(
        d.cli().arg("missing.scs").output().unwrap(),
        ".control run requires a deck analysis",
    );
    assert!(!d
        .cli()
        .args(["compat", "missing.scs"])
        .output()
        .unwrap()
        .status
        .success());
}

// Compare the entire full-precision report except for the worker count.
fn spectre_report(deck: &str) -> String {
    let d = Deck::new();
    d.write("dut.scs", deck);
    let run = |threads| {
        success(
            d.cli()
                .env("RAYON_NUM_THREADS", threads)
                .args(["dut.scs", "--json", "--threads", threads])
                .output()
                .unwrap(),
        )
    };
    let serial = run("1");
    assert_eq!(
        serial,
        run("4").replacen(r#""threads":4"#, r#""threads":1"#, 1)
    );
    serial
}

#[test]
fn issue_2014_spectre_dc_measurements_prefer_the_sweep_in_each_epoch() {
    let divider = "simulator lang=spectre
parameters bias=2
V1 (in 0) vsource dc=bias
R1 (in out) resistor r=1k
R2 (out 0) resistor r=1k";
    let sweep = "scan dc dev=V1 start=0 stop=2 step=1";
    for analyses in [
        format!("biasOp dc\n{sweep}"),
        format!("{sweep}\nbiasOp dc annotate=status"),
    ] {
        let report = json::parse(&spectre_report(&format!(
            "{divider}\n{analyses}\nsimulator lang=spice
.meas dc mid find v(out) at=1
.measure dc span pp v(out)"
        )));
        let runs = report["runs"].array();
        assert_eq!(runs.len(), 2);
        let find = |kind| {
            runs.iter()
                .find(|r| r["analysis"].string() == kind)
                .unwrap()
        };
        assert!(matches!(&find("op")["measurements"], json::Json::Object(m) if m.is_empty()));
        let dc = &find("dc")["measurements"];
        assert_eq!(dc["mid"].number(), 0.5);
        assert_eq!(dc["span"].number(), 1.);
    }

    // A sweep in a later epoch must leave the base OP measurement intact.
    let report = json::parse(&spectre_report(&format!(
        "{divider}
simulator lang=spice
.meas dc span pp v(out)
simulator lang=spectre
biasOp dc
change alter param=bias value=1
{sweep}"
    )));
    let runs = report["runs"].array();
    assert_eq!(runs[0]["measurements"]["span"].number(), 0.);
    assert_eq!(runs[1]["measurements"]["span"].number(), 1.);
}

#[test]
fn issue_2015_spectre_sweep_parameter_can_contain_a_source_master() {
    // A statistics block may also span lines in the middle of a statement.
    let stats = "statistics {
  process { vary my_vsource dist=gauss std=1u
  }
}";
    for (name, block) in [("isource_val", ""), ("my_vsource", stats)] {
        let report = json::parse(&spectre_report(&format!(
            "simulator lang=spectre
parameters {name}=1m
I1 (0 out) isource dc={name}
R2 (out 0) resistor r=1k
{block}
sw sweep param={name} values=[1m 3m] {{
op1 dc
}}"
        )));
        let runs = report["runs"].array();
        assert_eq!(runs.len(), 2);
        for (run, volts) in runs.iter().zip([1., 3.]) {
            assert_eq!(run["table"]["rows"].array()[0].at(0), volts);
        }
    }
}

#[test]
fn issue_2016_spectre_mtline_matrix_entries_keep_spaced_operators() {
    // Include AC so the comparison exercises the inductance as well as DC loss.
    let line = |inductance| {
        spectre_report(&format!(
            "simulator lang=spectre
parameters l0=125n
V1 (in 0) vsource dc=1 mag=1
T1 (in out 0 0) mtline len=1 l=[{inductance}] c=[100p] r=[5]
R2 (out 0) resistor r=100
op1 dc
ac1 ac freq=1M"
        ))
    };
    let reference = line("250n");
    let report = json::parse(&reference);
    let out = report["runs"].array()[0]["table"]["rows"].array()[0].at(1);
    assert!((out - 100. / 105.).abs() < 1e-14);
    for expression in ["l0 * 2", "l0 + l0"] {
        assert_eq!(line(expression), reference);
    }
}

#[test]
fn issue_2017_spectre_statistics_allow_spice_temperature_and_resistor_sweeps() {
    let divider = "simulator lang=spectre
parameters r=1k
v1 (in 0) vsource dc=1
r1 (in out) resistor r=r tc1=1m";
    let load = "r2 (out 0) resistor r=1k";
    let stats = "statistics {
  process {
    vary r dist=gauss std=10
  }
}";
    for (axis, at, expected) in [
        ("temp 27 127 100", "127", 1. / 2.1),
        ("R2 1k 2k 1k", "2k", 2. / 3.),
    ] {
        let cards = format!("simulator lang=spice\n.dc {axis}\n.meas dc hot find v(out) at={at}");
        let nominal = spectre_report(&format!("{divider}\n{load}\n{cards}"));
        let report = json::parse(&nominal);
        let hot = report["runs"].array()[0]["measurements"]["hot"].number();
        assert!((hot - expected).abs() < 1e-14);
        assert_eq!(
            spectre_report(&format!("{divider}\n{load}\n{stats}\n{cards}")),
            nominal
        );
        // A structural branch builds a separate copy of the sweep schedule.
        assert_eq!(
            spectre_report(&format!(
                "{divider}\nif (r > 0) {{ {load} }}\n{stats}\n{cards}"
            )),
            nominal
        );
    }
}

#[test]
fn mixed_control_repeats_a_conditional_spectre_dc_parameter_curve() {
    let d = Deck::new();
    let divider = include_str!("../../../../tests/fixtures/issues/1343/m.scs").replace(
        "R2 (out 0)",
        "if (vin > 1) { R3 (out 0) resistor r=1k }\nR2 (out 0)",
    );
    let deck = format!(
        "{divider}\n.control\nrun\nprint length(v(out))\nrun\nprint length(v(out))\n.endc\n"
    );
    d.write("curve.scs", &deck);
    let out = success(d.cli().arg("curve.scs").output().unwrap());
    assert_eq!(out.matches("dc  3 points").count(), 2, "{out}");
    assert_eq!(out.matches("length(v(out)) = 3.").count(), 2, "{out}");
    assert_eq!(
        out.matches(".meas span = 6.66666667e-1").count(),
        2,
        "{out}"
    );

    // A later point may change the circuit but cannot add a command.
    let extra = "simulator lang=spectre
if (vin > 1) {
simulator lang=spice
.control
print v(out)
.endc
simulator lang=spectre
}";
    d.write("changed.scs", &format!("{deck}{extra}\n"));
    failure(
        d.cli().arg("changed.scs").output().unwrap(),
        "structural condition changes the control program",
    );
}

#[test]
fn issue_911_mixed_output_cards_select_ordered_signals_and_report_unknown_probes() {
    let d = Deck::new();
    let source = include_str!("../../../../tests/fixtures/issues/0911/repro.scs");
    let print = ".print tran v(in,o)";
    for (card, columns, values) in [
        (print, "\"v(in,o)\"", "0.5"),
        (".save v(o)", "v(o)", "0.5"),
        (".probe v(o)", "v(o)", "0.5"),
        (
            ".SAVE v(o)
simulator lang=spectre
save v1:p
simulator lang=spice
.print tran V(in,
+ o)
.probe v(o)
.print dc v(in)",
            "v(o),i(v1),\"v(in,o)\"",
            "0.5,-0.0005,0.5",
        ),
    ] {
        d.write("mixed.scs", &source.replace(print, card));
        success(
            d.cli()
                .args(["mixed.scs", "-o", "out.csv"])
                .output()
                .unwrap(),
        );
        let csv = fs::read_to_string(d.0.join("out.csv")).unwrap();
        assert_eq!(
            csv,
            format!("time_s,{columns}\n0,{values}\n0.000000001,{values}\n")
        );
        let sim = success(d.cli().args(["sim", "mixed.scs"]).output().unwrap());
        assert_eq!(sim.lines().next().unwrap(), format!("time_s,{columns}"));
    }
    d.write("mixed.scs", &source.replace(print, ".save v(nope)"));
    for args in [vec!["mixed.scs", "-o", "bad.csv"], vec!["sim", "mixed.scs"]] {
        let bad = d.cli().args(args).output().unwrap();
        assert_eq!(bad.status.code(), Some(3));
        failure(bad, "mixed.scs:7: .save v(nope): unknown probe v(nope)");
    }
    assert!(!d.0.join("bad.csv").exists());
    let compat = d.cli().args(["compat", "mixed.scs"]).output().unwrap();
    assert!(!compat.status.success());
    assert!(String::from_utf8_lossy(&compat.stdout).contains("unsupported .save v(nope)"));
}

#[test]
fn issue_911_mixed_sweep_keeps_differential_outputs_for_sim_and_control() {
    let d = Deck::new();
    let source = include_str!("../../../../tests/fixtures/issues/0911/repro.scs")
        .replace(
            "v1 (in 0) vsource dc=1",
            "parameters x=1
if (x > 1) {
v1 (in 0) vsource dc=2
} else {
v1 (in 0) vsource dc=1
}",
        )
        .replace(".print", ".step param x list 1 2\n.print");
    d.write("sweep.scs", &source);
    let sim = success(d.cli().args(["sim", "sweep.scs"]).output().unwrap());
    assert_eq!(sim.lines().next(), Some("x,time_s,\"v(in,o)\""));
    let drops: Vec<f64> = sim
        .lines()
        .skip(1)
        .map(|r| r.rsplit_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(drops, [0.5, 1.0]);

    d.write("sweep.scs", &format!("{source}.include commands.inc\n"));
    d.write(
        "commands.inc",
        ".control\nrun\nlet drop=v(in,o)\nprint drop\n.endc",
    );
    let out = success(d.cli().arg("sweep.scs").output().unwrap());
    assert_eq!(out.matches("tran  2 points").count(), 2, "{out}");
    assert!(out.contains("drop = 1.0000000000000000e0"), "{out}");
}

#[test]
fn issue_980_mixed_flux_retains_branch_current_and_scoped_nonlinear_law() {
    let d = Deck::new();
    let source = include_str!("../../../../tests/fixtures/issues/0980/repro.scs");
    for native in ["o1 options temp=27", "rq (q 0) resistor r=1k"] {
        d.write("mixed.scs", &source.replace("o1 options temp=27", native));
        let out = success(
            d.cli()
                .args(["dc", "mixed.scs", "--probe", "v(b),v(c),i(l1)"])
                .output()
                .unwrap(),
        );
        let row: Vec<f64> = out
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .map(|x| x.parse().unwrap())
            .collect();
        // L1 shorts b to c at DC, leaving R2 and R3 in parallel.
        assert_eq!(row.len(), 3);
        for (actual, expected) in row.iter().zip([1. / 3., 1. / 3., 1. / 3000.]) {
            assert!((actual - expected).abs() < 1e-14, "{out}");
        }
    }

    let scoped = source.replace(
        "L1 b c flux={1u*x}",
        ".subckt coil p n induct=1u\nL1 p n FlUx = {induct*tanh(x)}\n.ends\nX1 b c coil",
    );
    let transient = scoped
        .replace("DC 1", "PULSE(0 1 0 1n)")
        .replace(".op", ".tran 1n 10n");
    for (deck, command, args) in [
        (&scoped, "dc", &["--probe", "i(x1.l1)"][..]),
        (
            &scoped,
            "ac",
            &["--probe", "v(c)", "--source", "V1", "--start", "1e6"],
        ),
        (&transient, "sim", &["--probe", "v(c)"]),
    ] {
        let body = deck.split_once("simulator lang=spice\n").unwrap().1;
        d.write("mixed.scs", deck);
        d.write("plain.sp", &format!("reference\n{body}"));
        let run = |file| success(d.cli().args([command, file]).args(args).output().unwrap());
        assert_eq!(run("mixed.scs"), run("plain.sp"), "{command}");
    }
}

#[test]
fn issue_1071_spectre_save_all_includes_default_source_currents() {
    let d = Deck::new();
    let source = include_str!("../../../../tests/fixtures/issues/1071/repro.scs");
    for mode in ["allpub", "all"] {
        let deck = source.replace("allpub", mode);
        d.write("all.scs", &deck);
        let op = success(d.cli().args(["op", "all.scs"]).output().unwrap());
        assert_eq!(op, "v(in),v(out),i(v1)\n1,0.5,-0.0005\n");
        for analysis in [
            "o1 dc",
            "t1 tran stop=2n step=1n",
            "d1 dc dev=V1 param=dc start=0 stop=1 step=0.5",
            "a1 ac start=1k stop=2k lin=2",
        ] {
            let deck = deck
                .replace("o1 dc", analysis)
                .replace("dc=1", "dc=1 mag=1");
            let run = |text| {
                d.write("all.scs", text);
                success(d.cli().args(["all.scs", "-o", "all.csv"]).output().unwrap());
                fs::read_to_string(d.0.join("all.csv")).unwrap()
            };
            let csv = run(&deck);
            let default = deck.replace(&format!("saveOptions options save={mode}\n"), "");
            assert_eq!(csv, run(&default), "{mode} {analysis}");
            assert!(csv.contains("i(v1)") && csv.contains("-0.0005"), "{csv}");
        }
    }
    for selection in [
        "save *",
        "s options save=allpub currents=none",
        "s options save=all\nc options currents=none",
    ] {
        d.write(
            "nodes.scs",
            &source.replace("saveOptions options save=allpub", selection),
        );
        let op = success(d.cli().args(["op", "nodes.scs"]).output().unwrap());
        assert_eq!(op, "v(in),v(out)\n1,0.5\n");
    }
}
