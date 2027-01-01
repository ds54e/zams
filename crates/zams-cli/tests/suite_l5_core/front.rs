#[path = "../support/analysis_command.rs"]
mod analysis_command;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/result.rs"]
mod result;
use result::serial_provenance;
#[cfg(unix)]
use std::path::Path;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

#[path = "../front/behavioral.rs"]
mod behavioral;
#[path = "../support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

struct Deck(PathBuf);
impl Deck {
    fn new(src: &str) -> Self {
        let deck = Self(test_dir::create("xezim-front"));
        deck.write("test.sp", src);
        deck
    }
    fn write(&self, name: &str, s: &str) {
        fs::write(self.0.join(name), s).unwrap();
    }
    fn run(&self, cmd: &str, args: &[&str]) -> Output {
        self.run_netlist("test.sp", cmd, args)
    }
    fn command(&self, name: &str, cmd: &str, args: &[&str]) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        command
            .current_dir(&self.0)
            .args(analysis_command::args(cmd))
            .args(["--netlist", name])
            .args(args);
        command
    }
    fn run_netlist(&self, name: &str, cmd: &str, args: &[&str]) -> Output {
        self.command(name, cmd, args).output().unwrap()
    }
    fn formatted(&self, cmd: &str, args: &[&str], format: &str) -> Output {
        let mut command = self.command("test.sp", cmd, args);
        if format == "json" {
            let path = self.0.join("all.json");
            let mut out = command.arg("-o").arg(&path).output().unwrap();
            if out.status.success() {
                out.stdout = fs::read(path).unwrap();
            }
            out
        } else {
            command.args(["--format", format]).output().unwrap()
        }
    }
    fn run_exact(&self, cmd: &str, args: &[&str]) -> Output {
        self.run_exact_workers(cmd, args, &["4"])
    }
    fn run_exact_workers(&self, cmd: &str, args: &[&str], workers: &[&str]) -> Output {
        let run = |n| {
            self.command("test.sp", cmd, args)
                .args(["--threads", n])
                .env("RAYON_NUM_THREADS", n)
                .output()
                .unwrap()
        };
        // CSV uses round-trip precision. Compare every field and diagnostic.
        let serial = run("1");
        for &n in workers {
            assert_eq!(serial, run(n));
        }
        serial
    }
}
impl Drop for Deck {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn output(run: Output) -> String {
    let body = String::from_utf8_lossy(&run.stdout);
    let code = if body.contains(r#""violated":true"#) {
        1
    } else if body.contains(r#""violated":null"#) {
        5
    } else {
        0
    };
    assert_eq!(
        run.status.code(),
        Some(code),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    String::from_utf8(run.stdout).unwrap()
}
fn assert_input_error(output: &Output) {
    assert_eq!(output.status.code(), Some(3), "{output:?}");
    let doc = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    assert_eq!(doc["exit_code"].number(), 3.);
    assert!(doc["runs"].array().is_empty());
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b}");
}

fn deterministic_rows(deck: &Deck, analysis: &str, probe: &str) -> Vec<Vec<f64>> {
    let run = |threads: &str| {
        let csv = output(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&deck.0)
                .env("RAYON_NUM_THREADS", threads)
                .args([analysis, "--netlist", "test.sp"])
                .args(["--probe", probe, "--threads", threads])
                .output()
                .unwrap(),
        );
        csv.lines()
            .skip(1)
            .map(|line| {
                line.split(',')
                    .map(|s| s.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let rows = run("1");
    let parallel = run("4");
    assert_eq!(rows.len(), parallel.len());
    for (a, b) in rows.iter().zip(&parallel) {
        let bits = |row: &[f64]| row.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(a), bits(b), "{a:?} vs {b:?}");
    }
    rows
}

#[test]
fn issue_1546_balanced_sensors_and_grounded_guard() {
    let src = "balanced bridge
V1 in 0 DC 1
R1 in b 1k
R2 b 0 500
R3 in bn 1k
R4 bn 0 500
H1 b q1 V1x 392.63
V1x q1 q 0
H2 q q2 V2x 638.97
V2x q2 bn 0
.end";
    let deck = Deck::new(src);
    let dc = || deterministic_rows(&deck, "dc", "v(b),v(bn),i(v1x),i(v2x)");
    let row = &dc()[0];
    close(row[0], 1. / 3., 1e-15);
    close(row[1], 1. / 3., 1e-15);
    assert_eq!(&row[2..], &[0., 0.]);
    deck.write("test.sp", &src.replace("R4 bn 0 500", "R4 bn 0 500.001"));
    let current =
        (1. / 3. - 500.001 / 1500.001) / (1000. / 3. + 392.63 + 638.97 + 500001. / 1500.001);
    for &i in &dc()[0][2..] {
        close(i, current, 1e-18);
    }

    let guard = Deck::new(
        "grounded guard
V1 s 0 PULSE(0.5 1 1n 1n 1n 5n 20n)
Rs s a 50
Rl b 0 50
W1 N=2 a 0 0 b 0 0 RLGCMODEL=m L=0.1
.model m W MODELTYPE=RLGC N=2 Lo=300n 40n 280n Co=120p -10p 130p Ro=5 0 5
.tran 0.1n 10n
.end",
    );
    let wave = deterministic_rows(&guard, "sim", "v(b)");
    close(wave[0][1], 25. / 100.5, 1e-12);
    assert!(wave.iter().any(|row| row[1] > 0.45));
}

#[test]
fn issue_2002_meyer_gate_keeps_the_disabled_pad_dc_solution() {
    let src = "Disabled pad forced above VDD
.model n nmos level=1 vto=0.4 kp=200u tox=4n
.model p pmos level=1 vto=-0.4 kp=90u tox=4n
mi1 enb en 0 0 n w=2u l=0.1u
mi2 enb en vdd vdd p w=4u l=0.1u
mp2 up en vdd vdd p w=4u l=0.1u
mp4 p1 enb vdd vdd p w=8u l=0.1u
mpo y up vdd vdd p w=160u l=0.1u
Vdd vdd 0 1.5
Ve en 0 0
Vpad y 0 3.0";
    let deck = Deck::new(src);
    let op = |threads| output(deck.run("op", &["--threads", threads]));
    let serial = op("1");
    assert_eq!(serial, op("4"));
    deck.write("test.sp", &src.replace(" tox=4n", ""));
    assert_eq!(serial, op("1"));
    let mut lines = serial.lines();
    let names = lines.next().unwrap();
    let values = lines.next().unwrap();
    let read = |name| {
        let i = names.split(',').position(|s| s == name).unwrap();
        values.split(',').nth(i).unwrap().parse::<f64>().unwrap()
    };
    close(read("v(up)"), 1.5, 1e-9);
    close(read("v(p1)"), 1.5, 1e-9);
    close(read("i(vpad)") / -1.5357e11, 1., 1e-5);
}

#[test]
fn indexed_bus_probes_keep_extracted_tap_suffixes() {
    let deck = Deck::new(
        "extracted divider
V1 bus(4) 0 2
R$1 bus(4) bus(4):1 1k
R$2 bus(4):1 0 1k
.dc V1 0 2 1
.end",
    );
    assert_eq!(
        deterministic_rows(&deck, "dc", "v(bus(4)),v(bus(4):1)"),
        [[0., 0., 0.], [1., 1., 0.5], [2., 2., 1.]]
    );
}

#[test]
fn poly_spacing_and_continued_library_match_across_workers() {
    let deck = Deck::new("");
    deck.write(
        "models.lib",
        ".lib tt//typical\n.include\n+ .//gains.inc\n.endl tt",
    );
    deck.write("gains.inc", ".param gain='0.5 + ; first\n+ 0.5' ; total");
    for keyword in ["POLY(2)", "POLY (2)"] {
        deck.write(
            "test.sp",
            &format!(
                "two controls
.lib .//models.lib
+ tt
Va a 0 1
Vb (b 0) DC(2)
E1 out 0 {keyword} a 0 b 0 0 {{gain}} 1
G1 g 0 {keyword} a 0 b 0 0 1 1
R1 g 0 1$load
R2 out 0 1k
.dc Va 0 2 1
.end"
            ),
        );
        assert_eq!(
            deterministic_rows(&deck, "dc", "v(out),v(g)"),
            [[0., 2., -2.], [1., 3., -3.], [2., 4., -4.]]
        );
    }
}

#[test]
fn issue_2078_mixed_k_and_w_resolve_spectre_branch_names() {
    let coils = "simulator lang=spectre
vs (in 0) vsource mag=1
rs (in p) resistor r=10
pri (p 0) inductor l=1m ic=0
sec (s 0) inductor l=4m ic=0
rl (s 0) resistor r=100
a1 ac start=1k stop=1k
simulator lang=spice
K1 pri sec 0.5";
    let switch = "simulator lang=spectre
is (0 m) isource dc=2m
mon (m 0) vsource dc=0 mag=0
vb (b 0) vsource dc=1
rl (s 0) resistor r=1k
simulator lang=spice
W1 b s mon sm
.model sm csw it=1m ih=0.1m ron=1 roff=1meg";
    let deck = Deck::new(coils);
    let response = deterministic_rows(&deck, "ac", "v(s)");
    deck.write("test.sp", &coils.replace(" ic=0", ""));
    assert_eq!(response, deterministic_rows(&deck, "ac", "v(s)"));
    deck.write("test.sp", switch);
    let bias = deterministic_rows(&deck, "dc", "v(s)");
    close(bias[0][0], 1000. / 1001., 1e-10);
}

#[test]
fn issue_2074_k_card_binds_ngspice_and_short_winding_paths() {
    let src = "coupled coils
.subckt coil a b
L1 a b 1u
.ends
V1 in 0 AC 1
R1 in p 100
K1 l.x1.l1 l.x2.l1 0.5
X1 p 0 coil
X2 s 0 coil
R2 s 0 100
.ac lin 1 10meg 10meg";
    let deck = Deck::new(src);
    let rows = deterministic_rows(&deck, "ac", "v(s)");
    // 100 X / (Z² - X²), with Z = 100 + jwL and X = jwL/2.
    close(rows[0][1], 0.1902914921011104, 1e-14);
    close(rows[0][2], 0.10659278145920874, 1e-14);
    deck.write("test.sp", &src.replace("l.x", "x"));
    assert_eq!(rows, deterministic_rows(&deck, "ac", "v(s)"));

    for (second, reason) in [
        ("X1.L1", "self-coupling of inductor x1.l1"),
        ("l.x9.l1", "unknown coupled inductor l.x9.l1"),
    ] {
        deck.write("test.sp", &src.replace("l.x2.l1", second));
        let run = deck.run("ac", &["--probe", "v(s)"]);
        assert_eq!(run.status.code(), Some(3));
        assert!(
            String::from_utf8_lossy(&run.stderr).contains(reason),
            "{run:?}"
        );
    }
}

#[test]
fn issue_2075_eg_value_accepts_delimited_laws_without_equals() {
    for (e, g) in [
        ("VALUE {2*v(in)}", "VALUE {1m*v(in)}"),
        ("Value '2 * v(in)'", "value '1m * v(in)'"),
        ("VALUE={2*v(in)}", "VALUE={1m*v(in)}"),
        ("value 0 2", "value 0 1m"),
    ] {
        let deck = Deck::new(&format!(
            "behavioral sources and a linear control named value
V1 in 0 0.3
V2 value 0 0.3
E1 a 0 {e}
R1 a 0 1k
G1 0 b {g}
R2 b 0 1k
.op"
        ));
        assert_eq!(deterministic_rows(&deck, "dc", "v(a),v(b)"), [[0.6, 0.3]]);
    }
}

#[test]
fn issue_2076_tline_zo_and_z0_share_one_impedance() {
    let src = "matched line
V1 in 0 AC 1
R1 in a 50
T1 a 0 b 0 ZO=50 TD=1n
R2 b 0 100
.ac lin 1 100meg 100meg";
    let deck = Deck::new(src);
    let rows = deterministic_rows(&deck, "ac", "v(b)");
    let phase = -0.2 * std::f64::consts::PI;
    close(rows[0][1], 2. / 3. * phase.cos(), 1e-14);
    close(rows[0][2], 2. / 3. * phase.sin(), 1e-14);
    deck.write("test.sp", &src.replace("ZO", "Z0"));
    assert_eq!(rows, deterministic_rows(&deck, "ac", "v(b)"));
    deck.write("test.sp", &src.replace("ZO", "Z0=50 ZO"));
    let run = deck.run("ac", &["--probe", "v(b)"]);
    assert_eq!(run.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&run.stderr).contains("repeated Tline parameter"));
}

#[test]
fn issue_2077_spice_dc_uses_the_spectre_source_type() {
    let src = "simulator lang=spectre
ref (in 0) vsource dc=1
r1 (in out) resistor r=1k
r2 (out 0) resistor r=1k
simulator lang=spice
.dc ref 0 2 1";
    let deck = Deck::new(src);
    assert_eq!(
        deterministic_rows(&deck, "dc", "v(out)"),
        [[0., 0.], [1., 0.5], [2., 1.]]
    );
    deck.write("test.sp", &src.replace("ref 0 2 1", "REF list 2 0 1"));
    assert_eq!(
        deterministic_rows(&deck, "dc", "v(out)"),
        [[2., 1.], [0., 0.], [1., 0.5]]
    );
    // Both names begin with R. Only the slow axis changes a resistance.
    deck.write("test.sp", &src.replace("0 2 1", "0 1 1 r1 1k 3k 2k"));
    assert_eq!(
        deterministic_rows(&deck, "dc", "v(out)"),
        [
            [1000., 0., 0.],
            [1000., 1., 0.5],
            [3000., 0., 0.],
            [3000., 1., 0.25],
        ]
    );
}

#[test]
fn ldo_with_a_milliohm_supply_wire_reaches_regulation_and_dropout() {
    let circuit = "PMOS LDO
.param vin=2.05
Vin in 0 {vin}
Vref ref 0 1.2
Iload out 0 5m
Mt t bias 0 0 nm w=20u l=1u
Mb bias bias 0 0 nm w=20u l=1u
Ib in bias 20u
M1 x fb t 0 nm w=50u l=1u
M2 g ref t 0 nm w=50u l=1u
M3 x x in in pm w=20u l=1u
M4 g x in in pm w=20u l=1u
Mp o2 g ins in pm w=2000u l=0.5u
Vpr o2 out 0
R1 out fb 50k
R2 fb 0 100k
Co out 0 100n
Rs in 0 1meg
Rb in ins 1m
.model nm nmos level=1 vto=0.4 kp=200u lambda=0.05
.model pm pmos level=1 vto=-0.4 kp=80u lambda=0.08
.op
.end";
    let deck = Deck::new(circuit);
    for vin in ["2.047", "2.05", "2.054"] {
        deck.write("test.sp", &circuit.replace("2.05", vin));
        let csv = output(deck.run("op", &["--threads", "1"]));
        let mut lines = csv.lines();
        let i = lines
            .next()
            .unwrap()
            .split(',')
            .position(|s| s == "v(out)")
            .unwrap();
        let v = lines
            .next()
            .unwrap()
            .split(',')
            .nth(i)
            .unwrap()
            .parse()
            .unwrap();
        // ngspice-47 at 2.05 V, within 1 uV across this supply interval.
        close(v, 1.799731, 1e-6);
    }
    deck.write("test.sp", &circuit.replace("2.05", "2.5"));
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&deck.0)
        .args([
            "fom",
            "ldo",
            "test.sp",
            "--param",
            "R1",
            "--dropout",
            "1.7,1.6,2.5",
            "--json",
        ])
        .output()
        .unwrap();
    let report = json::parse(&output(result));
    let dropout = report["summary"]["metrics"]
        .array()
        .iter()
        .find(|m| m["name"].string() == "dropout_v")
        .unwrap();
    close(dropout["value"].number(), 0.025476, 1e-6);
}

#[test]
fn dotted_pad_ground_and_erc_filter_bind_the_same_nodes_as_probes() {
    let deck = Deck::new(
        "wire
V1 vdd.1 0 1
Rs vdd.1 vdd1 1
Ib load vs.1 1m
Rr vs.1 0 2
Cd load 0 1p
.tran 1n 10n
.end",
    );
    deck.write(
        "wire.spef",
        "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 FF
*D_NET vdd1 0
*RES
1 vdd1 load 10 W=2u L=40u layer=M1
*END",
    );
    deck.write(
        "limits.toml",
        "[M1]\navg=\"1 mA/um\"\nrms=\"2 mA/um\"\npeak=\"5 mA/um\"\n",
    );
    for (pad, ground) in [("VDD.1", "vs.1"), ("vdd%2e1", "vs%2e1")] {
        let report = json::parse(&output(deck.run(
            "emir",
            &[
                "--spef",
                "wire.spef",
                "--limits",
                "limits.toml",
                "--pad",
                pad,
                "--ground",
                ground,
                "--json",
            ],
        )));
        close(report["summary"]["ground_bounce_v"].number(), 0.002, 1e-12);
        close(
            report["summary"]["segments"].array()[0]["v_drop_v"].number(),
            0.011,
            1e-12,
        );
    }
    // A validated but unbound filter would silently skip this violation.
    deck.write(
        "test.sp",
        "weak node\nV1 dd 0 1\nRweak dd vs.1 2g\nC1 vs.1 0 1p\n.tran 100p 3n\n.end",
    );
    for name in ["VS.1", "vs%2e1"] {
        let result = deck.run("check", &["--erc", "--rules", "dyn_highz", "--node", name]);
        assert_eq!(result.status.code(), Some(1), "{result:?}");
        assert!(String::from_utf8_lossy(&result.stdout).contains("FAIL dyn_highz"));
    }
}

#[test]
fn mx_exact_caps_keeps_eligible_couplings_only_when_requested() {
    let deck = Deck::new(
        "MX coupling between two unprobed drain nodes
.model n nmos level=1 vto=0.3 kp=100u
Vbias g 0 1
Vin in 0 PWL(0 0 100p 0.2)
Vsense ref 0 0
Ma a g in 0 n l=150n w=10u
Mb b g ref 0 n l=150n w=10u
Ca a 0 98f
Cb b 0 98f
Cdust a b 2f
.tran 10p 100p
.end",
    );
    let run = |setting: Option<&str>| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        let key = "ZAMS_MX_CCC_EXACT_CAPS";
        cmd.env_remove(key);
        if let Some(value) = setting {
            cmd.env(key, value);
        }
        cmd.current_dir(&deck.0)
            .args(["sim", "--netlist", "test.sp", "--preset", "mx"])
            .args(["--probe", "i(vsense)"]);
        cmd.output().unwrap()
    };
    // Probing either drain would itself protect Cdust from replacement.
    // Only a two-terminal Cdust can pass the ramp to the sense branch.
    let final_current = |csv: &str| {
        let (_, current) = csv.lines().last().unwrap().split_once(',').unwrap();
        current.parse::<f64>().unwrap()
    };
    assert_eq!(final_current(&output(run(None))), 0.);
    for setting in ["0", "1"] {
        let rejected = run(Some(setting));
        assert!(!rejected.status.success());
        assert!(String::from_utf8_lossy(&rejected.stderr).contains("ZAMS_MX_CCC_EXACT_CAPS"));
    }
}

fn check_depth_error(src: &str, expected: &str) {
    let deck = Deck::new(src);
    let run = |threads| {
        let result = deck.run("dc", &["--probe", "v(out)", "--threads", threads]);
        let err = String::from_utf8_lossy(&result.stderr);
        assert_eq!(result.status.code(), Some(3), "{threads} threads: {err}");
        assert!(result.stdout.is_empty(), "{threads} threads: {result:?}");
        assert!(err.contains(expected), "{threads} threads: {err}");
        result.stderr
    };
    assert_eq!(run("1"), run("20"));
}

#[test]
fn recursion_depth_bounds_parentheses_and_left_associative_trees() {
    let groups = format!("{}1{}", "(".repeat(20_000), ")".repeat(20_000));
    for value in [
        format!("{{{groups}}}"),
        format!("'{groups}'"),
        format!("{{{}1}}", "1+".repeat(20_000)),
    ] {
        check_depth_error(
            &format!("deep expression\nV1 out 0 {value}"),
            "test.sp:2: expression depth exceeds",
        );
    }
    check_depth_error(
        &format!("deep parameter\n.param gain={{{groups}}}\nV1 out 0 {{gain}}"),
        "test.sp:2: expression depth exceeds",
    );
}

#[test]
fn recursion_depth_bounds_nested_subcircuit_definitions() {
    let src = format!(
        "deep definitions\nV1 out 0 1\n{}{}",
        ".subckt cell p\n".repeat(4096),
        ".ends\n".repeat(4096),
    );
    check_depth_error(&src, "test.sp:131: subcircuit definition depth exceeds");
}

fn instance_chain() -> String {
    let mut chain = String::new();
    for i in 0..128 {
        chain.push_str(&format!(".subckt c{i} p\nXnext p c{}\n.ends\n", i + 1));
    }
    chain.push_str(".subckt c128 p");
    chain
}

#[test]
fn recursion_depth_counts_shared_subcircuits_on_each_path() {
    // The first call fits. Reusing its entire chain under another call doesn't.
    check_depth_error(
        &format!(
            "shared\nV1 out 0 1\nX1 out c0\nX2 out wrapper\n.subckt wrapper p\nXagain p c0\n.ends\n{}\nR1 p 0 1\n.ends",
            instance_chain(),
        ),
        "test.sp:6: xagain: subcircuit instance depth exceeds",
    );
}

#[test]
fn recursion_depth_on_step_workers() {
    // Only point one, assigned to a scoped worker in parallel, selects the
    // deep expression or the otherwise unreachable chain of X calls.
    let sweep = "worker\n.step param k list 0 1\nV1 out 0 1\n.if k";
    let expr = format!("{}1{}", "(".repeat(4096), ")".repeat(4096));
    check_depth_error(
        &format!("{sweep}\nR1 out 0 {{{expr}}}\n.endif"),
        "test.sp:5: expression depth exceeds",
    );

    let src = format!("{sweep}\nXtop out c0\n.endif\n{}", instance_chain());
    check_depth_error(
        &format!("{src}\nXnext p leaf\n.ends\n.subckt leaf p\nR1 p 0 1\n.ends"),
        "test.sp:392: xnext: subcircuit instance depth exceeds",
    );
    check_depth_error(
        &format!("{src}\nXback p c127\n.ends"),
        "test.sp:392: xback: recursive subcircuit cycle: c127 -> c128 -> c127",
    );
}

#[test]
fn resistor_multiplier_scales_resistance_in_both_spice_readers() {
    let d = Deck::new("");
    for (file, header) in [("test.sp", "divider"), ("test.scs", "simulator lang=spice")] {
        d.write(
            file,
            &format!("{header}\nV1 in 0 3\nR1 in out 1k m=2\nR2 out 0 1k"),
        );
        assert_eq!(
            output(d.run_netlist(file, "dc", &["--probe", "v(out)"])),
            "v(out)\n2\n"
        );
    }
    d.write(
        "test.sp",
        "divider\n.param n=2\nV1 in 0 3\nR1 in out 1k m={n} tc1=0\nR2 out 0 1k",
    );
    assert_eq!(output(d.run("dc", &["--probe", "v(out)"])), "v(out)\n2\n");
    d.write("test.sp", "invalid\nV1 in 0 3\nR1 in 0 1k m=0");
    let error = d.run("dc", &["--probe", "v(in)"]);
    assert!(!error.status.success());
    assert!(String::from_utf8_lossy(&error.stderr).contains("positive"));
}

#[test]
fn attached_subcircuit_pins_keep_the_master_name_in_conditional_decks() {
    for load in ["Rload out 0 1k", ".if 1\nRload out 0 1k\n.endif"] {
        let d = Deck::new(&format!(
            "divider\n.subckt Div(a, b) params: r=1k\nR1 a b {{r}}\n.ends DIV\nV1 in 0 2\nX1 in out div\n{load}"
        ));
        assert_eq!(output(d.run("dc", &["--probe", "v(out)"])), "v(out)\n1\n");
    }
}

#[test]
fn param_comments_end_at_the_physical_line() {
    for header in ["divider", "simulator lang=spice"] {
        for marker in ["$ ", "$", "// "] {
            let d = Deck::new(&format!(
                "{header}\n.param bot=1k {marker}alternate bot=3k\n+ top=1k {marker}alternate top=2k\nV1 in 0 2\nR1 in out {{top}}\nR2 out 0 {{bot}}"
            ));
            assert_eq!(
                output(d.run("dc", &["--probe", "v(out)"])),
                "v(out)\n1\n",
                "{header} {marker}"
            );
        }
    }
}

#[test]
fn issue_493_separately_grouped_resistor_pins_bind_to_subcircuit_ports() {
    for (header, card) in [
        ("plain", "R1 (p) (q) 1k"),
        ("plain", "R1 p (q) 1k"),
        ("plain", "R1 ( p ), ( q ) (500 + 500)"),
        ("plain", "R1 (p, q) (500 + 500)"),
        ("specialized\n.if 1\n.endif", "R1 (p) (q) r={max(1k, 500)}"),
        ("simulator lang=spice", "R1 p\n+ (q) 1k"),
    ] {
        let deck = Deck::new(&format!(
            "{header}
.subckt link p q
{card}
.ends
V1 input 0 1
X1 input output link
Rload output 0 1k
.end"
        ));
        let dc = output(deck.run("dc", &["--probe", "v(output)"]));
        let volts: f64 = dc.lines().nth(1).unwrap().parse().unwrap();
        assert!((volts - 0.5).abs() < 1e-12, "{header} {card}: {dc}");
    }
}

#[test]
fn duplicate_formal_pins_are_rejected_before_binding_actuals() {
    for (header, pins) in [
        ("plain", "tap Sense sense"),
        ("specialized\n.if 1\n.endif", "tap(Sense, sense)"),
        ("simulator lang=spice", "tap (Sense, sense)"),
    ] {
        let d = Deck::new(&format!(
            "{header}\n.subckt {pins}\nR1 sense 0 1k\n.ends tap\nV1 a 0 1\nX1 a 0 tap"
        ));
        let run = d.run("dc", &["--probe", "i(v1)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success()
                && err.contains("test.sp:")
                && err.contains("duplicate")
                && err.contains("sense")
                && err.contains("tap"),
            "{header}: {err}"
        );
    }
}

#[test]
fn spectre_source_step_does_not_rebind_parameters_in_max() {
    let d = Deck::new("");
    let probe = |node| output(d.run_netlist("test.scs", "dc", &["--probe", node]));
    for source in [
        "Vdd (rail 0) vsource dc=5\nsimulator lang=spice",
        "simulator lang=spice\nVdd rail 0 5",
    ] {
        let deck = format!(
            "simulator lang=spectre\nparameters vdd=3\ncopy (out 0) vsource dc=max(vdd,0)\ndirect (ref 0) vsource dc=vdd\n{source}\n.step Vdd list 0.8 1"
        );
        d.write("test.scs", &deck);
        assert_eq!(probe("v(out)"), "vdd,v(out)\n0.8,3\n1,3\n", "{source}");
        assert_eq!(probe("v(ref)"), "vdd,v(ref)\n0.8,3\n1,3\n", "{source}");
        assert_eq!(probe("v(rail)"), "vdd,v(rail)\n0.8,0.8\n1,1\n", "{source}");
        d.write("test.scs", &deck.replace(".step Vdd", ".step param Vdd"));
        assert_eq!(probe("v(out)"), "vdd,v(out)\n0.8,0.8\n1,1\n", "{source}");
        assert_eq!(probe("v(rail)"), "vdd,v(rail)\n0.8,5\n1,5\n", "{source}");
    }
}

#[test]
fn large_literal_table_resolves_dc_resistor_bounds_and_increment() {
    use std::fmt::Write;

    let mut deck = String::from("resistor sweep\n.param");
    for n in 0..256 {
        write!(deck, " coefficient_{n}={n}.125").unwrap();
    }
    deck.push_str(
        " rr=2000 rs=500\nV1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.dc R1 1k {rr} {rs}\n.end\n",
    );
    let csv = output(Deck::new(&deck).run("dc", &["--probe", "v(out)"]));
    let rows = csv.lines().skip(1).collect::<Vec<_>>();
    assert_eq!(rows.len(), 3, "{csv}");
    for (row, resistance) in rows.iter().zip([1000., 1500., 2000.]) {
        let (r, v) = row.split_once(',').unwrap();
        assert_eq!(r.parse::<f64>().unwrap(), resistance);
        close(v.parse().unwrap(), 1000. / (resistance + 1000.), 1e-12);
    }
}

#[test]
fn dc_list_runs_all_points_in_deck_order() {
    let deck = Deck::new(
        "divider
V1 in 0 3
R1 in out 1k
R2 out 0 1k
.dc v1 list 0 1 0.5",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "source_value,v(out)\n0,0\n1,0.5\n0.5,0.25\n"
    );
    assert_eq!(
        output(deck.run(
            "dc",
            &[
                "--probe", "v(out)", "--source", "v1", "--start", "2", "--stop", "0", "--step",
                "-2",
            ],
        )),
        "source_value,v(out)\n2,1\n0,0\n"
    );
}

#[test]
fn spectre_spice_dc_list_keeps_all_biases_in_order() {
    let deck = Deck::new(
        "simulator lang=spice
V1 in 0 3
R1 in out 1k
R2 out 0 1k
.dc v1 list 0 1 0.5
.meas dc peak max v(out)",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "source_value,v(out)\n0,0\n1,0.5\n0.5,0.25\n"
    );
    let mc = output(deck.run(
        "mc",
        &["--analysis", "dc", "--runs", "1", "--probe", "v(out)"],
    ));
    assert_eq!(mc.lines().nth(1), Some("0,ok,0.25,0.5"));
}

#[test]
fn issue_947_passive_models_use_their_declaring_scope() {
    for model in [
        "model rm resistor r=rr",
        "simulator lang=spice\n.model rm r r={rr}\nsimulator lang=spectre",
    ] {
        let deck = Deck::new(&format!(
            "simulator lang=spectre
parameters rr=1k
{model}
subckt s (a) rr=2k
load (a 0) rm
ends
v1 (a 0) vsource dc=1
x1 (a) s
op1 dc"
        ));
        assert_eq!(
            output(deck.run("dc", &["--probe", "i(v1)"])),
            "i(v1)\n-0.001\n"
        );
    }
}

#[test]
fn issue_949_embedded_spice_matches_standalone_device_stamps() {
    let deck = Deck::new("");
    for (device, probe) in [
        (
            "L1 b c 1u\nR3 c 0 1k\nL2 d 0 1u\nR4 d 0 1k\nK1 L1 L2 0.5",
            "v(d)",
        ),
        ("C1 b 0 Q={1p*x}", "v(b)"),
        ("C1 b 0 {1p*(1+v(b))}", "v(b)"),
        ("L1 b 0 flux={1u*x}", "v(b)"),
        ("F1 b 0 POLY(1) V2 0 1", "v(b)"),
        ("H1 z 0 POLY(1) V2 0 1k", "v(z)"),
        ("C1 b 0 1p Rser=1 Rpar=1k Cpar=1p", "v(b)"),
        ("C1 (b,0) 1p,Rser=1,Rpar=1k,Cpar=1p", "v(b)"),
        ("V3 y 0 1 AC 1 Rser=1k\nR3 y 0 1k", "v(y)"),
        (
            ".param sel=1\n.if (sel==1)\nR3 b 0 1k\n.else\n.include missing.sp\n.endif",
            "v(b)",
        ),
    ] {
        // AC exposes the coupling and differential capacitance even when
        // the DC result would also match an omitted device.
        let body = format!(
            "V1 a 0 DC 1 AC 1\nR1 a b 1k\nR2 b 0 1k\nV2 n 0 1 AC 1\nR5 n 0 1k\n{device}\n.ac lin 2 1meg 100meg"
        );
        deck.write("test.sp", &format!("reference\n{body}"));
        let args = ["--probe", probe];
        let reference = output(deck.run("ac", &args));
        for prefix in ["", "simulator lang=spectre\no1 options temp=27\n"] {
            deck.write("test.scs", &format!("{prefix}simulator lang=spice\n{body}"));
            assert_eq!(
                output(deck.run_netlist("test.scs", "ac", &args)),
                reference,
                "{device}"
            );
        }
    }
}

#[test]
fn issue_976_controlled_sources_read_hierarchical_branches() {
    let deck = Deck::new("");
    for control in ["v.x1.vs", "X1.Vs"] {
        for (card, expected) in [
            (format!("F1 0 q {control} 1"), 6.),
            (format!("H1 q 0 {control} 1k"), 6.),
            (
                format!("W1 g q {control} wm\n.model wm csw(ron=1 roff=1e12 it=1m ih=0)"),
                6000. / 1001.,
            ),
        ] {
            deck.write("test.sp", &format!(
                "hierarchy\nV1 g 0 6\nR9 q 0 1k\n{card}\nX1 g s\n.subckt s p\nVs p m 0\nR1 m 0 1k\n.ends\n.op"
            ));
            let csv = output(deck.run("dc", &["--probe", "v(q)"]));
            close(
                csv.lines().nth(1).unwrap().parse().unwrap(),
                expected,
                1e-10,
            );
        }
    }
}

#[test]
fn issue_1483_pat_centres_asymmetric_edges_on_bit_boundaries() {
    let deck = Deck::new(
        "HSPICE pattern
V1 a 0 PAT (2 0 40p 20p 80p 400p b1010110)
R1 a 0 1k
.tran 1p 1.2n
.meas tran fall50 WHEN v(a)=1 FALL=1
.meas tran rise50 WHEN v(a)=1 RISE=1
.meas tran at440p FIND v(a) AT=440p
.end",
    );
    let report = batch_report(&deck, &[]);
    let m = &report["runs"].array()[0]["measurements"];
    close(m["fall50"].number(), 440e-12, 1e-22);
    close(m["rise50"].number(), 840e-12, 1e-22);
    close(m["at440p"].number(), 1., 1e-12);
}

#[test]
fn issue_978_pat_binds_each_numeric_field_in_the_instance() {
    let deck = Deck::new(
        "pattern source
.param vdd=1.2 tb=2n edge=0.1n
.subckt bits p hi=0
V1 p 0 PAT({hi} 'hi / 4' 0 edge {edge} {tb} b10)
.ends
X1 a bits hi={vdd}
X2 b bits hi=2
R1 a 0 1k
R2 b 0 1k
.tran 1n 4n",
    );
    let csv = output(deck.run("sim", &["--probe", "v(a),v(b)"]));
    let samples = |i| {
        csv.lines()
            .nth(i)
            .unwrap()
            .split(',')
            .skip(1)
            .map(|s| s.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    assert_eq!(samples(1), [1.2, 2.]);
    assert_eq!(samples(3), [0.3, 0.5]);

    deck.write(
        "test.sp",
        "timing\n.param tb=0\nVbad a 0 PAT(1 0 0 0 0 tb b10)\n.tran 1n 2n",
    );
    let run = deck.run("sim", &["--probe", "v(a)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert_eq!(run.status.code(), Some(3));
    assert!(
        err.contains("test.sp:3:") && err.contains("invalid binary pattern or timing"),
        "{err}"
    );
}

#[test]
fn issue_982_passive_comma_pins_keep_instance_assignments() {
    let deck = Deck::new("");
    for (card, expected) in [
        ("Rz b,0 1k m=2", 0.25),
        ("Rz b , 0 1k m=2", 0.25),
        ("Rz b,0 1k tc1=1m", 1. / 3.),
        ("Rz b,0 r=1k", 1. / 3.),
        ("Cz b,0 1p ic=0.1", 0.5),
        ("Lz b,0 1u ic=0", 0.),
    ] {
        deck.write(
            "test.sp",
            &format!("comma pins\nV1 a 0 1\nR1 a b 1k\nR2 b 0 1k\n{card}\n.op"),
        );
        let csv = output(deck.run("dc", &["--probe", "v(b)"]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            expected,
            1e-12,
        );
    }
}

#[test]
fn issue_996_pi_is_a_shadowable_constant_in_both_spice_readers() {
    let deck = Deck::new("");
    for extra in ["", "R9 x 0 1k tc1=0.01"] {
        for (defs, pi) in [("", std::f64::consts::PI), (".param pi=2", 2.)] {
            for load in ["{rr}\n.param rr={1k*pi}", "{1k*PI}"] {
                deck.write(
                    "test.sp",
                    &format!("constant\nV1 a 0 1\nR1 a b 1k\nR2 b 0 {load}\n{defs}\n{extra}\n.op"),
                );
                let csv = output(deck.run("dc", &["--probe", "v(b)"]));
                close(
                    csv.lines().nth(1).unwrap().parse().unwrap(),
                    pi / (1. + pi),
                    1e-14,
                );
            }
        }
    }
}

#[test]
fn issue_1013_file_pwl_keeps_vertical_steps_in_both_dialects() {
    let deck = Deck::new("inline\nV1 a 0 PWL(0 0 10n 0 10n 1 30n 1)\nR1 a 0 1k\n.tran 1n 30n");
    let args = ["--probe", "v(a)"];
    let reference = output(deck.run("sim", &args));
    deck.write(
        "step.txt",
        include_str!("../../../../tests/fixtures/issues/1013/step.txt"),
    );
    deck.write(
        "file.sp",
        "file\nV1 a 0 PWL FILE=step.txt\nR1 a 0 1k\n.tran 1n 30n",
    );
    deck.write("file.scs", "simulator lang=spectre\nV1 (a 0) vsource type=pwl file=\"step.txt\"\nR1 (a 0) resistor r=1k\nt1 tran step=1n stop=30n");
    for name in ["file.sp", "file.scs"] {
        assert_eq!(output(deck.run_netlist(name, "sim", &args)), reference);
    }
    deck.write("step.txt", "0 0\n10n 1\n9n 0\n");
    for name in ["file.sp", "file.scs"] {
        let run = deck.run_netlist(name, "sim", &args);
        assert_eq!(run.status.code(), Some(3));
        assert!(String::from_utf8_lossy(&run.stderr).contains("step.txt:3:"));
    }
}

#[test]
fn issue_1490_folded_resistance_keeps_noise_temperature() {
    let noise = |card| {
        let deck = Deck::new(&format!(
            "resistor noise
I1 0 a DC 0 AC 1
R1 a 0 {card}
.noise V(a) I1 lin 3 1k 3k
.end"
        ));
        output(deck.run("noise", &[]))
    };
    let heated = noise("R=1024 dtemp=50");
    assert_ne!(heated, noise("R=1024"));
    assert_eq!(noise("R={1024 + 0*abs(v(a))} dtemp=50"), heated);
}

#[test]
fn issue_1490_folded_behavioral_resistance_has_no_scalar_sensitivity() {
    let deck = Deck::new(
        "folded resistance
V1 in 0 1
R1 in out R={1024 + 0*abs(v(in))}
R2 out 0 1k
R3 out 0 R={1024 + 0*abs(v(out))} dtemp=50
.sens v(out)
.end",
    );
    let csv = output(deck.run("sens", &[]));
    let names: Vec<_> = csv
        .lines()
        .skip(1)
        .map(|row| row.split(',').next().unwrap())
        .collect();
    assert_eq!(names, [r#""v1.dc""#, r#""r2""#]);
}

#[test]
fn issue_1490_mixed_scaled_resistor_matches_physical_dimensions() {
    let deck = Deck::new("");
    let scaled = "simulator lang=spectre
V1 (in 0) vsource dc=1 mag=1
R2 (out 0) resistor r=1k
simulator lang=spice
.options scale=1u
.model film R(rsh=100 kf=1e-25 af=1 noise=-1)
R1 in out film l=4 w=2 m=2
R3 in out R=2k noisy=0
C1 out 0 1n m=2
.sens v(out) ac lin 1 1k 1k
.noise v(out) V1 lin 1 1k 1k";
    let physical = scaled
        .replace(".options scale=1u", "")
        .replace("l=4 w=2", "l=4u w=2u");
    deck.write("scaled.scs", scaled);
    deck.write("physical.scs", &physical);
    for cmd in ["noise", "sens"] {
        let csv = output(deck.run_netlist("scaled.scs", cmd, &[]));
        assert_eq!(csv, output(deck.run_netlist("physical.scs", cmd, &[])));
        if cmd == "sens" {
            assert!(
                csv.contains(r#""r1",200,"#) && csv.contains(r#""c1",0.000000001,"#),
                "{csv}"
            );
        }
    }
}

#[test]
fn issue_1490_mixed_spice_resistors_keep_noise_and_sensitivity() {
    let deck = Deck::new("");
    let args = ["--probe", "v(out)"];
    let mixed = "simulator lang=spectre
V1 (in 0) vsource dc=1 mag=1
R2 (out 0) resistor r=1k
simulator lang=spice";
    for card in [
        "R=1k noisy=0",
        "R=1k dtemp=300",
        "R='1k*(1+0.1*v(out))' noisy=0",
    ] {
        let body = format!("R1 in out {card}\n.noise v(out) V1 dec 1 1k 1k");
        deck.write(
            "test.sp",
            &format!("reference\nV1 in 0 dc 1 ac 1\nR2 out 0 1k\n{body}"),
        );
        deck.write("test.scs", &format!("{mixed}\n{body}"));
        assert_eq!(
            output(deck.run_netlist("test.scs", "noise", &args)),
            output(deck.run("noise", &args)),
            "{card}"
        );
    }
    for (card, slope) in [("R=2k", -1. / 9000.), ("R=2k noisy=0 m=2", -1. / 8000.)] {
        deck.write("test.scs", &format!("{mixed}\nR1 in out {card}"));
        let sens = output(deck.run_netlist("test.scs", "sens", &args));
        let row = sensitivity_row(&sens, "r1");
        assert_eq!(row[0], 2000.);
        close(row[1], slope, 1e-18);
    }
    let driven = mixed.replace("vsource", "vsource type=sine ampl=1 freq=1M");
    deck.write("test.scs", &format!("{driven}\nR1 in out R=1k noisy=0"));
    let hb = output(deck.run_netlist(
        "test.scs",
        "hb",
        &[
            "--probe",
            "v(out)",
            "--fund",
            "1meg",
            "--harmonics",
            "3",
            "--pnoise",
            "1k",
        ],
    ));
    let psd = hb.lines().nth(1).unwrap().split(',').nth(1).unwrap();
    close(psd.parse().unwrap(), 4.1440179735e-18, 1e-30);
}

#[test]
fn scs_spice_sources_resistances_and_measurements_match_spice() {
    let deck = Deck::new("");
    let args = ["--probe", "v(out)"];
    for law in [
        "E1 out 0 in 0 {gain}",
        "G1 0 out in 0 2m",
        "B1 out 0 V={gain * V(in)}",
        "E1 out 0 POLY(1) in 0 0 {gain}",
        "E1 out 0 TABLE {V(in)} (0,0) (1,2)",
        "G1 0 out VALUE={V(in)*2m}",
        "R1 in out R={1k * gain}",
        "R1 in out R={1k * pow(gain,2)}",
        "R1 in out R={1k * (1 + V(in))}",
    ] {
        let body = format!("{law}\nRload out 0 1k\n.dc V1 0 1 0.5\n.meas dc peak max v(out)");
        let spice = format!(".param gain=2\nV1 in 0 1\n{body}");
        deck.write("test.sp", &format!("reference\n{spice}"));
        let reference = deck.run("dc", &args);
        let log = reference.stderr.clone();
        let csv = output(reference);
        assert!(log.starts_with(b"peak = "));
        for src in [
            format!("simulator lang=spice\n{spice}"),
            format!("parameters gain=2\nV1 (in 0) vsource dc=1\nsimulator lang=spice\n{body}"),
        ] {
            deck.write("test.scs", &src);
            let run = deck.run_netlist("test.scs", "dc", &args);
            let measurements = run.stderr.clone();
            assert_eq!(output(run), csv, "{src}");
            assert_eq!(measurements, log, "{src}");
        }
    }
}

#[test]
fn scs_spice_devices_bind_subcircuit_ports_and_local_measurements() {
    let deck = Deck::new(
        "simulator lang=spectre
subckt stage (a b) gain=1
simulator lang=spice
B1 b 0 V={gain * V(a)}
.meas dc high max v(b)
simulator lang=spectre
ends stage
first (in mid) stage gain=2
second (mid out) stage gain=3
drive (in 0) vsource dc=0
scan dc dev=drive start=0 stop=1 lin=1",
    );
    let run = deck.run("dc", &["--probe", "v(out)"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    assert_eq!(output(run), "source_value,v(out)\n0,0\n1,6\n");
    assert!(
        log.contains("first.high = 2.") && log.contains("second.high = 6."),
        "{log}"
    );
}

#[test]
fn scs_dc_list_binds_spectre_parameters_and_source_aliases() {
    let deck = Deck::new("");
    deck.write(
        "test.scs",
        "parameters high=1
drive (in 0) vsource dc=3
load (in 0) resistor r=1k
.DC Drive LIST 0 {high} {high / 2}",
    );
    let run = deck.run_netlist("test.scs", "dc", &["--probe", "v(in)"]);
    assert_eq!(output(run), "source_value,v(in)\n0,0\n1,1\n0.5,0.5\n");
}

#[test]
fn dc_list_measurements_weight_both_legs_of_a_reversal() {
    let deck = Deck::new(
        "reversing sweep
V1 in 0 0
B1 out 0 V={abs(2*v(in)-1)}
.dc v1 list 0 1 0.5
.meas dc peak max v(out)
.meas dc mean avg v(out)
.meas dc effective rms v(out)
.meas dc area integ v(out)
.meas dc clipped avg v(out) from=0.5 to=1",
    );
    let run = deck.run("dc", &["--probe", "v(out)"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    assert_eq!(output(run), "source_value,v(out)\n0,1\n1,1\n0.5,0\n");
    // The constant leg has width 1 and the linear return leg has width 1/2.
    for (name, expected) in [
        ("peak", 1.),
        ("mean", 5. / 6.),
        ("effective", (7_f64 / 9.).sqrt()),
        ("area", 1.25),
        ("clipped", 0.75),
    ] {
        let value = log
            .lines()
            .find_map(|line| line.strip_prefix(&format!("{name} = ")))
            .unwrap_or_else(|| panic!("missing {name} in {log}"));
        close(value.parse().unwrap(), expected, 1e-12);
    }
}

#[test]
fn dc_list_keeps_repeated_parameter_values_and_rejects_empty_lists() {
    let deck = Deck::new(
        "current sweep
.param peak=2m
I1 0 out 0
R1 out 0 1k
.DC I1 LIST {peak} {peak / 2} 1m",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "source_value,v(out)\n0.002,2\n0.001,1\n0.001,1\n"
    );
    deck.write("test.sp", "empty\nV1 in 0 1\n.dc v1 list");
    let run = deck.run("dc", &["--probe", "v(in)"]);
    assert!(!run.status.success() && run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("at least one .dc list value"));
}

#[test]
fn issue_1996_dc_crosses_a_comparator_threshold_with_feedback() {
    let circuit = "comparator
Vin in 0 0.8
R1 in p 1k
R2 p out 50k";
    for law in [
        "B1 out 0 V=v(p)>0.4 ? 2 : 0",
        "E1 out 0 VALUE={if(v(p)>0.4,2,0)}",
        "B1 out 0 V=2*u(v(p)-0.4)",
    ] {
        let deck = Deck::new(&format!("{circuit}\n{law}\n.tran 1n 10n"));
        for analysis in ["dc", "sim"] {
            let rows = deterministic_rows(&deck, analysis, "v(p),v(out)");
            assert!(!rows.is_empty());
            for row in rows {
                close(row[row.len() - 2], 42. / 51., 1e-12);
                close(row[row.len() - 1], 2., 1e-12);
            }
        }
    }
    // At 0.39 V the inverted law contradicts both possible output levels.
    let inverted = format!("{circuit}\nB1 out 0 V=v(p)>0.4 ? 0 : 2").replace("0.8", "0.39");
    let bad = Deck::new(&inverted).run("dc", &["--probe", "v(out)"]);
    assert_eq!(bad.status.code(), Some(4), "{bad:?}");
}

#[test]
fn issue_1997_cross_coupled_switches_settle_at_startup() {
    let circuit = "cross-coupled latch
Vdd vdd 0 5
R1 vdd q 11k
R2 vdd qb 10k
S1 q 0 qb 0 sw
S2 qb 0 q 0 sw
.model sw sw(vt=2.5 vh=0.2 ron=100 roff=1g)
.tran 1n 10n";
    for (hint, high) in [
        ("", false),
        (".nodeset v(q)=5 v(qb)=0", true),
        (".nodeset v(q)=0 v(qb)=5", false),
    ] {
        let deck = Deck::new(&format!("{circuit}\n{hint}"));
        for analysis in ["dc", "sim"] {
            let rows = deterministic_rows(&deck, analysis, "v(q),v(qb)");
            assert!(!rows.is_empty());
            for row in rows {
                let [r1, r2] = if high { [1e9, 100.] } else { [100., 1e9] };
                close(row[row.len() - 2], 5. * r1 / (11e3 + r1), 1e-12);
                close(row[row.len() - 1], 5. * r2 / (10e3 + r2), 1e-12);
            }
        }
    }
}

#[test]
fn dc_list_preserves_switch_hysteresis_on_reversal() {
    let deck = Deck::new(
        "switch
V1 gate 0 0
Vrail rail 0 1
Sload rail out gate 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.2)
Rload out 0 1k
.dc v1 list 0 1 0.5",
    );
    let csv = output(deck.run("dc", &["--probe", "v(out)", "--threads", "3"]));
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("source_value,v(out)"));
    let on = 1000. / 1001.;
    for (gate, expected) in [(0., 1. / 1001.), (1., on), (0.5, on)] {
        let (x, y) = lines.next().unwrap().split_once(',').unwrap();
        assert_eq!(x.parse::<f64>().unwrap(), gate);
        close(y.parse().unwrap(), expected, 1e-12);
    }
    assert_eq!(lines.next(), None);

    let mc = output(deck.run(
        "mc",
        &["--analysis", "dc", "--runs", "1", "--probe", "v(out)"],
    ));
    let last = mc.lines().nth(1).unwrap().strip_prefix("0,ok,").unwrap();
    close(last.parse().unwrap(), on, 1e-12);
}

#[test]
fn dc_list_live_diagnostics_check_late_points() {
    for header in ["late invalid R", "simulator lang=spice"] {
        let deck = Deck::new(&format!(
            "{header}
Vctrl ctrl 0 1
Vother out 0 1
Rbad out out r='1k*v(ctrl)'
.dc Vctrl list 1 2 -1",
        ));
        let run = deck.run("why", &["--live", "--analysis", "dc"]);
        assert!(!run.status.success());
        assert!(String::from_utf8_lossy(&run.stderr).contains("rbad: behavioral resistance"));
    }
}

#[test]
fn nested_dc_runs_each_source_grid_and_measurement_at_each_temperature() {
    let deck = Deck::new(
        "grid
Vdrive in 0 5
Iload 0 out 3
Rpath in out {8+temp}
.temp 0 8
.dc Vdrive 1 2 1 Iload 2 0 -2
.meas dc first find v(out) at=1",
    );
    let run = deck.run("dc", &["--probe", "v(out)"]);
    let stderr = String::from_utf8_lossy(&run.stderr);
    let measured: Vec<f64> = stderr
        .lines()
        .filter_map(|s| s.strip_prefix("first = "))
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(
        output(run),
        "temp,outer_value,inner_value,v(out)\n\
        0,2,1,17\n0,2,2,18\n0,0,1,1\n0,0,2,2\n\
        8,2,1,33\n8,2,2,34\n8,0,1,1\n8,0,2,2\n"
    );
    assert_eq!(measured, [17., 1., 33., 1.]);

    let single = output(deck.run(
        "dc",
        &[
            "--source", "Vdrive", "--start", "1", "--stop", "1", "--step", "1", "--probe",
            "v(out)", "--json",
        ],
    ));
    let doc = json::parse(&single);
    let run = &doc["runs"].array()[0];
    let table = &run["table"];
    let names = table["columns"]
        .array()
        .iter()
        .map(|c| c["name"].string())
        .collect::<Vec<_>>();
    assert_eq!(names, ["temp", "source_value", "v(out)"]);
    let rows = table["rows"].array();
    let measured = run["measurement_runs"].array();
    assert_eq!((rows.len(), measured.len()), (2, 2));
    for (i, temp, value) in [(0, 0., 25.), (1, 8., 49.)] {
        assert_eq!([0, 1, 2].map(|j| rows[i].at(j)), [temp, 1., value]);
        assert_eq!(measured[i]["index"].number(), i as f64);
        assert_eq!(measured[i]["measurements"]["first"].number(), value);
    }
}

#[test]
fn transfer_reports_signed_gain_and_both_resistances_for_each_card() {
    let deck = Deck::new(
        "divider
Vdrive in 0 3
R1 in out 8
R2 out 0 8
.control
tf V(0,out) Vdrive
.endc
.alter measure source current
.tf I(Vdrive) Vdrive",
    );
    let csv = output(deck.run("tf", &[]));
    assert_eq!(csv, "alter,gain,rin,rout\n0,-0.5,16,4\n1,-0.0625,16,16\n");
}

#[test]
fn transfer_includes_rshunt_in_current_gain_and_port_resistances() {
    for (circuit, shunt, explicit, expected) in [
        (
            "C1 in 0 1p\n.tf i(Vin) Vin",
            "1k",
            "Rs in 0 1k",
            [-0.001, 1000., 1000.],
        ),
        (
            "R1 in x 1k\nC1 x 0 1p\n.tf v(x) Vin",
            "1meg",
            "Rs1 in 0 1meg\nRs2 x 0 1meg",
            [1000. / 1001., 1e6 * 1001. / 2001., 1e6 / 1001.],
        ),
    ] {
        let run = |cards: &str| {
            let deck = Deck::new(&format!("shunts\nVin in 0 1\n{cards}\n{circuit}\n.end"));
            let csv = output(deck.run("tf", &[]));
            csv.lines()
                .nth(1)
                .unwrap()
                .split(',')
                .map(|x| x.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        for values in [run(&format!(".options rshunt={shunt}")), run(explicit)] {
            assert_eq!(values.len(), 3);
            for (value, reference) in values.into_iter().zip(expected) {
                close(value, reference, 1e-10 * reference.abs());
            }
        }
    }
}

#[test]
fn transfer_rejects_zero_rshunt_before_classifying_open_ports() {
    let deck = Deck::new("open\nVin in 0 1\n.options rshunt=0\nC1 in 0 1p\n.tf i(Vin) Vin\n.end");
    let run = deck.run("tf", &[]);
    assert_eq!(run.status.code(), Some(3), "{run:?}");
    assert!(run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("rshunt must be finite and positive"));
}

#[test]
fn open_transfer_ports_have_valid_csv_and_json_outputs() {
    let deck = Deck::new("open\nV1 in 0 1\n.tf I(V1) V1");
    assert_eq!(output(deck.run("tf", &[])), "gain,rin,rout\n0,inf,inf\n");
    let doc = json::parse(&output(deck.run("tf", &["--json"])));
    let table = &doc["runs"].array()[0]["table"];
    let names = table["columns"]
        .array()
        .iter()
        .map(|c| c["name"].string())
        .collect::<Vec<_>>();
    assert_eq!(names, ["gain", "rin", "rout"]);
    assert_eq!(table["rows"].array().len(), 1);
    let row = &table["rows"].array()[0];
    assert_eq!(row.at(0), 0.);
    assert!(matches!(
        row.array()[1..],
        [json::Json::Null, json::Json::Null]
    ));
}

#[test]
fn transfer_distinguishes_an_open_rc_ladder_from_a_large_finite_load() {
    let deck = Deck::new(
        "open ladder
Vin in 0 1
R1 in mid 1k
C1 mid 0 1p
R2 mid out 100
C2 out 0 1p
.tf V(out) Vin",
    );
    let csv = output(deck.run("tf", &[]));
    let values: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    close(values[0].parse().unwrap(), 1., 1e-14);
    assert_eq!(values[1], "inf");
    close(values[2].parse().unwrap(), 1100., 1e-10);
    assert!(output(deck.run("tf", &["--json"])).contains(",null,"));

    deck.write("test.sp", "finite\nVin in 0 1\nR1 in 0 1e18\n.tf V(in) Vin");
    let csv = output(deck.run("tf", &[]));
    let rin = csv.lines().nth(1).unwrap().split(',').nth(1).unwrap();
    close(rin.parse().unwrap(), 1e18, 256.);
}

#[test]
fn zero_delay_time_laws_match_direct_sampling_for_either_grounded_terminal() {
    let deck = Deck::new("");
    let run = |delay: &str, threads: &str| {
        deck.write(
            "test.sp",
            &format!(
                "direct time sampling
E1 pos 0 VALUE={{sin(7e9*time)}}{delay}
E2 0 neg VALUE={{sin(7e9*time)}}{delay}
.tran 100p 2n"
            ),
        );
        output(deck.run("sim", &["--probe", "v(pos),v(neg)", "--threads", threads]))
    };
    let reference = run("", "1");
    for row in reference.lines().skip(1) {
        let mut fields = row.split(',').map(|x| x.parse::<f64>().unwrap());
        let expected = zams_solve::detmath::sin(7e9 * fields.next().unwrap());
        assert_eq!(fields.next(), Some(expected));
        assert_eq!(fields.next(), Some(-expected));
    }
    for threads in ["1", "20"] {
        for delay in ["", " TD=0", " TD=-0.0"] {
            assert_eq!(run(delay, threads), reference);
        }
    }
}

#[test]
fn nonlinear_delay_evaluates_the_law_at_the_interpolated_input() {
    let deck = Deck::new(
        "delayed ramp
Vin in 0 PWL(0 0 1n 0 2n 1)
E1 out 0 VALUE={tanh(100*v(in))} TD=995p
.tran 100p 2n",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out)"]));
    let (_, v) = csv.lines().last().unwrap().split_once(',').unwrap();
    close(v.parse().unwrap(), 0.5_f64.tanh(), 1e-10);

    // Check the accepted circuit state through a load as well as the print
    // grid. A current control and explicit time must use the same launch.
    deck.write(
        "test.sp",
        "loaded ramp
Vin in 0 PWL(0 0 1n 0 2n 1)
Rsense in 0 1
G1 0 out VALUE={tanh(-100*i(Vin)) + time*1e9} TD=995p
Rload out 0 1
.tran 100p 2n",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out)"]));
    let (_, v) = csv.lines().last().unwrap().split_once(',').unwrap();
    close(v.parse().unwrap(), 0.5_f64.tanh() + 1.005, 1e-10);
}

#[test]
fn local_include_parameters_shadow_outer_values_in_forward_guards() {
    let deck = Deck::new("");
    deck.write("local.inc", ".param k=1");
    deck.write("corners.lib", ".lib tt\n.include local.inc\n.endl tt");
    let guard = ".if (pick == 2)\nRload out 0 1k\n.endif";
    for body in [
        format!("{guard}\n.include local.inc"),
        format!("{guard}\n.lib corners.lib tt"),
        format!(".include local.inc\n{guard}"),
    ] {
        deck.write(
            "test.sp",
            &format!(
                "local guards
.param k=2
Vin in 0 1
.subckt cell in out
.param pick={{k+1}}
{body}
Rseries in out {{k*1k}}
.ends
X1 in out cell
X2 in other cell k=3
Router in outer {{k*1k}}
Rref outer 0 2k"
            ),
        );
        for (probe, expected) in [("v(out)", 0.5), ("v(other)", 1.), ("v(outer)", 0.5)] {
            let csv = output(deck.run("dc", &["--probe", probe]));
            close(
                csv.lines().nth(1).unwrap().parse().unwrap(),
                expected,
                1e-14,
            );
        }
    }
}

#[test]
fn ticer_fan_51200_exports_identical_dspf_and_reports() {
    use std::fmt::Write as _;
    let mut input = String::from(".subckt fan\n");
    for row in 0..800 {
        input.push('+');
        for p in row * 16..row * 16 + 16 {
            write!(input, " p{p}").unwrap();
        }
        input.push('\n');
    }
    for p in 0..12_800 {
        writeln!(
            input,
            "Ra{p} p{p} a{p} 1\nRb{p} a{p} b{p} 1\nRc{p} b{p} c{p} 1\nRd{p} c{p} hub 1"
        )
        .unwrap();
        for name in ['p', 'a', 'b', 'c'] {
            writeln!(input, "C{name}{p} {name}{p} 0 1f").unwrap();
        }
    }
    input.push_str(".ends\n");
    let deck = Deck::new(&input);
    let run = |threads| {
        let run = deck.run("rc", &["--reduce", "fan.dspf", "--threads", threads]);
        assert!(
            run.stderr.is_empty(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        let report = output(run);
        assert!(report.contains("eliminated=38400 "), "{report}");
        (report, fs::read(deck.0.join("fan.dspf")).unwrap())
    };
    let serial = run("1");
    for workers in ["4", "8"] {
        assert!(run(workers) == serial, "{workers}T export differs from 1T");
    }
}

#[test]
fn inline_ticer_zero_elimination_notice_is_stderr_only() {
    let deck = Deck::new("fixed ports\nVin in 0 1\nR1 in out 1\nC1 out 0 1p\n.option method=trbdf2\n.tran 1p 5p\n.end");
    let plain = output(deck.run("sim", &["--probe", "v(out)"]));
    let run = deck.run("sim", &["--probe", "v(out)", "--preset", "mx", "--verbose"]);
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert_eq!(stderr.matches("reduction_count=0").count(), 1, "{stderr}");
    assert_eq!(output(run), plain);
}

#[test]
fn exact_reduction_keeps_unchanged_resistance_and_merges_ground_aliases() {
    let deck = Deck::new(
        ".subckt extracted a b
Rwire a b 49
R1 a vss 10
R2 0 a 10
C1 b VSS 1p
C2 gnd b 2p
*|GROUND_NET Vss
.ends",
    );
    let run = deck.run("rc", &["--reduce", "exact.dspf", "--rtol", "0"]);
    assert!(String::from_utf8_lossy(&run.stderr).contains("TICER eliminated 0 nodes"));
    let report = output(run);
    assert!(!report.contains("warning"));
    assert!(report.contains("eliminated=0 resistors=2 capacitors=1"));
    let file = fs::read_to_string(deck.0.join("exact.dspf")).unwrap();
    let mut branches = Vec::new();
    for line in file.lines().filter(|s| s.starts_with(['R', 'C'])) {
        let fields: Vec<_> = line.split_whitespace().collect();
        let mut pair = [fields[1], fields[2]];
        pair.sort();
        branches.push((pair, fields[3].parse::<f64>().unwrap()));
    }
    branches.sort_by_key(|&(pair, _)| pair);
    assert_eq!(
        branches,
        [(["0", "a"], 5.), (["0", "b"], 3e-12), (["a", "b"], 49.)]
    );
}

#[test]
fn zero_tolerance_reduction_canonicalizes_the_fallback_network() {
    let deck = Deck::new("");
    // The series RC approximation misses the zero tolerance on every retry.
    deck.write(
        "original.dspf",
        ".subckt extracted p
R0 0 0 10
R1 x 0 2
R2 0 x 2
C1 p x 4e-14
C2 x p 6e-14
.ends",
    );
    let report = output(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args([
                "pdk",
                "rc",
                "--netlist",
                "original.dspf",
                "--reduce",
                "out.dspf",
                "--rtol",
                "0",
                "--fmax",
                "1e6",
            ])
            .output()
            .unwrap(),
    );
    assert!(
        report.contains("eliminated=0 resistors=1 capacitors=1"),
        "{report}"
    );
    let reduced = fs::read_to_string(deck.0.join("out.dspf")).unwrap();
    for (kind, pins, expected) in [('R', ["0", "x"], 1.), ('C', ["p", "x"], 1e-13)] {
        let line = reduced.lines().find(|s| s.starts_with(kind)).unwrap();
        let fields: Vec<_> = line.split_whitespace().collect();
        let mut actual = [fields[1], fields[2]];
        actual.sort();
        assert_eq!(actual, pins);
        close(fields[3].parse().unwrap(), expected, expected * 1e-14);
    }
}

#[test]
fn mos_and_bjt_off_preserves_model_geometry_area_and_operands() {
    let deck = Deck::new("");
    for (device, model) in [
        ("M1 d g 0 0 x OFF w=2u l=1u", "nmos(level=1 vto=.4 kp=1e-4)"),
        ("M1 d g 0 0 x w=2u l=1u OfF", "nmos(vto=.4 kp=1e-4)"),
        (
            "M1 d g 0 0 x w off l 1u OFF",
            "nmos(level=1 vto=.4 kp=1e-4)",
        ),
        (
            "M1 d g 0 0 x w=2u l=1u OFF",
            "nmos(level=54 vth0=.5 k1=.53 k2=-.0186)",
        ),
        ("Q1 d g 0 x OFF", "npn(is=1e-16 bf=100)"),
        ("Q1 d g 0 0 x OFF", "npn(is=1e-16 bf=100)"),
        ("Q1 d g 0 x 2 OFF", "npn(is=1e-16 bf=100)"),
        ("Q1 d g 0 x area=2 OFF", "npn(is=1e-16 bf=100)"),
        ("Q1 d g 0 x area=1 + off OFF", "npn(is=1e-16 bf=100)"),
    ] {
        let current = |card: &str| {
            deck.write("test.sp", &format!("Start hint\n.param off=1\nVd d 0 1\nVg g 0 .65\n{card}\n.model x {model}\n.op\n.end"));
            output(deck.run("dc", &["--probe", "i(vd)"]))
        };
        assert_eq!(
            current(device),
            current(&device.replace(" OFF", "").replace(" OfF", "")),
            "{device}"
        );
    }
}

#[test]
fn scs_spice_off_keeps_bjt_area_and_mos_geometry() {
    let deck = Deck::new("");
    for (device, model) in [
        ("Q1 a b 0 x OFF", "npn"),
        ("Q1 a b 0 0 x 2 OFF", "npn"),
        ("Q1 a b 0 x area=off OFF", "npn"),
        ("M1 a b 0 0 x w=2u l=1u OFF", "nmos(level=1 vto=.4 kp=100u)"),
        ("M1 a b 0 0 x OFF w=2u l=1u", "nmos(level=1 vto=.4 kp=100u)"),
    ] {
        let body = format!(".param off=2\nV1 a 0 1\nVb b 0 .7\n{device}\n.model x {model}");
        deck.write(
            "test.sp",
            &format!("reference\n{}\n.op\n.end", body.replace(" OFF", "")),
        );
        deck.write(
            "mixed.scs",
            &format!(
                "simulator lang=spice\n{}\nsimulator lang=spectre\nRz (z 0) resistor r=1",
                body.replace(" OFF", " oFf")
            ),
        );
        let reference = output(deck.run("dc", &["--probe", "i(v1)"]));
        assert_eq!(
            deterministic_dc(&deck, "mixed.scs", "i(v1)"),
            reference,
            "{device}"
        );
    }
}

#[test]
fn sim_uses_temperature_adjusted_resistance() {
    let deck = Deck::new(
        "temperature-dependent divider
V1 in 0 3
R1 in out 1k TC1=0.01
R2 out 0 1k
.options tnom=20 temp=120
.tran 1p 10p",
    );
    let args = ["--probe", "v(out)"];
    let csv = output(deck.run("sim", &args));
    let last = csv.lines().last().unwrap().split_once(',').unwrap().1;
    let voltage = last.parse().unwrap();
    close(voltage, 1., 1e-10);
}

#[test]
fn spectre_comma_terminals_work_without_other_card_rewrites() {
    let deck = Deck::new(
        "simulator lang=spectre
drive (in,0) vsource dc=3
top (in, out) resistor r=2k
bottom (out,0) resistor r=1k",
    );
    let csv = output(deck.run("dc", &["--probe", "v(out)"]));
    close(csv.lines().last().unwrap().parse().unwrap(), 1., 1e-10);
}

#[test]
fn plus_suffix_resolves_voltage_and_branch_current_probes() {
    // #434: these signs are part of the names, including on the inductor.
    let deck = Deck::new(
        "split supply
Vrail+ in+ 0 5
Vrail- in- 0 -5
Lfeed+ in+ out+ 1m
Lfeed- in- out- 1m
Rload out+ out- 1k
.op",
    );
    for (probe, expected) in [("v(out+)", 5.), ("i(vrail+)", -0.01), ("i(lfeed+)", 0.01)] {
        let csv = output(deck.run("dc", &["--probe", probe]));
        let (name, value) = csv.trim().split_once('\n').unwrap();
        assert_eq!(name, probe);
        close(value.parse().unwrap(), expected, 1e-12);
    }
}

#[test]
fn spectre_comma_terminals_connect_devices_and_probes() {
    let deck = Deck::new(
        "simulator lang=spectre
drive (in,0) vsource dc=2
top (in, mid) resistor r=pow(10,3)
sense (mid,out) iprobe
bottom (out,0) resistor r=1k
run tran step=1p stop=10p",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out),i(sense)"]));
    let row = csv.lines().last().unwrap().split(',').collect::<Vec<_>>();
    close(row[1].parse().unwrap(), 1., 1e-10);
    close(row[2].parse().unwrap(), 1e-3, 1e-13);
}

#[test]
fn spectre_comma_terminals_preserve_port_and_line_order() {
    let src = "simulator lang=spectre
left (p1,0) port num=1
right (p2, 0) port num=2
wire (p1,0, p2,0) tline z0=50 td=1n
run sp start=1M stop=800M lin=4 donoise=no";
    let run = |src| output(Deck::new(src).run("sp", &[]));
    assert_eq!(run(src), run(&src.replace(',', " ")));
}

#[test]
fn mixed_language_dc_and_tf_resolve_both_source_names() {
    let deck = Deck::new(
        "simulator lang=spectre
drive (a 0) vsource dc=1 mag=2
bias (b 0) vsource dc=3 mag=4
load (a b) resistor r=8
simulator lang=spice
.control
dc drive 0 1 1 bias 2 3 1
tf I(drive) bias
.endc",
    );
    assert_eq!(output(deck.run("tf", &[])), "gain,rin,rout\n0.125,8,8\n");
    assert_eq!(
        output(deck.run("dc", &["--probe", "i(drive)"])),
        "outer_value,inner_value,i(drive)\n2,0,0.25\n2,1,0.125\n3,0,0.375\n3,1,0.25\n"
    );
}

#[test]
fn invalid_transfer_ports_and_outer_sources_fail_without_partial_tables() {
    for (cmd, card, args) in [
        ("tf", "", &[][..]),
        (
            "tf",
            ".tf V(in) V1\n.alter bad port\n.tf I(missing) V1",
            &[],
        ),
        ("dc", ".dc V1 0 1 1 missing 0 1 1", &["--probe", "v(in)"]),
    ] {
        let deck = Deck::new(&format!("bad\nV1 in 0 1\nR1 in 0 8\n{card}"));
        let run = deck.run(cmd, args);
        assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
    }
}

#[test]
fn native_sources_and_nodeset_with_forward_references() {
    let d=Deck::new("sources\nVbias in 0 2\nRbias in 0 1k\nEamp e 0 in 0 3\nGtrans 0 g in 0 1m\nRg g 0 1k\nFmirror f 0 Vbias 2\nRf f 0 1k\nHsense h 0 Vbias 1k\nBvoltage b 0 V=V(in)**2 + I(Vbias)*100\nBcurrent 0 c I=2m*V(in)\nRc c 0 1k\nHforward a 0 Eforward 1k\nEforward z 0 in 0 1\nRz z 0 1k\n.nodeset v(g)=7 v(c)=10\n.tran 1n 1n\n.end\n");
    let csv = output(d.run("sim", &["--probe", "v(e),v(g),v(f),v(h),v(b),v(c),v(a)"]));
    let row = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(row.len(), 8);
    for (v, x) in row[1..].iter().zip([6., 2., 4., -2., 3.8, 4., -2.]) {
        close(*v, x, 1e-10);
    }
}

#[test]
fn coupled_inductors_stamp_the_off_diagonal_flux() {
    // Open secondary. V2/V1 = M/L1, including the polarity of the dotted terminals.
    let d = Deck::new(
        "transformer\nVdrive p 0 AC 1\nR1 p a 1\nK1 Lp Ls -0.5\nLp a 0 1m\nLs b 0 4m\n.end\n",
    );
    let csv = output(d.run(
        "ac",
        &["--source", "Vdrive", "--start", "1000", "--probe", "v(b)"],
    ));
    let row: Vec<f64> = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    let w = std::f64::consts::TAU;
    close(row[1], -w * w / (1. + w * w), 1e-12);
    close(row[2], -w / (1. + w * w), 1e-12);
}

#[test]
fn extracted_poly_pin_uses_the_second_control_pair() {
    let d = Deck::new(
        "POLY pins\nVa a 0 4\nVb b 0 3\nEout out 0 POLY(2) (a,0) (b,0) 0 1 -1\nRload b 0 1k\n",
    );
    d.write("pins.spef", "*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 KOHM\n*C_UNIT 1 FF\n*D_NET b 0\n*CONN\n*P b I\n*I Eout:5 I\n*I Rload:p I\n*RES\n1 b Eout:5 1\n2 Eout:5 Rload:p 1\n*END\n");
    let csv = output(d.run("dc", &["--probe", "v(out)", "--parasitics", "pins.spef"]));
    // 1 mA flows through the extraction ladder, so the second control sees 2 V.
    close(csv.lines().nth(1).unwrap().parse().unwrap(), 2., 1e-12);
}

#[test]
fn three_winding_groups_validate_before_analysis_and_report_singular_rank() {
    let cards = |couplings| {
        format!("three windings\nVdrive in 0 AC 1\nR1 in a 1\n{couplings}\nLa a 0 1m\nLb b 0 4m\nLc c 0 9m\nLd d 0 1p\nLe e 0 1k\nKde Ld Le 1\n.end")
    };
    let d = Deck::new(&cards("Kab La Lb 0.5\nKbc Lb Lc 0.125\nKac La Lc -0.25"));
    let ac = || {
        d.run(
            "ac",
            &["--source", "Vdrive", "--start", "1000", "--probe", "v(c)"],
        )
    };
    let run = ac();
    assert!(String::from_utf8_lossy(&run.stderr)
        .contains("[ld, le]: positive semidefinite inductance matrix (rank 1/2)"));
    let csv = output(run);
    let row = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|v| v.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    let w = std::f64::consts::TAU;
    // Open tertiary: Vc/Va = Kac * sqrt(Lc/La) = -0.75.
    close(row[1], -0.75 * w * w / (1. + w * w), 1e-12);
    close(row[2], -0.75 * w / (1. + w * w), 1e-12);

    d.write(
        "test.sp",
        &cards("Kbc Lb Lc -0.5\nKac La Lc -0.5\nKab La Lb -0.5"),
    );
    let run = ac();
    assert!(String::from_utf8_lossy(&run.stderr)
        .contains("[la, lb, lc]: positive semidefinite inductance matrix (rank 2/3)"));
    output(run);

    for (bad, reason) in [
        (
            "Kbc Lb Lc 0.9\nKab La Lb 0.9", // Missing Kac is zero.
            "indefinite inductance matrix for K group [la, lb, lc]",
        ),
        (
            "Kab La Lb 0.6\nKba Lb La 0.6\nKac La Lc 0.1",
            "test.sp:5: kba: duplicate K pair",
        ),
    ] {
        d.write("test.sp", &cards(bad));
        let run = ac();
        assert!(!run.status.success() && run.stdout.is_empty());
        let stderr = String::from_utf8_lossy(&run.stderr);
        assert!(stderr.contains(reason), "{stderr}");
    }
}

#[test]
fn amsd_fallback_distinguishes_missing_and_incompatible_adapters() {
    let src = r#"simulator lang=spectre
subckt tap (p n)
  V (p n) vsource dc=1
ends tap
subckt tap__rtl (p n)
  V (p n) vsource dc=3
ends tap__rtl
subckt stage (out)
  inner (out 0) tap
ends stage
amsd {
  config instance="top.A.inner" use=rtl fallback=spice; // }
  config inst=B.inner view=osdi fallback=spice
};
A (a) stage
B (b) stage"#;
    let deck = Deck::new(src);
    for (probe, volts) in [("v(a)", 3), ("v(b)", 1)] {
        let run = deck.run("dc", &["--probe", probe]);
        let log = String::from_utf8_lossy(&run.stderr);
        assert!(log.contains("B.inner: osdi view unavailable"), "{log}");
        assert_eq!(output(run), format!("{probe}\n{volts}\n"));
    }

    // An adapter with reversed pins must fail even with fallback enabled.
    deck.write("test.sp", &src.replace("tap__rtl (p n)", "tap__rtl (n p)"));
    let run = deck.run("dc", &["--probe", "v(a)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
    assert!(
        err.contains("top.A.inner: rtl view tap__rtl pin mismatch"),
        "{err}"
    );
}

#[test]
fn included_amsd_errors_preserve_block_origin_and_statement_location() {
    let deck = Deck::new("simulator lang=spectre\ninclude \"views.scs\"\nV (out 0) vsource dc=1");
    for (statement, reason) in [
        (
            "ie scope=X.pad trise_ps=5mV",
            r#"IE card X.pad trise_ps: unexpected unit V in "5mV", expected s"#,
        ),
        (
            "ie instance=X.pad rhi=1k",
            "duplicate IE card X.pad (first defined as top.X.pad at amsd 2:1)",
        ),
        (
            r#"config inst=X.pad view=veryl fallback="rtl; }""#,
            r#"X.pad: expected fallback=spice, got "rtl; }""#,
        ),
    ] {
        deck.write(
            "views.scs",
            &format!(
                "// bindings\r\n\r\namsd {{\r\nie scope=top.X.pad vsup=auto // }}\r\nie rlo=1k; {statement}\r\n}};"
            ),
        );
        let run = deck.run("dc", &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
        assert!(
            err.contains(&format!("views.scs:3: amsd 3:12: {reason}")),
            "{err}"
        );
    }
}

#[test]
fn libraries_select_relative_sections_and_preserve_per_instance_conditions() {
    let d=Deck::new("sections\n.lib 'lib dir/first.lib' TYP\nX1 a cell gain=2\nX2 b cell gain=3\n.tran 1n 1n\n.end\n");
    fs::create_dir(d.0.join("lib dir")).unwrap();
    d.write("lib dir/first.lib",".lib wrong\n.include absent.lib\n.endl\n.lib typ\n.lib nested.lib values\n.include cell.inc\n.endl TYP\n");
    d.write(
        "lib dir/nested.lib",
        ".lib values\n.param base=4\n.endl vals\n",
    );
    d.write("lib dir/cell.inc",".subckt cell out gain=1\n.if (gain>2)\nB1 out 0 V={gain*base}\n.else\nV1 out 0 {base}\n.endif\n.ends\n");
    let csv = output(d.run("sim", &["--probe", "v(a),v(b)"]));
    let last: Vec<f64> = csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(&last[1..], &[4., 12.]);
    d.write("lib dir/nested.lib", ".lib other\n.endl\n");
    let run = d.run("sim", &["--probe", "v(a)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("missing .lib section values"));
    d.write(
        "lib dir/nested.lib",
        ".lib values\n.lib first.lib typ\n.endl\n",
    );
    let run = d.run("sim", &["--probe", "v(a)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("cyclic"));
}

#[test]
fn measurements_include_the_settled_switch_at_tstop() {
    let d = Deck::new(
        "terminal switch\nV1 rail 0 1\nV2 gate 0 pwl(0 0 2 2)\n\
        S1 rail out gate 0 sw1\n.model sw1 sw(ron=1k roff=1meg vt=0.75 vh=0.25)\n\
        R1 out 0 1k\n.tran 0.125 1\n.meas tran incoming find v(out) at=1\n\
        .meas tran peak max v(out)\n.meas tran hit when v(out)=0.25 rise=1\n\
        .meas tran area integ v(out)",
    );
    for args in [["--save-state", "state"], ["--restart", "state"]] {
        let run = d.run("sim", &args);
        let log = String::from_utf8_lossy(&run.stderr);
        assert!(run.status.success(), "{log}");
        for (key, expected) in [
            ("incoming", 1. / 1001.),
            ("peak", 0.5),
            ("hit", 1.),
            ("area", 1. / 1001.),
        ] {
            let prefix = format!("{key} = ");
            let value = log
                .lines()
                .find_map(|line| line.strip_prefix(&prefix))
                .unwrap();
            close(value.parse().unwrap(), expected, 1e-9);
        }
    }
}

#[test]
fn device_measurements_share_transient_samples_with_voltage_and_branch_probes() {
    let deck = Deck::new(
        "Branch current measurement
V1 a 0 PULSE(0 8 0 1n 1n 5n 20n)
R1 a b 1k
R2 b 0 3k
C1 b 0 1p
.save v(b) @r1[i]
.print tran v(b) @r1[i]
.tran 0.1n 20n
.meas tran i5 find @R1[I] at=5n
.meas tran alias find i(r1) at=5n
.meas tran drop find v(a,b) at=5n
.meas tran source find i(v1) at=5n
.meas tran peak max @r1[i]
.meas tran vpeak max v(a,b)
.meas tran trip when @r1[i]=1m cross=1
.meas tran vtrip when v(a,b)=1 cross=1
.end",
    );
    for report in [
        batch_report(&deck, &[]),
        json::parse(&output(deck.run("sim", &["--json"]))),
    ] {
        let m = &report["runs"].array()[0]["measurements"];
        let amps = m["i5"].number();
        close(amps, 2.016e-3, 1e-7);
        assert_eq!(amps, m["alias"].number());
        close(amps, m["drop"].number() / 1000., 1e-15);
        close(amps, -m["source"].number(), 1e-15);
        close(m["peak"].number(), m["vpeak"].number() / 1000., 1e-15);
        close(m["trip"].number(), m["vtrip"].number(), 1e-20);
    }
}

#[test]
fn ac_device_measurements_scale_both_current_components() {
    let deck = Deck::new(
        "AC resistor
V1 a 0 AC 2 60
R1 a 0 1k
.ac lin 2 10 100
.meas ac real_part find @r1[i] at=10
.meas ac imaginary_part find ii(r1) at=100
.meas ac magnitude find im(r1) at=100
.end",
    );
    for report in [
        batch_report(&deck, &[]),
        json::parse(&output(deck.run("ac", &["--probe", "v(a)", "--json"]))),
    ] {
        let m = &report["runs"].array()[0]["measurements"];
        close(m["real_part"].number(), 1e-3, 1e-15);
        close(m["imaginary_part"].number(), 3_f64.sqrt() * 1e-3, 1e-15);
        close(m["magnitude"].number(), 2e-3, 1e-15);
    }
}

#[test]
fn device_measurements_bind_scoped_mos_outputs_without_saves() {
    let deck = Deck::new(
        "Scoped MOS
.model n nmos(level=1 vto=.4 kp=100u)
.subckt cell d g
M1 d g 0 0 n w=2u l=1u
.meas dc local find @m1[id] at=1
.ends
X1 d g cell
Vd d 0 1
Vg g 0 0
.dc Vg 0 1 .1
.meas dc drain find i(x1.m1) at=1
.meas dc slope find @x1.m1[gm] at=1
.meas dc mid find @x1.m1[id] when @x1.m1[gm]=80u rise=1
.end",
    );
    for report in [
        batch_report(&deck, &[]),
        json::parse(&output(deck.run("dc", &["--probe", "v(g)", "--json"]))),
    ] {
        let m = &report["runs"].array()[0]["measurements"];
        close(m["x1.local"].number(), 36e-6, 2e-12);
        assert_eq!(m["x1.local"].number(), m["drain"].number());
        close(m["slope"].number(), 120e-6, 1e-15);
        close(m["mid"].number(), 16e-6, 2e-12);
    }
}

#[test]
fn device_measurements_sample_time_varying_mos_operating_points() {
    let circuit = "Ramp
Vd d 0 1
Vg g 0 PWL(0 0 1n 1)
.model n nmos(level=1 vto=.4 kp=100u)
M1 d g 0 0 n w=2u l=1u
.tran 100p 2n
.meas tran start find @m1[id] at=0
.meas tran endval find @m1[id] at=2n
.meas tran peak max @m1[gm]
.end";
    let deck = Deck::new(circuit);
    let report = json::parse(&output(deck.run("sim", &["--probe", "v(g)", "--json"])));
    let m = &report["runs"].array()[0]["measurements"];
    close(m["start"].number(), 0., 2e-12);
    close(m["endval"].number(), 36e-6, 2e-12);
    close(m["peak"].number(), 120e-6, 1e-15);

    deck.write("test.sp", &circuit.replace("@m1[gm]", "@m1[bad]"));
    let failed = deck.run("sim", &["--probe", "v(g)"]);
    assert!(!failed.status.success());
    let log = String::from_utf8_lossy(&failed.stderr);
    assert!(log.contains("test.sp:9: unknown MOS1 opvar bad"), "{log}");
}

#[test]
fn interpolated_crossings_and_clipped_measurement_windows() {
    let d=Deck::new("ramp\nV1 a 0 PWL(0 0 10n 10)\nV2 b 0 1\n.tran 4n 10n\n.meas tran at5 find v(a,b) at=5n\n.meas tran average avg v(a) from=2n to=7n\n.meas tran delay trig v(a) val=1 rise=1 targ v(a) val=6 rise=1\n.meas tran hit when v(a)=3 rise=1\n.end\n");
    let run = d.run("sim", &["--json"]);
    let stderr = String::from_utf8_lossy(&run.stderr).into_owned();
    output(run);
    for (name, expected, tol) in [
        ("at5", 4., 1e-10),
        ("average", 4.5, 1e-10),
        ("delay", 5e-9, 1e-18),
        ("hit", 3e-9, 1e-18),
    ] {
        let value = stderr
            .lines()
            .filter_map(|l| l.split_once(" = "))
            .find(|(k, _)| *k == name)
            .unwrap()
            .1
            .parse()
            .unwrap();
        close(value, expected, tol);
    }
}

#[test]
fn dspf_instance_section_does_not_stamp_deck_devices() {
    let d = Deck::new("divider\nV1 in 0 1\nRload out 0 1k\n.end\n");
    let args = ["--probe", "v(out)", "--parasitics", "test.dspf"];
    let rc = "*|DSPF 1.0\n.subckt extracted in out\n*|NET out 0\nRwire in out 1k";
    for (section, device) in [
        ("* Instance Section", "Rload out 0 1k"),
        ("*|INSTANCE", "M1 out in 0 0 nmos\n+ w=1u l=100n"),
    ] {
        d.write("test.dspf", &format!("{rc}\n{section}\n{device}\n.ends\n"));
        let csv = output(d.run("dc", &args));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-12);
    }
    d.write("test.dspf", &format!("{rc}\nM1 out in 0 0 nmos\n.ends\n"));
    let invalid = d.run("dc", &args);
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("expected RC card"));
}

#[test]
fn dspf_late_ground_covers_pins_and_does_not_end_the_instance_section() {
    let d = Deck::new("return\nV1 in 0 1\nRload in 0 1k");
    let rc = "*|NET VSS 0
*|P (vss B)
*|I (tap Rload n B)
Rwire tap VsS 1k
C1 VSS 0 1p
* Instance Section
Rload in tap 1k";
    for text in [
        format!("*|GROUND_NET VSS\n{rc}"),
        format!("{rc}\n*|ground_net vSs"),
    ] {
        d.write("pins.dspf", &format!("{text}\nRother tap 0 10\n.ends"));
        assert_eq!(
            output(d.run_netlist("pins.dspf", "rc", &[])),
            "nodes=2 resistors=1 capacitors=1\n"
        );
        let reduced = reduce_extraction(&d, "pins.dspf", "out.dspf", "1");
        assert!(reduced.contains("*|GROUND_NET vss\n"), "{reduced}");
        for file in ["pins.dspf", "out.dspf"] {
            let dc = output(d.run("dc", &["--parasitics", file, "--probe", "v(tap)"]));
            close(dc.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-12);
        }
    }
}

#[test]
fn dspf_conflicting_late_ground_cannot_replace_a_reduction() {
    let d = Deck::new("*|GROUND_NET VSS\nR1 a VSS 10\n*|GROUND_NET other");
    d.write("old.dspf", "previous output");
    let result = d.run("rc", &["--ports", "a", "--reduce", "old.dspf"]);
    assert!(!result.status.success());
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(
        err.contains("test.sp:3: conflicting DSPF *|GROUND_NET"),
        "{err}"
    );
    assert_eq!(
        fs::read_to_string(d.0.join("old.dspf")).unwrap(),
        "previous output"
    );
}

#[test]
fn dspf_late_ground_applies_to_earlier_rc_endpoints() {
    let deck = Deck::new("late ground\nV1 in 0 1\nRload n2 0 1k");
    let rc = "R1 in VSS 3k\nR2 vss n2 3k\nC1 n2 VSS 1p";
    for text in [
        format!("*|GROUND_NET VSS\n{rc}"),
        format!("{rc}\n*|GROUND_NET VSS"),
    ] {
        deck.write("test.dspf", &text);
        assert_eq!(
            output(deck.run("dc", &["--parasitics", "test.dspf", "--probe", "v(n2)"])),
            "v(n2)\n0\n"
        );
    }
}

#[test]
fn dspf_ground_owner_accepts_deck_ground_and_preserves_return_resistance() {
    for ground in ["0", "GND", "VSS"] {
        let d = Deck::new(&format!("return\nV1 in 0 1\nRload in {ground} 1k\n.end\n"));
        let pins = "*|GROUND_NET vSs\n*|NET VSS 0\n*|I (tap Rload 2 B 0 0 0)\nRwire tap VSS 1k";
        let args = ["--probe", "v(tap)", "--parasitics", "pins.dspf"];
        d.write("pins.dspf", pins);
        let csv = output(d.run("dc", &args));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-12);

        reduce_extraction(&d, "pins.dspf", "reduced.dspf", "1");
        let csv = output(d.run("dc", &["--probe", "v(tap)", "--parasitics", "reduced.dspf"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-12);

        d.write("pins.dspf", &pins.replace("*|NET VSS", "*|NET other"));
        let invalid = d.run("dc", &args);
        assert!(!invalid.status.success());
        assert!(String::from_utf8_lossy(&invalid.stderr).contains("belongs to other"));
    }
}

#[test]
fn spef_metadata_after_ports_stays_out_of_the_reduced_subcircuit() {
    for metadata in [
        "*DEFINE\n*2 \"cell\"",
        "*POWER_NETS\n*2",
        "*GROUND_NETS\nvss",
    ] {
        let d = Deck::new(&format!(
            "*SPEF \"IEEE 1481-1998\"
*R_UNIT 1 OHM
*NAME_MAP
*1 in
*2 supply
*PORTS
*1 I
out O
{metadata}
*D_NET *1 0
*RES
1 *1 out 10
*END"
        ));
        output(d.run("rc", &["--reduce", "reduced.dspf"]));
        let reduced = fs::read_to_string(d.0.join("reduced.dspf")).unwrap();
        assert_eq!(reduced.lines().nth(1), Some("+ in out"), "{metadata}");
    }
}

#[test]
fn rc_import_scales_units_resolves_names_and_stamps_the_circuit() {
    let d = Deck::new("parasitics\nV1 in 0 1\nRload out 0 1k\n.end\n");
    d.write("test.spef","*SPEF \"IEEE 1481-1998\"\n*R_UNIT 1 KOHM\n*C_UNIT 1 FF\n*NAME_MAP\n*1 in\n*2 out\n*D_NET *1 5\n*CAP\n1 *1 2\n2 *1 *2 3\n*RES\n1 *1 *2 0.9:1:1.1\n*END\n*D_NET *2 3\n*CAP\n1 *2 *1 3\n*END\n");
    d.write("test.dspf","*|DSPF 1.0\n.subckt extracted in out\n*|GROUND_NET VSS\nR1 in out 1k\nC1 in VSS 2f\nC2 in out 3f\n.ends\n");
    for path in ["test.spef", "test.dspf"] {
        let csv = output(d.run("dc", &["--probe", "v(out)", "--parasitics", path]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-12);
        let row = output(d.run(
            "ac",
            &[
                "--source",
                "V1",
                "--start",
                "1e11",
                "--probe",
                "v(out)",
                "--parasitics",
                path,
            ],
        ));
        let b = std::f64::consts::TAU * 1e11 * 3e-15;
        let re: f64 = row
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        close(re, (2e-6 + b * b) / (4e-6 + b * b), 1e-12);
    }
}

#[test]
#[ignore = "requires the unmodified IHP SG13G2 model bundle and ngspice-47"]
fn original_ihp_library() {
    let bundle =
        zams_api::clean_canonicalize(&zams_cli::env_compat::osdi_dir(None).unwrap()).unwrap();
    let lib = bundle.join("ihp_sg13g2/models/cornerMOSlv.lib");
    let osdi = bundle.join("osdi/psp103.osdi");
    let d = Deck::new("");
    for corner in [
        "mos_tt",
        "mos_ff",
        "mos_ss",
        "mos_sf",
        "mos_fs",
        "mos_tt_stat",
        "mos_tt_mismatch",
        "mos_ss_mismatch",
        "mos_ff_mismatch",
        "mos_sf_mismatch",
        "mos_fs_mismatch",
    ] {
        d.write("test.sp",&format!("IHP inverter\n.lib '{}' {corner}\nVdd vdd 0 1.2\nVin in 0 pulse(0 1.2 100p 50p 50p 450p 1n)\nXp out in vdd vdd sg13_lv_pmos w=1u l=0.13u\nXn out in 0 0 sg13_lv_nmos w=0.5u l=0.13u\nCload out 0 10f\n.tran 10p 1.2n 0 0.5p\n.end\n",lib.display()));
        let mut args = vec![
            "--osdi",
            osdi.to_str().unwrap(),
            "--osdi-dir",
            bundle.to_str().unwrap(),
            "--probe",
            "v(out)",
        ];
        if corner == "mos_tt" {
            args.push("--verify-ngspice");
        }
        let csv = output(d.run("sim", &args));
        let values: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|l| l.split_once(',').unwrap().1.parse().unwrap())
            .collect();
        assert!(
            values.iter().any(|x| *x < 0.1) && values.iter().any(|x| *x > 1.1),
            "{corner}"
        );
    }
}

#[test]
fn numeric_flags_accept_spice_scales_and_reject_overflow() {
    let d = Deck::new("scales\nVin in 0 SIN(0 1 1Meg) AC 1\nR1 in 0 1k\n.tran 20n 2u");
    for (command, flag, scaled, decimal) in [
        ("ac", "--start", "100k", "1e5"),
        ("four", "--fundamental", "1Meg", "1e6"),
        ("soa", "--limit", "500m", "0.5"),
    ] {
        let run = |value| d.run(command, &["--probe", "v(in)", flag, value]);
        assert_eq!(output(run(scaled)), output(run(decimal)), "{flag}");
        let invalid = run("1e308k");
        assert!(!invalid.status.success());
        assert!(String::from_utf8_lossy(&invalid.stderr).contains(flag));
    }
}

#[test]
fn measurements_use_the_requested_sweep_and_probe_component() {
    let d=Deck::new("sweeps\nVdrive in 0 0\nR1 in out 1k\nR2 out 0 1k\nC1 out 0 1u\n.dc Vdrive 1 -1 -0.25\n.meas dc gain find v(out) at=-0.5\n.meas ac amplitude find vm(out) at=1000\n.end\n");
    for (cmd, args, name, expected) in [
        ("dc", vec!["--probe", "v(out)"], "gain", -0.25),
        (
            "ac",
            vec!["--probe", "v(out)", "--source", "Vdrive", "--start", "1000"],
            "amplitude",
            1. / 2f64.hypot(std::f64::consts::TAU),
        ),
    ] {
        let run = d.run(cmd, &args);
        let err = String::from_utf8_lossy(&run.stderr).into_owned();
        output(run);
        let (key, val) = err.trim().split_once(" = ").unwrap();
        assert_eq!(key, name);
        close(val.parse().unwrap(), expected, 1e-12);
    }
}

#[test]
fn failed_recording_preserves_previous_waveform_and_library() {
    let d = Deck::new(
        "outputs\n.lib part.lib use\n.tran 1n 2n\n.meas tran late find v(x) at=3n\n.end\n",
    );
    let part = ".lib use\nV1 x 0 1\n.endl use\n";
    d.write("part.lib", part);
    d.write("run.wave", "prior");
    for path in ["part.lib", "run.wave"] {
        assert!(!d
            .run("sim", &["--probe", "v(x)", "--wave-out", path])
            .status
            .success());
    }
    assert_eq!(fs::read_to_string(d.0.join("part.lib")).unwrap(), part);
    let published = fs::read(d.0.join("run.wave")).unwrap();
    assert!(published.starts_with(zams_cli::zwf::MAGIC));
    let failure = d.run("sim", &["--probe", "v(missing)", "--wave-out", "run.wave"]);
    assert!(!failure.status.success());
    assert_eq!(fs::read(d.0.join("run.wave")).unwrap(), published);
}

#[test]
fn nodeset_selects_either_stable_solution_without_clamping_it() {
    for seed in [0.8f64, -0.8] {
        let d = Deck::new(&format!(
            "latch\nB1 q 0 V=tanh(2*V(q))\n.nodeset V(q)={seed}\n.end\n"
        ));
        let csv = output(d.run("dc", &["--probe", "v(q)"]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            seed.signum() * 0.957504024,
            1e-8,
        );
    }
}

#[test]
fn dc_reverse_biased_clamps_behind_a_wire_are_independent_of_card_order() {
    for (wire, supply) in [("0.2", 1.0), ("1", 1.8), ("47", 3.3), ("1k", 2.5)] {
        let rail = format!("Vdd vdd 0 {supply}");
        let pad = format!("V1 a 0 AC 1\nC1 a w 1p\nR1 w out {wire}\nD1 0 out dx\nD2 out vdd dx");
        for (first, last) in [(&rail, &pad), (&pad, &rail)] {
            let deck = Deck::new(&format!(
                "ESD clamps\n{first}\n{last}\n.model dx d(is=1e-15)\n.op\n.end"
            ));
            let run =
                |threads| output(deck.run("dc", &["--probe", "v(out),v(w)", "--threads", threads]));
            let csv = run("1");
            assert_eq!(csv, run("4"));
            let (out, w) = csv.lines().nth(1).unwrap().split_once(',').unwrap();
            close(out.parse().unwrap(), supply / 2., 1e-12);
            assert_eq!(out, w);
        }
    }
}

#[test]
fn dc_grid_applies_temperature_to_diode_and_preserves_descending_range() {
    let d=Deck::new("temperature and parameter sweep\n.model dmod d(is=1p)\nI1 0 out {bias}\nD1 out 0 dmod\n.step lin param bias 3m 1m -1m\n.temp -40 80\n.end");
    let csv = output(d.run("dc", &["--probe", "v(out)"]));
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("bias,temp,v(out)"));
    // Forward voltages from ngspice-47 at -40 and +80 C (model TNOM=27 C).
    for (current, voltages) in [
        (0.003, [0.701431347, 0.453237892]),
        (0.002, [0.693285024, 0.440898742]),
        (0.001, [0.679358792, 0.419804831]),
    ] {
        for (temp, voltage) in [-40., 80.].into_iter().zip(voltages) {
            let row: Vec<f64> = lines
                .next()
                .unwrap()
                .split(',')
                .map(|s| s.parse().unwrap())
                .collect();
            close(row[0], current, 1e-17);
            close(row[1], temp, 0.);
            close(row[2], voltage, 2e-6);
        }
    }
    assert!(lines.next().is_none());
}

#[test]
fn decade_steps_keep_integer_bank_sizes() {
    let deck = Deck::new("");
    for (scale, bounds, expected) in [
        ("dec", "1 1000", &[1., 10., 100., 1000.][..]),
        ("dec", "1u 1m", &[1e-6, 1e-5, 1e-4, 1e-3]),
        (
            "dec",
            "1e-5 1k",
            &[1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1., 10., 100., 1000.],
        ),
        ("dec", "1000 1", &[1000., 100., 10., 1.]),
        ("dec", "1m 1u", &[1e-3, 1e-4, 1e-5, 1e-6]),
        ("oct", "1 8", &[1., 2., 4., 8.]),
        ("oct", "8 1", &[8., 4., 2., 1.]),
    ] {
        for density in [1, 3, 10] {
            deck.write(
                "test.sp",
                &format!(
                    "resistor bank
.param n=1
V1 in 0 1
Rbank in 0 {{1k/ceil(n)}}
.step {scale} param n {bounds} {density}
.op"
                ),
            );
            let run = |threads| output(deck.run("dc", &["--probe", "i(v1)", "--threads", threads]));
            let csv = run("1");
            assert_eq!(csv, run("4"));
            let rows: Vec<_> = csv.lines().skip(1).collect();
            assert_eq!(rows.len(), (expected.len() - 1) * density + 1, "{csv}");
            for (&n, row) in expected.iter().zip(rows.iter().step_by(density)) {
                let (value, current) = row.split_once(',').unwrap();
                assert_eq!(value.parse::<f64>().unwrap(), n, "{csv}");
                assert_eq!(current.parse::<f64>().unwrap(), -n.ceil() / 1000., "{csv}");
            }
        }
    }
}

#[test]
fn step_list_and_divider_use_the_same_conditional_parameter_alias() {
    // #431: unit depends on the selected base through a separate declaration.
    let deck = Deck::new(
        "divider
.param fast=1 base=1k
.if (fast)
.param base=4k
.endif
.param unit={1k*sqrt(base/1k)}
.step param rtop list {unit} {2*unit}
V1 in 0 1
R1 in out {rtop}
R2 out 0 {unit}
.op",
    );
    let csv = output(deck.run("dc", &["--probe", "v(out)"]));
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("rtop,v(out)"));
    for (rtop, volts) in [(2000., 0.5), (4000., 1. / 3.)] {
        let (r, v) = lines.next().unwrap().split_once(',').unwrap();
        close(r.parse().unwrap(), rtop, 1e-10);
        close(v.parse().unwrap(), volts, 1e-12);
    }
    assert_eq!(lines.next(), None);
}

#[test]
fn scope_and_conditionals_are_reelaborated_per_step() {
    let d=Deck::new("sweep conditionals\n.step param k list 1 2 1\n.param gain={2*k}\n.subckt cell out\n.if (gain>2)\nB1 out 0 V={gain}\n.else\nV1 out 0 0\n.endif\n.ends\nX1 out cell\n.end");
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "k,v(out)\n1,0\n2,4\n1,0\n"
    );
}

#[test]
fn transient_maxord_matches_the_selected_integrator_on_an_rc_ramp() {
    let d = Deck::new("");
    let simulate = |options: &str| {
        d.write(
            "test.sp",
            &format!(
                "RC ramp\nI1 0 x PWL(0 0 1 1)\nR1 x 0 1\nC1 x 0 1\n{options}\n.tran 0.1 1\n.end"
            ),
        );
        output(d.run("sim", &["--probe", "v(x)"]))
    };
    let be = simulate(".option method=be");
    let trap = simulate(".option method=trap");
    let gear = simulate(".option method=gear");
    assert_ne!(be, trap);
    assert_ne!(be, gear);
    assert_ne!(trap, gear);
    assert_eq!(simulate(""), trap);
    assert_eq!(simulate(".options maxord=1"), be);
    assert_eq!(simulate(".options maxord=2"), trap);
    for (method, second_order) in [("TrAp", &trap), ("GEAR", &gear), ("bDf", &gear)] {
        let card = format!(".OpTiOnS MeThOd={method}, MaXoRd");
        assert_eq!(simulate(&format!("{card}=1")), be, "{method}");
        assert_eq!(&simulate(&format!("{card}=2")), second_order, "{method}");
    }
}

#[test]
fn savecurrents_transient_matches_explicit_probes_and_preserves_filters() {
    let d = Deck::new(
        "saved branch currents
.option savecurrents
VZ in 0 PWL(0 0 1u 1)
L1 in out 1u
R1 out 0 1k
.save v(out)
+ v(out)
.probe TRAN v(out)
+ i(vz)
.tran 0.2u 1u",
    );
    let csv = output(d.run("sim", &[]));
    assert_eq!(csv.lines().next(), Some("time_s,v(out),i(vz),i(l1)"));
    assert_eq!(
        csv,
        output(d.run("sim", &["--probe", "v(out),i(vz),i(l1)"]))
    );
    let last = csv.lines().last().unwrap().split(',').collect::<Vec<_>>();
    close(last[3].parse().unwrap(), 1e-3, 2e-6);
    close(last[2].parse().unwrap(), -1e-3, 2e-6);
    assert!(output(d.run("sim", &["--probe", "v(out)"])).starts_with("time_s,v(out),i(l1),i(vz)\n"));
}

#[test]
fn savecurrents_dc_operating_point_and_sweep_use_signed_branch_currents() {
    let src = "saved bias currents
.OPTIONS SaVeCuRrEnTs
VZ in 0 2
VA in out 0
R1 out 0 1k
.op";
    let d = Deck::new(src);
    assert_eq!(
        output(d.run("dc", &[])),
        "v(in),v(out),i(va),i(vz)\n2,2,0.002,-0.002\n"
    );
    assert_eq!(output(d.run("op", &[])), output(d.run("dc", &[])));
    assert_eq!(output(d.run("dc", &["--probe", "v(out)"])), "v(out)\n2\n");
    d.write("test.sp", &format!("{src}\n.dc VZ 1 2 1"));
    assert_eq!(
        output(d.run("dc", &[])),
        "source_value,v(in),v(out),i(va),i(vz)\n1,1,1,0.001,-0.001\n2,2,2,0.002,-0.002\n"
    );
}

#[cfg(unix)]
#[test]
fn savecurrents_respects_instance_selection_in_op_and_dc() {
    let src = "device operating points
.option savecurrents
pre_osdi mos.osdi
.model bin mos4
VZ in 0 2
VA in out 0
R1 out 0 1k
M1 out 0 0 0 bin rd=0
M2 out 0 0 0 bin rd=0
.op";
    let d = Deck::new(src);
    compile_mock_mos(&d.0.join("mos.osdi"));
    let selected = ["--instance", "M2"];
    for cmd in ["dc", "op"] {
        let table = output(d.run(cmd, &selected));
        let mut lines = table.lines();
        assert!(
            lines.next().unwrap().starts_with("instance,gm_S,gds_S,"),
            "{table}"
        );
        assert!(lines.next().unwrap().starts_with("\"m2\","), "{table}");
        assert_eq!(lines.next(), None);

        let missing = d.run(cmd, &["--instance", "missing"]);
        assert!(!missing.status.success() && missing.stdout.is_empty());
        assert!(String::from_utf8_lossy(&missing.stderr).contains("unknown OSDI instance missing"));

        assert_eq!(
            output(d.run(cmd, &[])),
            "v(in),v(out),i(va),i(vz)\n2,2,0.002,-0.002\n"
        );
    }

    let conflict = d.run("dc", &["--probe", "v(out)", "--instance", "M2"]);
    assert!(!conflict.status.success() && conflict.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&conflict.stderr).contains("cannot combine --probe and --instance")
    );

    d.write("test.sp", &format!("{src}\n.dc VZ 1 2 1"));
    let sweep = output(d.run("dc", &selected));
    let mut lines = sweep.lines();
    assert!(
        lines
            .next()
            .unwrap()
            .starts_with("source_value,instance,gm_S,"),
        "{sweep}"
    );
    assert!(lines.next().unwrap().starts_with("1,\"m2\","), "{sweep}");
    assert!(lines.next().unwrap().starts_with("2,\"m2\","), "{sweep}");
    assert_eq!(lines.next(), None);
}

#[cfg(unix)]
#[test]
fn op_skips_spice_mos1_cards_in_osdi_instance_order() {
    let d = Deck::new("");
    compile_mock_mos(&d.0.join("mos.osdi"));
    d.write(
        "mixed.scs",
        "simulator lang=spectre
model nch mos1 type=n vto=0.5 kp=200u lambda=0.02
simulator lang=spice
.model mm mos4
Vdd d 0 1.8
Vgs g 0 1.2
M1 d g 0 0 nch W=10u L=1u
M2 d g 0 0 mm
.end",
    );
    let table = output(d.run_netlist("mixed.scs", "op", &["--osdi", "mos.osdi"]));
    let mut lines = table.lines();
    assert!(
        lines.next().unwrap().starts_with("instance,gm_S,gds_S,"),
        "{table}"
    );
    assert!(lines.next().unwrap().starts_with("\"m2\","), "{table}");
    assert_eq!(lines.next(), None);

    // A native-only deck reports node voltages but has no OSDI device table.
    d.write(
        "native.scs",
        "simulator lang=spectre
model nch mos1 type=n vto=0.5 kp=200u lambda=0.02
simulator lang=spice
Vdd d 0 1.8
Vgs g 0 1.2
M1 d g 0 0 nch W=10u L=1u
.end",
    );
    let native = output(d.run_netlist("native.scs", "op", &[]));
    assert!(
        native.starts_with("v(d),v(g),i(vdd),i(vgs)\n1.8,1.2,"),
        "{native}"
    );

    let devices = d.run_netlist("native.scs", "op", &["--devices"]);
    let err = String::from_utf8_lossy(&devices.stderr);
    assert!(
        !devices.status.success() && err.contains("no OSDI instances for operating-point table"),
        "{err}"
    );
    let selected = d.run_netlist(
        "mixed.scs",
        "op",
        &["--osdi", "mos.osdi", "--instance", "M1"],
    );
    let err = String::from_utf8_lossy(&selected.stderr);
    assert!(
        !selected.status.success() && err.contains("unknown OSDI instance M1"),
        "{err}"
    );
}

#[test]
fn savecurrents_sweep_checks_the_wave_header_and_respects_disable() {
    let src = "saved wave
.option savecurrents
V1 a 0 1
R1 a 0 1k
.tran 1n 2n";
    let d = Deck::new(src);
    let wave = ["--wave-out", "saved.xwf"];
    output(d.run("sim", &wave));
    let original = fs::read(d.0.join("saved.xwf")).unwrap();
    output(d.run(
        "sim",
        &["--wave-out", "explicit.xwf", "--probe", "v(a),i(v1)"],
    ));
    assert_eq!(original, fs::read(d.0.join("explicit.xwf")).unwrap());
    d.write("test.sp", &format!("{src}\n.alter second branch\nV2 b 0 2"));
    let run = d.run("sim", &wave);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success() && err.contains("inconsistent sweep output columns"),
        "{err}"
    );
    assert_eq!(original, fs::read(d.0.join("saved.xwf")).unwrap());
    d.write("test.sp", &format!("{src}\n.options SAVECURRENTS=Off"));
    let run = d.run("sim", &[]);
    assert!(
        !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("missing --probe")
    );
}

#[test]
fn invalid_savecurrents_fails_before_output_even_with_explicit_probes() {
    for value in ["2", "-1", "maybe", "0.5", "", "=on"] {
        let d = Deck::new(&format!(
            "bad flag\nV1 n 0 1\n.OPTION SaveCurrents={value}\n.tran 1n 2n"
        ));
        for cmd in ["sim", "dc"] {
            let run = d.run(cmd, &["--probe", "v(n)"]);
            let err = String::from_utf8_lossy(&run.stderr);
            assert!(
                !run.status.success() && run.stdout.is_empty(),
                "{cmd} {value}"
            );
            match value {
                "" => assert!(err.contains("missing expression"), "{err}"),
                "=on" => assert!(err.contains("expression syntax"), "{err}"),
                _ => {
                    assert!(err.contains("invalid .options savecurrents="), "{err}");
                    assert!(err.contains("boolean"), "{err}");
                }
            }
        }
    }
}

#[test]
fn invalid_maxord_fails_before_cli_output() {
    for value in ["-1", "0", "3", "1.5", "1.00000000000000001", "bad"] {
        let d = Deck::new(&format!(
            "invalid order\nV1 n 0 1\n.OPTIONS MAXORD={value} method=gear\n.tran 1u 5u"
        ));
        for cmd in ["sim", "dc"] {
            let run = d.run(cmd, &["--probe", "v(n)"]);
            let err = String::from_utf8_lossy(&run.stderr);
            assert!(
                !run.status.success() && run.stdout.is_empty(),
                "{cmd} {value}"
            );
            assert!(
                err.contains(&format!("invalid .options maxord={value}")),
                "{err}"
            );
            assert!(err.contains("integer (1 or 2)"), "{err}");
        }
    }
}

#[test]
fn swept_transient_matches_individually_elaborated_temperature_decks() {
    let template="independent runs\n.param k=1\nV1 in 0 {k}\nR1 in out 1k\nC1 out 0 1u\n.ic v(out)={temp/100}\n.tran .3m 1m\n.meas tran sample find v(out) at=1m\n.end";
    let d = Deck::new(&template.replace(".end", ".step param k list -1 2\n.temp -20 80\n.end"));
    let rows = output(d.run("sim", &["--probe", "v(out)"]));
    let mut swept = rows.lines().skip(1);
    for k in [-1, 2] {
        for temp in [-20, 80] {
            d.write(
                "test.sp",
                &template
                    .replace("k=1", &format!("k={k}"))
                    .replace(".end", &format!(".temp {temp}\n.end")),
            );
            let single = output(d.run("sim", &["--probe", "v(out)"]));
            for sample in single.lines().skip(1) {
                let row = swept.next().unwrap().splitn(3, ',').collect::<Vec<_>>();
                assert_eq!(row[0].parse::<f64>().unwrap(), f64::from(k));
                assert_eq!(row[1].parse::<f64>().unwrap(), f64::from(temp));
                assert_eq!(row[2], sample);
            }
        }
    }
    assert!(swept.next().is_none());
}

#[test]
fn analog_restart_reproduces_ten_random_waveform_suffixes() {
    let d = Deck::new("restart\nV1 in 0 SIN(0 1 1k)\nR1 in x 1k\nC1 x 0 100n\n.option method=gear\n.tran 7u 2m 0 3u\n.meas tran energy integ v(x) from=0 to=.002\n.end");
    let probes = "v(in),v(x),i(v1)";
    let baseline = output(d.run("sim", &["--probe", probes]));
    let mut seed = 0x5eed_u32;
    // Stratify ten seeded draws so even coarse accepted steps remain distinct.
    for i in 0..10 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let time = format!("{}s", (i as f64 + f64::from(seed) / 4294967296.) * 0.00019);
        let saved = d.run(
            "sim",
            &[
                "--probe",
                probes,
                "--save-at",
                &time,
                "--save-state",
                "state.bin",
            ],
        );
        let stderr = String::from_utf8(saved.stderr.clone()).unwrap();
        assert_eq!(output(saved), baseline);
        let endpoint: f64 = stderr
            .lines()
            .find_map(|s| s.strip_prefix("saved analog checkpoint at "))
            .unwrap()
            .strip_suffix(" s")
            .unwrap()
            .parse()
            .unwrap();
        let expected: Vec<_> = baseline
            .lines()
            .skip(1)
            .filter(|s| s.split(',').next().unwrap().parse::<f64>().unwrap() > endpoint)
            .collect();
        assert!(!expected.is_empty());
        let resumed = d.run("sim", &["--probe", probes, "--restart", "state.bin"]);
        let saved_measure = stderr.lines().find(|s| s.starts_with("energy = ")).unwrap();
        assert!(String::from_utf8_lossy(&resumed.stderr)
            .lines()
            .any(|s| s == saved_measure));
        let suffix = output(resumed);
        // The 18-significant-digit CSV uniquely round-trips every binary64.
        assert_eq!(suffix.lines().skip(1).collect::<Vec<_>>(), expected);
    }
    let mut corrupt = fs::read(d.0.join("state.bin")).unwrap();
    corrupt[80] ^= 1;
    fs::write(d.0.join("corrupt"), corrupt).unwrap();
    assert!(!d.run("sim", &["--restart", "corrupt"]).status.success());
    assert!(!d
        .run("sim", &["--restart", "state.bin", "--errpreset", "liberal"])
        .status
        .success());
}

#[test]
fn zoom_reads_compressed_sweep_runs() {
    let d = Deck::new("zoom\n.step param bias list 1 2\nV1 x 0 {bias}\n.tran 1n 10n\n.end");
    output(d.run("sim", &["--wave-out", "sweep.wave", "--probe", "v(x)"]));
    let image = fs::read(d.0.join("sweep.wave")).unwrap();
    assert!(image.starts_with(b"ZAMSWF2\0"));
    let slice = output(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args([
                "wave",
                "query",
                "sweep.wave",
                "--probe",
                "v(x)",
                "--run",
                "1",
            ])
            .output()
            .unwrap(),
    );
    assert!(slice.contains("v(x)"));
    let legacy = d.run(
        "sim",
        &[
            "--wave-format",
            "xwf1",
            "--wave-out",
            "legacy.zwf",
            "--probe",
            "v(x)",
        ],
    );
    assert!(!legacy.status.success() && legacy.stdout.is_empty());
    assert!(String::from_utf8_lossy(&legacy.stderr).contains("--wave-format replaced_by"));
    assert!(!d.0.join("legacy.zwf").exists());
    let csv = output(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args([
                "wave",
                "zoom",
                "--wave-in",
                "sweep.wave",
                "--probe",
                "v(x)",
                "--start",
                "2e-9",
                "--end",
                "5e-9",
                "--run",
                "1",
            ])
            .output()
            .unwrap(),
    );
    let row: Vec<f64> = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(row, [4., 2., 2.]);
}

#[test]
fn accepted_restart_emits_only_new_endpoints() {
    let d = Deck::new("restart\nV1 x 0 sin(0 1 1k)\nR1 x 0 1k\n.tran 7u 1m 0 3u\n.end");
    let flags = ["--probe", "v(x)", "--wave-grid", "accepted"];
    let saved = d.run(
        "sim",
        &[
            &flags[..],
            &[
                "--wave-out",
                "full.zwf",
                "--save-at",
                "0.000123s",
                "--save-state",
                "state",
            ],
        ]
        .concat(),
    );
    assert!(
        saved.status.success(),
        "{}",
        String::from_utf8_lossy(&saved.stderr)
    );
    let stderr = String::from_utf8_lossy(&saved.stderr);
    let checkpoint: f64 = stderr
        .lines()
        .find_map(|s| s.strip_prefix("saved analog checkpoint at "))
        .unwrap()
        .strip_suffix(" s")
        .unwrap()
        .parse()
        .unwrap();
    output(
        d.run(
            "sim",
            &[
                &flags[..],
                &["--wave-out", "resumed.zwf", "--restart", "state"],
            ]
            .concat(),
        ),
    );
    let read = |name| {
        let mut reader =
            zams_cli::zwf::Reader::open(fs::File::open(d.0.join(name)).unwrap()).unwrap();
        let rows = reader.run_rows(0).unwrap();
        let times = reader.samples(0, rows.clone()).unwrap();
        times
            .into_iter()
            .zip(reader.samples(1, rows).unwrap())
            .collect::<Vec<_>>()
    };
    let full = read("full.zwf");
    let boundary = full.iter().position(|(t, _)| *t == checkpoint).unwrap();
    assert!(!full[boundary + 1..].is_empty());
    assert_eq!(read("resumed.zwf"), full[boundary + 1..]);
}

#[test]
fn parasitics_bind_bjt_terminals_and_leave_model_and_area_intact() {
    let d = Deck::new(
        "bjt pins\nVc c 0 1\nVb b 0 .6\nVe e 0 0\nVs s 0 0\nQ1 (c,b,e,s) mod 2\n.model mod npn\n.end",
    );
    let mut spef =
        String::from("*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n");
    let mut extraction = String::new();
    for pin in ["c", "b", "e", "s"] {
        spef.push_str(&format!(
            "*D_NET {pin} 0\n*CONN\n*P {pin} I\n*I Q1:{pin} I\n*RES\n1 {pin} Q1:{pin} 100\n*END\n"
        ));
        extraction.push_str(&format!(
            "*|NET {pin} 0\n*|I (tap_{pin} Q1 {pin} I 0 0 0)\nRw{pin} {pin} tap_{pin} 100\n"
        ));
    }
    d.write("pins.dspf", &extraction);
    d.write("pins.spef", &spef);
    let expected = Deck::new("wired BJT\nVc c 0 1\nVb b 0 .6\nVe e 0 0\nVs s 0 0\nRc c tc 100\nRb b tb 100\nRe e te 100\nRs s ts 100\nQ1 tc tb te ts mod 2\n.model mod npn\n.end");
    let cur = |d: &Deck, extra: &[&str]| {
        output(d.run("dc", &[&["--probe", "i(vc)"][..], extra].concat()))
            .lines()
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    for path in ["pins.dspf", "pins.spef"] {
        close(cur(&d, &["--parasitics", path]), cur(&expected, &[]), 1e-12);
    }
    for card in [
        "Q1 c b e mod",
        "Q1 c b e mod 2",
        "Q1 c b e mod {area}",
        "Q1 c b e mod area={area}",
    ] {
        let d = Deck::new(&format!(
            "three pins\n.param area=2\n{card}\n.model mod npn\n.end"
        ));
        d.write(
            "pins.dspf",
            "*|NET mod 0\n*|I (wrong Q1 s I 0 0 0)\nRwire mod wrong 1k\n",
        );
        let r = d.run("dc", &["--probe", "v(wrong)", "--parasitics", "pins.dspf"]);
        assert!(
            !r.status.success()
                && String::from_utf8_lossy(&r.stderr).contains("unknown extraction pin"),
            "{r:?}"
        );
    }
}

#[test]
fn instance_pins_split_shared_net_and_survive_reduced_dspf_export() {
    let d=Deck::new("split\nVdrive metal 0 1\nXload metal 0 cell\nXother metal 0 cell\n.subckt cell A B\nRinside A B 1k\n.ends\n.end\n");
    // Two identical cells share the schematic net, but have different wire resistances.
    d.write("pins.spef","*SPEF \"IEEE 1481-1998\"\n*DELIMITER |\n*R_UNIT 1 KOHM\n*C_UNIT 1 FF\n*NAME_MAP\n*1 metal\n*2 Xload\n*3 Xother\n*PORTS\n*1 I\n*D_NET *1 1\n*CONN\n*P *1 I\n*I *2|A I\n*I *3|A I\n*CAP\n1 *1 1\n*RES\n1 *1 mid 0.5\n2 mid *2|A 0.5\n3 *1 *3|A 3\n*END\n");
    let args = ["--reduce", "reduced.dspf", "--fmax", "1meg"];
    let report = output(d.run_netlist("pins.spef", "rc", &args));
    assert_eq!(report.matches("relative_delta_y=").count(), 4);
    assert!(report.contains("eliminated=1"));
    for file in ["pins.spef", "reduced.dspf"] {
        let csv = output(d.run("dc", &["--probe", "i(vdrive)", "--parasitics", file]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            -0.00075,
            1e-12,
        );
    }
}

#[test]
fn primitive_pin_rebinding_validates_terminal_and_owner() {
    let d = Deck::new("split\nVdrive metal 0 1\nRload metal 0 1k\n.end\n");
    for (pin, owner, expected) in [
        ("1", "metal", ""),
        ("3", "metal", "unknown extraction pin"),
        ("p", "other", "deck connects metal"),
    ] {
        d.write(
            "pins.dspf",
            &format!(
                "*|NET {owner} 0\n*|I (load_end Rload {pin} I 0 0 0)\nRwire metal load_end 1k\n"
            ),
        );
        let run = d.run(
            "dc",
            &["--probe", "v(load_end)", "--parasitics", "pins.dspf"],
        );
        if expected.is_empty() {
            close(
                output(run).lines().nth(1).unwrap().parse().unwrap(),
                0.5,
                1e-12,
            );
        } else {
            assert!(!run.status.success());
            assert!(String::from_utf8_lossy(&run.stderr).contains(expected));
        }
    }
}

#[test]
fn reduction_preserves_formal_port_order_and_nonpassive_pivot() {
    let d = Deck::new("");
    d.write(
        "input.dspf",
        ".subckt extracted out\n+ in ; formal order\n*|NET aux 0\n*|I (pin X1 A B 0 0 0)\nRaux pin 0 1k\nR1 in mid 1\nR2 mid out 1\nC1 mid 0 1n\n.ends\n",
    );
    let run = d.run_netlist(
        "input.dspf",
        "rc",
        &[
            "--reduce",
            "result.dspf",
            "--fmax",
            "1meg",
            "--rtol",
            "1e-5",
        ],
    );
    assert!(output(run).contains("eliminated=0"));
    assert!(fs::read_to_string(d.0.join("result.dspf"))
        .unwrap()
        .starts_with(".subckt extracted\n+ out in\n"));
}

#[test]
fn spectre_corner_includes_follow_the_declaring_file() {
    let d = Deck::new("// no SPICE title\nsimulator lang=spectre\ninclude \"pdk files/lib.scs\" section=tt\nsupply (in 0) vsource dc=3\nI0 (in out) cell factor=2\nload (out 0) resistor r=1k\nbias dc dev=supply param=dc start=0 stop=3 step=1\nrun tran stop=2n step=1n");
    fs::create_dir(d.0.join("pdk files")).unwrap();
    d.write("pdk files/lib.scs", "simulator lang=spectre\nlibrary foundry\nsection ss\ninclude \"absent.scs\"\nendsection ss\nsection tt\ninclude \"cell.scs\" // relative to this library\nendsection tt\nendlibrary foundry");
    d.write(
        "pdk files/cell.scs",
        "subckt cell (p q)\nparameters factor=1\nres (p q) resistor \\\n r=1k * factor\nends cell",
    );
    let csv = output(d.run("sim", &["--probe", "v(out),i(supply)"]));
    let row: Vec<f64> = csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    close(row[1], 1., 1e-9);
    close(row[2], -1e-3, 1e-12);
    let dc = output(d.run("dc", &["--probe", "v(out)"]));
    let rows: Vec<_> = dc.lines().skip(1).collect();
    assert_eq!(rows.len(), 4);
    for (i, row) in rows.iter().enumerate() {
        close(
            row.split(',').next_back().unwrap().parse().unwrap(),
            i as f64 / 3.,
            1e-9,
        );
    }

    let parsed = zams_solve::parse_spice_file(d.0.join("test.sp")).unwrap();
    let resistor = parsed
        .elements()
        .iter()
        .find(|e| e.name == "i0.res")
        .unwrap();
    let origin = resistor.location.as_ref().unwrap();
    assert!(origin.file.ends_with("pdk files/cell.scs"));
    assert_eq!(origin.line, 3);
}

#[test]
fn spectre_errors_name_the_input_file_and_one_based_line() {
    let d = Deck::new("simulator lang=spectre\ninclude \"model.scs\" section=tt");
    for (body, diagnostic) in [
        ("ahdl_include \"amp.va\"", "ahdl_include"),
        ("simulator lang=veriloga", "simulator"),
        ("model nch bsim999", "bsim999"),
        ("model clamp diode rs99=1", "rs99"),
        ("X (p 0) mystery", "mystery"),
        ("r (a b) resistor r=1k tc99=2", "tc99"),
        ("r (a b c) resistor r=1k", "terminals"),
        ("r a gnd resistor r=1k", "ground"),
        ("global vss vdd", "global ground vss"),
        ("global gnd", "global ground gnd"),
        ("global GND vdd", "global ground GND"),
        ("parameters scale=missing", "missing"),
        ("parameters x=1furlong", "furlong"),
        ("v (p 0) vsource type=noise", "noise"),
        ("protect", "protect"),
        ("ends rogue", "ends"),
        ("endsection other", "endsection"),
        ("include \"missing.scs\"", "missing.scs"),
        ("include \"model.scs\" section=tt", "cyclic"),
        ("bad tran stop=-1", "transient window"),
        ("v (a 0) vsource dc=foo(3)", "foo"),
    ] {
        d.write(
            "model.scs",
            &format!("library lib\nsection tt\n// comment\n{body}\nendsection tt\nendlibrary"),
        );
        let out = d.run("sim", &["--probe", "v(a)"]);
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            !out.status.success() && err.contains("model.scs:4:") && err.contains(diagnostic),
            "{body}: {err}"
        );
    }
    d.write("model.scs", "section ss\nendsection ss");
    let out = d.run("sim", &["--probe", "v(a)"]);
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(
        err.contains("test.sp:2:") && err.contains("missing section tt"),
        "{err}"
    );
}

#[test]
fn resistance_and_charge_tables_reach_dc_and_ac_stamps() {
    let d = Deck::new("tables\n.param r=100\n.temp 26.85\nV1 p 0 DC 1 AC 1\nR1 p 0 TABLE (0 2) (290 310) ({r/2} 150 150 250)\nC1 p 0 TABLE (0 2) (300) (0 4n)");
    let dc = output(d.run("dc", &["--probe", "i(v1)"]));
    close(
        dc.lines().nth(1).unwrap().parse().unwrap(),
        -1. / 150.,
        1e-12,
    );
    let ac = output(d.run("ac", &["--probe", "i(v1)", "--start", "1000"]));
    let cols: Vec<_> = ac.lines().nth(1).unwrap().split(',').collect();
    close(
        cols[2].parse().unwrap(),
        -std::f64::consts::TAU * 1000. * 2e-9,
        1e-12,
    );
}

#[cfg(unix)]
fn compile_mock_mos(lib: &Path) {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC", "-O2"])
        .arg(source)
        .args(["-lm", "-o"])
        .arg(lib)
        .status()
        .unwrap()
        .success());
}

#[cfg(target_os = "linux")]
#[test]
fn pdk_inspect_reads_optional_sidecar_only_once() {
    let deck = Deck::new("");
    let lib = deck.0.join("mos.osdi");
    compile_mock_mos(&lib);
    let digest = zams_osdi::OsdiLibrary::file_sha256(&lib).unwrap();
    fs::write(lib.with_added_extension("sha256"), format!("{digest}\n")).unwrap();
    // Watch the file itself. OPEN and CLOSE separate consecutive reads so
    // inotify cannot coalesce accesses from two different opens.
    let run = Command::new("python3")
        .current_dir(&deck.0)
        .args([
            "-I",
            "-c",
            r#"
import ctypes, os, struct, subprocess, sys
libc = ctypes.CDLL(None)
access, close, opened = 0x01, 0x10, 0x20
fd = libc.inotify_init1(os.O_NONBLOCK | os.O_CLOEXEC)
assert fd >= 0
assert libc.inotify_add_watch(fd, b"mos.osdi.sha256", opened | access | close) >= 0
subprocess.run(sys.argv[1:], check=True)
# File watches have no variable-length filename after each event.
events = [mask for _, mask, _, _ in struct.iter_unpack("iIII", os.read(fd, 4096))]
assert events == [opened, access, close], events
"#,
        ])
        .arg(env!("CARGO_BIN_EXE_zams"))
        .args(["pdk", "inspect", "--osdi", "mos.osdi,./mos.osdi"])
        .output()
        .unwrap();
    let csv = output(run);
    assert!(csv.contains("\"mos4\""), "{csv}");
}

#[cfg(unix)]
#[test]
fn op_info_skips_builtin_mos1_before_selecting_native_slots() {
    let deck = Deck::new(
        "simulator lang=spectre
Vd (d 0) vsource dc=0.2
Vg (g 0) vsource dc=1
mfirst (d g 0 0) builtin w=2um l=1um
second (d g 0 0) native rd=10
model builtin mos1 type=n vto=0.4 kp=200u
model native mos4",
    );
    compile_mock_mos(&deck.0.join("mos.osdi"));
    let rows = output(deck.run("op", &["--osdi", "mos.osdi", "--op-info"]));
    assert_eq!(rows.lines().count(), 2);
    assert!(rows
        .starts_with("instance,model,descriptor,osdi_version,descriptor_size,opvar_count,gm_S,"));
    assert!(rows.contains(r#""second","native","mos4","0.3",240,1,"#));
    assert_eq!(
        rows,
        output(deck.run(
            "op",
            &["--osdi", "mos.osdi", "--op-info", "--instance", "second"]
        ))
    );
}

#[cfg(unix)]
#[test]
fn osdi_v5_loads_supported_strides_and_reports_rejected_abis() {
    let deck = Deck::new("native resistor\nV1 p 0 1\nN1 p 0 rm\n.model rm resistor\n.op");
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_compat.c");
    let build = |flag: &str| {
        assert!(Command::new("cc")
            .current_dir(&deck.0)
            .args(["-shared", "-fPIC", flag])
            .arg(&source)
            .args(["-lm", "-o", "model.osdi"])
            .status()
            .unwrap()
            .success());
    };
    let inspect = || {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args(["pdk", "inspect", "--osdi", "model.osdi", "--json"])
            .output()
            .unwrap()
    };
    let op = || deck.run("op", &["--osdi", "model.osdi", "--op-info"]);
    for stride in [360, 368, 400] {
        build(&format!("-DSTRIDE={stride}"));
        let rows = output(inspect());
        assert!(rows.contains("lifecycle unknown"), "{rows}");
        let count = if stride == 360 { 1 } else { 2 };
        assert_eq!(
            rows.matches(&format!(r#""0.5",{stride},1,false,"current""#))
                .count(),
            count,
            "{rows}"
        );
        assert_eq!(rows.contains("resistor_2"), count == 2);
        let row = output(op());
        assert!(
            row.contains(&format!(r#""rm","resistor","0.5",{stride},1,"#)),
            "{row}"
        );
    }
    for (flag, code, detail) in [
        ("-DMINOR=6", "osdi_unsupported_version", "0.6"),
        (
            "-DMISSING_SIZE",
            "osdi_missing_symbol",
            "OSDI_DESCRIPTOR_SIZE",
        ),
        ("-DBAD_SIZE=384", "osdi_layout_mismatch", "384"),
        ("-DFLAGS=2", "osdi_unsupported_extension", "hidden_state"),
        ("-DABSDELAY", "osdi_unsupported_extension", "absdelay"),
    ] {
        build(flag);
        for run in [inspect(), op()] {
            assert!(!run.status.success(), "{flag}");
            assert!(
                run.stdout.is_empty()
                    || std::str::from_utf8(&run.stdout)
                        .unwrap()
                        .contains(r#""runs":[]"#),
                "{flag}"
            );
            let err = String::from_utf8(run.stderr).unwrap();
            let diagnostic = err.lines().last().unwrap();
            assert!(
                diagnostic.starts_with(r#"{"schema_version":1,"#)
                    && diagnostic.contains(&format!(r#""code":"{code}""#))
                    && diagnostic.contains("model.osdi")
                    && diagnostic.contains(detail)
                    && diagnostic.ends_with(r#""action":"rejected"}"#),
                "{err}"
            );
        }
    }
}

#[cfg(unix)]
#[test]
fn op_info_inspects_v5_outputs_and_orders_warnings_across_workers() {
    let deck = Deck::new(
        "OSDI 0.5 outputs
pre_osdi hooks.osdi
.step param r0 list 1000 2000 4000
.model rm resistor_2 r={r0}
V1 in 0 1
N1 in 0 rm
N2 in 0 rm
.dc V1 list -0.0 0.25 -1",
    );
    let mocks = Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    // Only the second descriptor advertises hooks. Transient steps may call accept.
    deck.write(
        "hooks.c",
        r#"
#define STRIDE 400
#include "mock_compat.c"
static void on_accept(void *i, void *m, OsdiSimInfo *s) {}
__attribute__((constructor)) static void outputs(void) {
    static char *names[] = {"id", "drain_current"};
    params[PARAMS].name = names;
    params[PARAMS].num_alias = 1;
    params[PARAMS].units = "A";
    params[PARAMS].description = "Current, \"signed\"";
    OSDI_DESCRIPTORS[1].jacobian_values = params;
    OSDI_DESCRIPTORS[1].accept = on_accept;
}
"#,
    );
    for (source, flag, library) in [
        ("hooks.c", "-DFLAGS=17", "hooks.osdi"),
        ("hooks.c", "-DTRANSITION", "bad.osdi"),
    ] {
        assert!(Command::new("cc")
            .current_dir(&deck.0)
            .args(["-shared", "-fPIC", "-I"])
            .arg(&mocks)
            .args([source, flag, "-lm", "-o", library])
            .status()
            .unwrap()
            .success());
    }
    let inspect = |lib| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args(["pdk", "inspect", "--json", "--osdi", lib])
            .output()
            .unwrap()
    };
    let report = inspect("hooks.osdi,./hooks.osdi");
    let warnings = report.stderr.clone();
    let rows = output(report);
    assert_eq!(rows.matches("hooks.osdi").count(), 2);
    assert!(
        rows.contains(r#""resistor","0.5",400,1,false,"id","A","Current, \"signed\"""#),
        "{rows}"
    );
    assert!(rows.contains(r#""resistor_2","0.5",400,1,true,"id""#));
    assert!(!rows.contains("drain_current"));
    let warnings = String::from_utf8(warnings).unwrap();
    let (receipt, extensions) = warnings.split_once('\n').unwrap();
    let model = zams_api::clean_canonicalize(&deck.0.join("hooks.osdi")).unwrap();
    assert_eq!(
        receipt,
        format!(
            "OSDI realpath={} SHA-256={}",
            model.display(),
            zams_cli::pdk_install::sha256_file(&model).unwrap()
        )
    );
    assert_eq!(extensions.lines().count(), 2, "{warnings}");
    assert!(extensions
        .lines()
        .next()
        .unwrap()
        .contains(r#""extension":"jacobian_values""#));
    assert!(extensions
        .lines()
        .nth(1)
        .unwrap()
        .contains(r#""extension":"accept""#));

    for format in ["csv", "json"] {
        let run = |threads| deck.formatted("gm-id", &["--op-info", "--threads", threads], format);
        let one = run("1");
        let many = run("20");
        assert_eq!(one.stderr, many.stderr);
        assert!(String::from_utf8_lossy(&one.stderr).starts_with(&warnings));
        assert_eq!(
            String::from_utf8_lossy(&one.stderr)
                .matches("osdi_unsupported_extension")
                .count(),
            2
        );
        let rows = output(one);
        assert_eq!(rows, serial_provenance(&output(many)));
        assert_eq!(
            rows.matches(r#""rm","resistor_2","0.5",400,1"#).count(),
            18,
            "{rows}"
        );
        assert!(rows.contains(r#",-0,"n1""#), "{rows}");
        assert!(rows.contains(",-0.001,"), "{rows}");
    }
    let dc = |threads| deck.run("dc", &["--probe", "v(in)", "--threads", threads]);
    let serial = dc("1");
    let parallel = dc("20");
    assert_eq!(serial.stderr, parallel.stderr);
    assert_eq!(
        String::from_utf8_lossy(&serial.stderr)
            .matches(&warnings)
            .count(),
        1
    );
    assert_eq!(output(serial), output(parallel));

    deck.write("tran.sp", "transient\npre_osdi hooks.osdi\n.step param r0 list 1000 2000\n.model rm resistor_2 r={r0}\nV1 p 0 1\nN1 p 0 rm\n.tran 1n 2n");
    let op = deck.run_netlist("tran.sp", "op", &["--op-info"]);
    assert!(String::from_utf8_lossy(&op.stderr).starts_with(&warnings));
    output(op);
    for tran in [
        deck.run_netlist("tran.sp", "sim", &["--probe", "v(p)"]),
        deck.run_netlist(
            "tran.sp",
            "mc",
            &["--analysis", "tran", "--runs", "2", "--probe", "v(p)"],
        ),
    ] {
        let err = String::from_utf8_lossy(&tran.stderr);
        let ignored: Vec<_> = err
            .lines()
            .filter(|line| line.contains("osdi_unsupported_extension"))
            .collect();
        assert_eq!(ignored, [extensions.lines().next().unwrap()], "{err}");
        output(tran);
    }

    let bad = inspect("hooks.osdi,bad.osdi");
    assert!(!bad.status.success());
    assert!(std::str::from_utf8(&bad.stdout)
        .unwrap()
        .contains(r#""runs":[]"#));
    let err = String::from_utf8(bad.stderr).unwrap();
    assert!(
        err.contains(r#""extension":"transition","action":"rejected""#),
        "{err}"
    );
    assert_eq!(err.matches("osdi_unsupported_extension").count(), 1);
}

#[cfg(unix)]
#[test]
fn check_bin_skips_level_one_in_flat_and_nested_decks() {
    let d = Deck::new("");
    compile_mock_mos(&d.0.join("mos.osdi"));
    let run = |instance: &str| {
        d.run(
            "check-bin",
            &[
                "--axis",
                "l",
                "--length",
                "1u",
                "--width",
                "2u",
                "--step",
                "1p",
                "--instance",
                instance,
                "--bias",
                "d=.2,di=.2,g=1",
            ],
        )
    };
    // The following OSDI instance has no discontinuity. An index shifted
    // by the native MOS would incorrectly pass the boundary check.
    let devices = "Mlocal d g 0 0 native
.if (l<1u)
Mtarget d g 0 0 bin rd=0
.else
Mtarget d g 0 0 bin rd=10
.endif
Mnext d g 0 0 bin rd=0";
    for (prefix, body) in [
        ("", devices.to_owned()),
        (
            "x1.",
            format!(".subckt cell d g\n{devices}\n.ends\nX1 d g cell"),
        ),
    ] {
        d.write(
            "test.sp",
            &format!("probe\npre_osdi mos.osdi\n.model native nmos level=1\n.model bin mos4\n{body}\n.end"),
        );
        for (name, reason) in [("mtarget", "gm"), ("mlocal", "unknown OSDI instance")] {
            let result = run(&format!("{prefix}{name}"));
            let err = String::from_utf8_lossy(&result.stderr);
            assert!(
                !result.status.success() && err.contains(reason),
                "{result:?}"
            );
        }
        assert!(output(run(&format!("{prefix}mnext"))).contains("passed=true"));
    }
}

#[test]
fn qualification_bsim4_hot_drain_junction_width_sweep() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        assert_ne!(
            std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref(),
            Ok("1")
        );
        return;
    }
    let deck = Deck::new(
        "hot junction
.temp 125
.param width=1.75u
.model dut nmos level=54 jss=3e-4
VD d 0 1
VG g 0 1
VB b 0 0
VS s 0 0
M1 d g s b dut w={width} l=1u ad={width*0.3u} as={width*0.3u}
.end",
    );
    let lib = lib.to_str().unwrap();
    assert!(output(deck.run("op", &["--osdi", lib])).contains("\"m1\""));
    let widths = (100..=300)
        .map(|w| format!("{}n", w * 10))
        .collect::<Vec<_>>()
        .join(",");
    let sweep = output(deck.run("op", &["--osdi", lib, "--set", &format!("width={widths}")]));
    assert_eq!(sweep.matches("\"m1\"").count(), 201);
}

#[cfg(unix)]
#[test]
fn check_bin_elaborates_both_cards_and_noiseless_osdi_contributes_zero() {
    let d = Deck::new("");
    compile_mock_mos(&d.0.join("mos.osdi"));
    let args = [
        "--axis",
        "l",
        "--length",
        "1u",
        "--width",
        "2u",
        "--step",
        "1p",
        "--instance",
        "m1",
        "--bias",
        "d=.2,di=.2,g=1",
    ];
    for rd in [0, 10] {
        d.write("test.sp", &format!("probe\npre_osdi mos.osdi\n.model bin mos4\n.if (l<1u)\nM1 d g 0 0 bin rd=0\n.else\nM1 d g 0 0 bin rd={rd}\n.endif"));
        let result = d.run("check-bin", &args);
        if rd == 0 {
            assert!(output(result).contains("passed=true"));
        } else {
            assert!(!result.status.success());
            assert!(
                String::from_utf8_lossy(&result.stderr).contains("gm"),
                "{}",
                String::from_utf8_lossy(&result.stderr)
            );
        }
    }
    d.write("test.sp", "noise\npre_osdi mos.osdi\n.model bin mos4\nM1 d g 0 0 bin rd=0\nVd d 0 .2\nVg g 0 1\n.noise V(d) Vd LIN 1 1k 1k");
    let noise = output(d.run("noise", &[]));
    let psd: Vec<f64> = noise
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|n| n.parse().unwrap())
        .collect();
    assert_eq!(&psd[1..], &[0., 0.]);
}

#[test]
fn spectre_frequency_analyses_match_native_cards() {
    let spectre = Deck::new(
        "simulator lang=spectre
parameters hi=1M
drive (in 0) vsource dc=1 mag=2 phase=90
sense (in p) iprobe
R1 (p out) resistor r=1k
R2 (out 0) resistor r=2k
C1 (out 0) capacitor c=1n
small ac start=1k stop=hi dec=2
deviceNoise (out 0) noise start=1k stop=hi dec=2 iprobe=drive
loop stb probe=sense start=1k stop=hi dec=2",
    );
    let spice = Deck::new(
        "equivalent deck
Vdrive in 0 DC 1 AC 2 90
Vsense in p 0
R1 p out 1k
R2 out 0 2k
C1 out 0 1n
.ac dec 2 1k 1meg
.noise v(out,0) Vdrive dec 2 1k 1meg
.stb Vsense dec 2 1k 1meg",
    );
    for (cmd, args) in [
        ("ac", &["--probe", "v(out)"][..]),
        ("noise", &[]),
        ("stb", &[]),
    ] {
        assert_eq!(output(spectre.run(cmd, args)), output(spice.run(cmd, args)));
    }
    let branch = output(spectre.run("ac", &["--probe", "i(drive)"]));
    assert_eq!(
        branch.replace("i(drive)", "i(vdrive)"),
        output(spice.run("ac", &["--probe", "i(vdrive)"]))
    );
}

#[test]
fn spectre_numbered_mos_family_resolves_in_subcircuit() {
    let src = "simulator lang=spectre
Vd (d 0) vsource dc=0.2
Vg (g 0) vsource dc=1
cell0 (d g) transistor
subckt transistor (dr gate)
  fet (dr gate 0 0) nch w=2u l=1u
  model nch.1 mos1 vto=0.4 kp=100u lmin=0 lmax=3u wmin=0 wmax=2u
  model nch.2 mos1 vto=0.4 kp=300u lmin=0 lmax=3u wmin=2u wmax=4u
ends transistor";
    let current = |src: &str| output(Deck::new(src).run("dc", &["--probe", "i(vd)"]));
    for (width, bin) in [("1u", "nch.1"), ("2u", "nch.2")] {
        let deck = src.replace("w=2u", &format!("w={width}"));
        let expected = current(&deck.replace("nch w=", &format!("{bin} w=")));
        assert_eq!(current(&deck), expected);
        assert_eq!(current(&format!("{deck}\nmodel nch mos1 kp=1m")), expected);
    }
}

#[cfg(unix)]
#[test]
fn spectre_level_one_and_osdi_resolve_local_forward_models() {
    let d = Deck::new(
        "simulator lang=spectre
Vd (d 0) vsource dc=0.2
Vg (g 0) vsource dc=1
cell0 (d g) transistor
subckt transistor (dr gate)
  fet (dr gate 0 0) local w=2um l=1um
  model local mos1 type=n vto=0.4 kp=200u
ends transistor",
    );
    let drain_current = || {
        output(d.run("dc", &["--probe", "i(vd)"]))
            .lines()
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    let current = drain_current();
    assert!(current < -1e-6);
    let base = fs::read_to_string(d.0.join("test.sp")).unwrap();
    let inherited = base.replace("cell0 (d g) transistor", "cell0 (d g) transistor m=3");
    for (src, copies) in [
        (base.replace("l=1um", "l=1um m=3"), 3.),
        (inherited.replace("l=1um", "l=1um m=2"), 6.),
        (inherited, 3.),
    ] {
        d.write("test.sp", &src);
        close(drain_current(), copies * current, 1e-12);
    }
    d.write("test.sp", &base.replace("l=1um", "l=1um m=2 $mfactor=4"));
    let duplicate = d.run("dc", &["--probe", "i(vd)"]);
    assert!(!duplicate.status.success());
    assert!(
        String::from_utf8_lossy(&duplicate.stderr).contains("duplicate MOS1 instance multiplier")
    );
    let lib = d.0.join("device.osdi");
    compile_mock_mos(&lib);
    d.write(
        "test.sp",
        "simulator lang=spectre
parameters rd0=10
Vd (d 0) vsource dc=0.2
Vg (g 0) vsource dc=1
cell0 (d g) transistor
include \"mos.scs\" section=tt",
    );
    d.write(
        "mos.scs",
        "section tt
subckt transistor (dr gate)
  fet (dr gate 0 0) local rd=rd0
  model local mos4
ends transistor
endsection tt",
    );
    let result = output(d.run(
        "op",
        &["--osdi", lib.to_str().unwrap(), "--instance", "cell0.fet"],
    ));
    assert!(result.contains("\"cell0.fet\""), "{result}");
    let golden = Deck::new(
        "native reference
Vd d 0 0.2
Vg g 0 1
.model local mos4
M1 d g 0 0 local rd=10",
    );
    assert_eq!(
        result.replace("cell0.fet", "m1"),
        output(golden.run("op", &["--osdi", lib.to_str().unwrap()]))
    );
}

#[test]
fn alter_temperature_reaches_guards_with_deferred_parameters() {
    let deck = Deck::new(
        "temperature cases
.temp 27
.if temper > 60
.param unused=1
V1 out 0 1
.else
V1 out 0 0
.endif
.alter hot
.temp 85",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "alter,v(out)\n0,0\n1,1\n"
    );
}

#[test]
fn temperature_sync_param_and_step_match_resistor_and_diode_at_explicit_temp() {
    let run = |binding: &str, probe, threads| {
        let deck = Deck::new(&format!(
            "temperature binding
{binding}
Ir 0 r 1m
R1 r 0 1k tc1=.01
Id 0 d 1m
D1 d 0 dm
.model dm D(is=1e-14)"
        ));
        output(deck.run("dc", &["--probe", probe, "--threads", threads]))
    };
    for probe in ["v(r)", "v(d)"] {
        let hot = run(".temp 85", probe, "1");
        let sweep = run(".temp 27 85", probe, "1").replacen("temp,", "temper,", 1);
        for threads in ["1", "20"] {
            assert_eq!(run(".param temper=85", probe, threads), hot);
            assert_eq!(run(".param temper=85\n.temp {temper}", probe, threads), hot);
            assert_eq!(
                run(
                    ".param temper=85\n.if 1\n.options temp={temper}\n.endif",
                    probe,
                    threads
                ),
                hot
            );
            assert_eq!(run(".step param temper list 27 85", probe, threads), sweep);
        }
        let declared = run(".temp 77", probe, "1");
        let implicit = run(".temp 27", probe, "1");
        for cards in [
            ".options temp=55\n.temp {temper}",
            ".temp 55\n.temp {temper}",
            ".options temp=55\n.options temp={temper}",
        ] {
            let selected = format!(".if 1\n{cards}\n.endif");
            for threads in ["1", "4"] {
                for binding in [
                    format!(".param temper=77\n{selected}"),
                    format!(".if 1\n.param temper=77\n{cards}\n.endif"),
                ] {
                    assert_eq!(run(&binding, probe, threads), declared, "{binding}");
                }
                assert_eq!(run(&selected, probe, threads), implicit, "{cards}");
            }
        }
    }
}

#[test]
fn sibling_temperatures_bind_expressions_and_devices() {
    let circuit = "* sibling temperatures
.options temp=125
.subckt cell a b tj=27
.options temp={tj}
I1 0 a 1m
R1 a 0 {1k*(1+.01*(temper-27))}
I2 0 b 1m
R2 b 0 1k tc1=.01
.ends
X1 a1 b1 cell tj=50
X2 a2 b2 cell tj=77
.op";
    for card in [".options temp={tj}", ".temp {tj}"] {
        let deck = Deck::new(&circuit.replace(".options temp={tj}", card));
        let run = |threads| {
            output(deck.run(
                "dc",
                &["--probe", "v(a1),v(b1),v(a2),v(b2)", "--threads", threads],
            ))
        };
        let csv = run("1");
        assert_eq!(csv, "v(a1),v(b1),v(a2),v(b2)\n1.23,1.23,1.5,1.5\n");
        assert_eq!(csv, run("4"));
    }
}

#[test]
fn specialized_temperature_follows_the_caller_into_a_root_level_cell() {
    let deck = Deck::new(
        "* caller overrides root temperature
.options temp=125
.subckt leaf a b
V1 a 0 {temper}
I1 0 b 1m
R1 b 0 1k tc1=.01
.ends
.subckt cell a b tj=27
.options temp={tj}
Xleaf a b leaf
.ends
X1 a1 b1 cell tj=50
X2 a2 b2 cell tj=77
Rx z 0 1k dtemp=0
.op",
    );
    for threads in ["1", "4"] {
        assert_eq!(
            output(deck.run(
                "dc",
                &["--probe", "v(a1),v(b1),v(a2),v(b2)", "--threads", threads]
            )),
            "v(a1),v(b1),v(a2),v(b2)\n50,1.23,77,1.5\n"
        );
    }
}

#[test]
fn sibling_temperatures_match_explicit_bsim4_device_settings() {
    let circuit = "* sibling built-in BSIM4 temperatures
.options temp=125
.model nm nmos level=54 vth0=.5 k1=.53 k2=-.0186
.subckt cell b tj=27
.options temp={tj}
V1 b 0 1
M1 b b 0 0 nm l=160n w=1.1u
.ends
X1 b1 cell tj=50
X2 b2 cell tj=77
Rx z 0 1k dtemp=0
.op";
    let run = |text, threads| {
        output(Deck::new(text).run(
            "dc",
            &["--probe", "i(x1.v1),i(x2.v1)", "--threads", threads],
        ))
    };
    let explicit = circuit
        .replace(".options temp={tj}\n", "")
        .replace("w=1.1u", "w=1.1u temp={tj}");
    let expected = run(&explicit, "1");
    let (a, b) = expected.lines().nth(1).unwrap().split_once(',').unwrap();
    assert_ne!(a, b);
    for threads in ["1", "4"] {
        assert_eq!(run(circuit, threads), expected);
    }
}

#[test]
fn sibling_temperatures_match_native_semiconductor_stamps() -> zams_solve::Result<()> {
    use zams_solve::{linear::Backend, parse_netlist};

    for root in [".options temp=125", ""] {
        let circuit = format!(
            "* sibling temperatures
{root}
.model dm D(is=1e-14)
.model nm nmos level=1 vto=0.4 kp=100u
.subckt cell a b tj=27
.options temp={{tj}}
I1 0 a 1m
D1 a 0 dm
I2 0 b 100u
M1 b b 0 0 nm l=1u w=10u
.ends
X1 a1 b1 cell tj=50
X2 a2 b2 cell tj=77
I0 0 a0 1m
D0 a0 0 dm
Rx z 0 1k dtemp=0
.op"
        );
        // The native hierarchy stamps the original deck. DTEMP on Rx
        // forces the CLI to specialize the same deck before reading it back.
        let native = parse_netlist(&circuit)?;
        let x = native.dc(0., &Backend::Auto)?;
        let expected =
            ["a0", "a1", "a2", "b1", "b2"].map(|name| x[native.node(name).unwrap().0].to_bits());
        assert_ne!(expected[0], expected[1]);
        assert_ne!(expected[0], expected[2]);
        assert_ne!(expected[1], expected[2]);
        assert_ne!(expected[3], expected[4]);

        let deck = Deck::new(&circuit);
        for threads in ["1", "4"] {
            let csv = output(deck.run(
                "dc",
                &[
                    "--probe",
                    "v(a0),v(a1),v(a2),v(b1),v(b2)",
                    "--threads",
                    threads,
                ],
            ));
            let actual: Vec<_> = csv
                .lines()
                .nth(1)
                .unwrap()
                .split(',')
                .map(|v| v.parse::<f64>().unwrap().to_bits())
                .collect();
            assert_eq!(actual, expected, "{root}, threads={threads}: {csv}");
        }
    }
    Ok(())
}

#[test]
fn inherited_temperature_and_device_overrides_reach_bjts_and_jfets() {
    let run = |q, j| {
        let deck = Deck::new(&format!(
            "* device offsets follow the caller even across a local parameter
.options temp=125
.model qm npn(is=1f bf=79)
.model jm njf(beta=1m vto=-2 tcv=2m)
.subckt leaf c d
.param temper=12
I1 0 c 1m
Q1 c c 0 qm {q}
I2 0 d 1m
J1 d 0 0 jm {j}
.ends
.subckt cell c d tj=27
.options temp={{tj}}
Xleaf c d leaf
.ends
X1 c d cell tj=50
.op"
        ));
        output(deck.run("dc", &["--probe", "v(c),v(d)"]))
    };
    let expected = run("temp=57", "temp=45");
    assert_eq!(run("dtemp=7", "dtemp=-5"), expected);
    assert_eq!(run("temp=57 dtemp=1", "temp=45 dtemp=1"), expected);
    assert_eq!(run("", ""), run("temp=50", "temp=50"));
}

#[test]
fn stepped_temper_precedes_a_root_temperature_in_specialized_decks() {
    let circuit = "temperature sweep
.temp 55
.step param temper list 27 125
V1 a 0 {temper}
I1 0 b 1m
R1 b 0 1k tc1=.01
Rx z 0 1k dtemp=0
.op";
    // A guarded card also exercises the preliminary temperature pass.
    for text in [
        circuit,
        &circuit.replace(".temp 55", ".if 1\n.temp 55\n.endif"),
    ] {
        let deck = Deck::new(text);
        for threads in ["1", "4"] {
            assert_eq!(
                output(deck.run("dc", &["--probe", "v(a),v(b)", "--threads", threads])),
                "temper,v(a),v(b)\n27,27,1\n125,125,1.98\n"
            );
        }
    }
}

#[test]
fn stepped_temper_precedes_a_lone_subcircuit_temperature() {
    let circuit = "temperature sweep
.step param temper list 27 77
.subckt cell a
.temp 55
V1 a 0 {temper}
.ends
X1 a cell
V2 b 0 {temper}
I1 0 c 1m
R1 c 0 1k tc1=.01
Rx z 0 1k dtemp=0
.op";
    let run = |text| output(Deck::new(text).run("dc", &["--probe", "v(a),v(b),v(c)"]));
    assert_eq!(
        run(circuit),
        "temper,v(a),v(b),v(c)\n27,55,27,1\n77,55,77,1.5\n"
    );
    let guarded = circuit.replace(
        ".step param temper list 27 77",
        ".if 1\n.param temper=77\n.endif",
    );
    assert_eq!(run(&guarded), "v(a),v(b),v(c)\n55,77,1.5\n");
    assert_eq!(
        run(&guarded.replace(".if 1", ".if 0")),
        "v(a),v(b),v(c)\n55,55,1.28\n"
    );
}

#[test]
fn scoped_resistor_temperature_noise_matches_native_and_specialized_stamps() {
    let circuit = "simulator lang=spectre
setup options temp=125
subckt cell (a b) tj=27
simulator lang=spice
.options temp={tj}
R1 a b 1k tc1=.01
simulator lang=spectre
ends
dut (in out) cell tj=77
simulator lang=spice
Vin in 0 dc 0 ac 1
.noise v(out) Vin lin 1 1k 1k";
    let run = |text, threads| output(Deck::new(text).run("noise", &["--threads", threads]));
    let native = run(circuit, "1");
    let psd: f64 = native
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    // Open-circuit Johnson noise is 4 k T R at the local 77 C and 1.5 kohm.
    close(
        psd / (4. * 1.380649e-23 * (77. + 273.15) * 1500.),
        1.,
        1e-14,
    );
    // A positional R goes to the native builder. R= is stamped by the CLI.
    let specialized = circuit.replace("1k tc1", "R=1k dtemp=0 tc1");
    let explicit = circuit
        .replace("1k tc1", "R=1k temp=77 tc1")
        .replace("tj=77", "tj=50");
    for text in [circuit, &specialized, &explicit] {
        for threads in ["1", "4"] {
            assert_eq!(run(text, threads), native, "{text}");
        }
    }
}

#[test]
fn guarded_temperature_card_is_not_a_global_parameter_collision() {
    let deck = Deck::new(
        "local temperature
.options parhier=global temp=125
.subckt cell a tj=27
.if 1
.options temp={tj}
.endif
V1 a 0 {temper}
.ends
X1 a cell tj=50
.op",
    );
    assert_eq!(output(deck.run("dc", &["--probe", "v(a)"])), "v(a)\n50\n");
}

#[test]
fn root_temperature_precedes_replayed_include_options() {
    // The guard selects a grid operand before device elaboration. A later
    // scalar .temp already has priority during this first selection.
    for (before, after) in [(".temp 77", ""), ("", ".temp 77")] {
        let deck = Deck::new(&format!(
            "temperature precedence
{before}
.if 1
.include nested.inc
.endif
.if temper == 77
.param picked=1
.else
.param picked=0
.endif
{after}
.step param x list {{picked}}
V1 out 0 {{temper*x}}
.op"
        ));
        deck.write("nested.inc", ".if 1\n.include hot.inc\n.endif");
        deck.write("hot.inc", ".options temp=125");
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(out)"])),
            "x,v(out)\n1,77\n"
        );
    }
}

#[test]
fn subcircuit_direct_temper_inherits_the_enclosing_temperature() {
    let circuit = "inherited temperature
.temp 125
.subckt cell a
.if 1
.options temp={temper}
.endif
R1 a 0 {1k*(1+.01*(temper-27))}
.ends
X1 a cell
I1 0 a 1m
.op";
    let run = |src: &str| {
        let result = Deck::new(src).run("dc", &["--probe", "v(a)"]);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(!stderr.contains("parameter temper collides"), "{stderr}");
        output(result)
    };
    let prior = circuit.replace(".if 1", ".options temp=55\n.if 1");
    let declared = circuit.replace(".temp 125", ".param temper=125");
    for src in [circuit, &prior, &declared] {
        assert_eq!(run(src), "v(a)\n1.98\n");
    }
    let stepped = circuit.replace(".temp 125", ".step param temper list 27 77 125");
    assert_eq!(run(&stepped), "temper,v(a)\n27,1\n77,1.5\n125,1.98\n");
}

#[test]
fn local_temper_does_not_set_resistor_operating_temperature() {
    let deck = Deck::new(
        "resistor temperature
.temp 85
X1 a cell
.subckt cell a
.param temper=27
R1 a 0 1k tc1=.01
.ends
I1 0 a 1m",
    );
    let csv = output(deck.run("dc", &["--probe", "v(a)"]));
    close(csv.lines().nth(1).unwrap().parse().unwrap(), 1.58, 1e-12);
}

#[test]
fn spice_header_alter_edits_only_the_selected_point_and_stops_at_end() {
    // The replacement omits bias, so it uses the cell default only at pick=1.
    let deck = Deck::new(
        "\u{feff}* header comment
simulator lang = spice
.step param pick list 0 1
.subckt cell p gain=1 bias=0
V1 p 0 {gain+bias}
.ends
X1 out cell gain=2 bias=10
.AlTeR conditional edit
.if pick
x1 out CELL GAIN=5
.endif
.alter
.end
simulator lang=spectre
.alter unreachable",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "alter,pick,v(out)\n0,0,12\n0,1,12\n1,0,12\n1,1,5\n2,0,12\n2,1,12\n"
    );
}

#[test]
fn spice_header_alter_before_a_language_switch_reports_the_physical_line() {
    let deck = Deck::new(
        "* header comment\r\nsimulator lang=spice\r\nV1 out 0 1\r\n.AlTeR edit\r\nsimulator lang=spectre\r\n",
    );
    let run = deck.run("dc", &["--probe", "v(out)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
    assert!(
        err.contains("test.sp:4: unsupported .alter in a Spectre deck, use alter or altergroup"),
        "{err}"
    );
}

#[test]
fn alter_reports_the_first_invalid_instance_edit_across_workers() {
    let deck = Deck::new(
        "ordered edits
.step param drive list 3 2 1
.subckt cell p gain=1
V1 p 0 {drive*gain}
.ends
X1 out cell
.alter
.alter first
.if drive==2
X1 out cell gaim=3
.endif
.alter later
X1 out cell other=4",
    );
    let mut diagnostics = Vec::new();
    for threads in ["1", "4"] {
        let run = deck.run("dc", &["--probe", "v(out)", "--threads", threads]);
        assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
        let err = String::from_utf8(run.stderr).unwrap();
        assert!(
            err.contains("test.sp:10: .alter: unknown parameter gaim on cell (instance x1)"),
            "{err}"
        );
        assert!(!err.contains("parameter other"), "{err}");
        diagnostics.push(err);
    }
    assert_eq!(diagnostics[0], diagnostics[1]);
}

#[test]
fn alter_parameters_survive_deferred_base_declarations() {
    let deck = Deck::new(
        "alter guarded parameters
.if 1
.param bias=1
.endif
.param gain=2
.if gain==3
.param extra=10
.else
.param extra=0
.endif
V1 out 0 {gain*bias+extra}
.alter change both
.param bias=4 gain=3
.alter change one
.param gain=5",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "alter,v(out)\n0,2\n1,22\n2,5\n"
    );
}

#[test]
fn alter_nodeset_overrides_only_the_selected_latch_node() {
    let deck = Deck::new(
        "Two latch states
Vd d 0 1.8
.model n nmos(level=1 vto=0.5 kp=100u lambda=0.05)
.model p pmos(level=1 vto=-0.5 kp=40u lambda=0.05)
Mn1 q  qb 0 0 n w=2u l=1u
Mp1 q  qb d d p w=5u l=1u
Mn2 qb q  0 0 n w=2u l=1u
Mp2 qb q  d d p w=5u l=1u
.nodeset v(q)=0 v(d)=1.8
.alter high
.NodeSet v(Q)=1.8
.alter base",
    );
    let csv = output(deck.run("dc", &["--probe", "v(q)"]));
    let values = csv
        .lines()
        .skip(1)
        .map(|row| row.split_once(',').unwrap().1.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(values.len(), 3);
    for (value, expected) in values.into_iter().zip([0., 1.8, 0.]) {
        close(value, expected, 1e-6);
    }
    deck.write(
        "test.sp",
        "Conflict\nR1 q 0 1k\n.nodeset v(q)=0\n.alter\n.nodeset v(q)=1\n.nodeset v(q)=2",
    );
    let run = deck.run("dc", &["--probe", "v(q)"]);
    assert_eq!(run.status.code(), Some(3));
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        err.contains("conflicting .nodeset values for V(q): 1 and 2"),
        "{err}"
    );
}

#[test]
fn issue_1464_end_only_terminates_the_root_deck() {
    let deck = Deck::new(
        "concatenated libraries
V1 a 0 1
R1 a b 1k
.include all.inc
.tran 1n 5n
.end
Rignored b 0 1k",
    );
    deck.write(
        "all.inc",
        "* vendor A\n.param rload=1k\n.END\n* vendor B\nC9 b 0 1p\nR3 b 0 {rload}\n.end",
    );
    let rows = deterministic_rows(&deck, "sim", "v(b)");
    assert!(!rows.is_empty());
    for row in rows {
        close(row[1], 0.5, 1e-12);
    }
}

#[test]
fn alter_step_uses_only_selected_includes_and_locates_nested_directives() {
    let deck = Deck::new(
        "selected step
.param mode=0
.if mode
.include changed.inc
.else
.param n=1
.endif
.step param gain {n} {n+1} 1
V1 out 0 {gain}
.alter changed
.param mode=1
.alter restored",
    );
    deck.write("changed.inc", ".param n=4");
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "alter,gain,v(out)\n0,1,1\n0,2,2\n1,4,4\n1,5,5\n2,1,1\n2,2,2\n"
    );
    for cmd in [".step", ".alter"] {
        deck.write("changed.inc", &format!(".param n=4\n{cmd} unexpected"));
        let run = deck.run("dc", &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty(), "{err}");
        assert!(
            err.contains(&format!("changed.inc:2: {cmd} requires the top level")),
            "{err}"
        );
    }
}

#[test]
fn alter_rebuilds_independent_cases_and_retains_the_base_sweep() {
    let d = Deck::new(
        "altered divider
.param r=1k
.step param drive list 1 2
Vin in 0 {drive}
Xcell in out filter
.subckt filter a b
Rtop a b {r}
.ends
Rload out 0 1k
.tran 1n 1n
.alter change parameter
.param r=3k
.alter change load and topology
Rload out 0 2k
Rparallel out 0 2k",
    );
    let result = output(d.run("sim", &["--probe", "v(out)"]));
    let mut rows = result.lines();
    assert_eq!(rows.next(), Some("alter,drive,time_s,v(out)"));
    for (i, expected) in [0.5, 1., 0.25, 0.5, 0.5, 1.].into_iter().enumerate() {
        let row: Vec<f64> = rows
            .next()
            .unwrap()
            .split(',')
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(row[..2], [(i / 2) as f64, (i % 2 + 1) as f64]);
        close(row[3], expected, 1e-10);
    }
    assert_eq!(rows.next(), None);
}

#[test]
fn acmatch_psrr_accepts_file_backed_supply() {
    let src = "Supply rejection
Vdd dd 0 PWL FILE=rail.dat
Vin in 0 0
R1 in out {agauss(1000,1,1)}
R2 out dd 2k
.ac lin 1 1k 1k
.end";
    let deck = Deck::new(src);
    deck.write("rail.dat", "0 1\n1e-6 1.2\n");
    let args = ["--probe", "v(out)", "--psrr", "Vdd,Vin"];
    let file = output(deck.run("acmatch", &args));
    deck.write(
        "test.sp",
        &src.replace("PWL FILE=rail.dat", "PWL(0 1 1u 1.2)"),
    );
    assert_eq!(file, output(deck.run("acmatch", &args)));
    assert!(file.contains(",0.5,0,"), "{file}");
}

#[test]
fn issue_2038_file_pwl_keeps_its_series_and_shunt_elements() {
    let probe = ["--probe", "v(a),i(v1)"];
    for (options, bias) in [
        ("Rser=1k", "1,-0.001"),
        ("Rpar=1k", "2,-0.004"),
        ("Rser=1k Cpar=1n", "1,-0.001"),
    ] {
        let text = format!(
            "file source\nV1 a 0 PWL FILE=\"w.txt\" {options}\nRL a 0 1k\n.op\n.tran 1u 2u"
        );
        let deck = Deck::new(&text);
        deck.write("w.txt", "0 2\n1u 4\n");
        let dc = output(deck.run_exact("dc", &probe));
        assert_eq!(dc, format!("v(a),i(v1)\n{bias}\n"));
        let wave = output(deck.run_exact("sim", &probe));
        deck.write("test.sp", &text.replace("FILE=\"w.txt\"", "(0 2 1u 4)"));
        assert_eq!(wave, output(deck.run_exact("sim", &probe)));
    }
}

#[test]
fn file_waveforms_keep_independent_dc_ac_and_transient_values() {
    for (volts, amps) in [
        ("DC {bias} PWL FILE=\"v.txt\" AC 3", "4 PWL FILE=\"i.txt\""),
        ("2 AC 3 PWL(FILE=\"v.txt\")", "dc 4 PWL FILE=\"i.txt\""),
        (
            "DC={bias} AC=3 PWL FILE=\"v.txt\"",
            "PWL(FILE=\"i.txt\") DC=4",
        ),
        ("PWL(FILE=\"v.txt\") AC=3 DC=2", "DC=4 PWL FILE=\"i.txt\""),
    ] {
        let deck = Deck::new(&format!("sources\n.param bias=2\nV1 in 0 {volts}\nI1 0 out {amps}\nR1 out 0 1\n.tran 1n 2n\n.ac lin 1 10 10"));
        deck.write("v.txt", "0 0\n2n 1\n");
        deck.write("i.txt", "0 1\n2n 3\n");
        for (probe, value) in [("v(in)", 2), ("v(out)", 4)] {
            assert_eq!(
                output(deck.run("dc", &["--probe", probe])),
                format!("{probe}\n{value}\n")
            );
        }
        let ac = output(deck.run("ac", &["--probe", "v(in)"]));
        assert!(ac.ends_with("10,3,0,3,0\n"), "{ac}");
        let reference = Deck::new(
            "inline\nV1 in 0 PWL(0 0 2n 1)\nI1 0 out PWL(0 1 2n 3)\nR1 out 0 1\n.tran 1n 2n",
        );
        let probes = ["--probe", "v(in),v(out)"];
        assert_eq!(
            output(deck.run("sim", &probes)),
            output(reference.run("sim", &probes))
        );
    }
}

#[test]
fn file_waveform_with_ac_only_uses_first_sample_for_bias() {
    let deck =
        Deck::new("AC drive\nI1 0 out AC=2 90 PWL FILE='i.txt'\nR1 out 0 1\n.ac lin 1 10 10");
    deck.write("i.txt", "0 0.8\n1m 1.2\n");
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "v(out)\n0.8\n"
    );
    let ac = output(deck.run("ac", &["--probe", "v(out)"]));
    assert!(ac.ends_with(",2,90\n"), "{ac}");
}

#[test]
fn issue_2096_repeating_pwl_keeps_the_ramp_at_a_rounded_stop() {
    for (window, method) in [
        ("0.5u 51u", "trap"),
        ("2u 51u", "gear"),
        ("0.5u 52u", "trap"),
    ] {
        let deck = Deck::new(&format!(
            "sawtooth
Va a 0 PWL(0 0 1u 0 11u 1) r=1u
R1 a 0 1k
.tran {window}
.meas tran last avg v(a) from=41u to=51u
.meas tran peak max v(a) from=50u to=51u
.meas tran q integ i(Va) from=41u to=51u
.end"
        ));
        let report = json::parse(&output(deck.run("sim", &["--method", method, "--json"])));
        let m = &report["runs"].array()[0]["measurements"];
        close(m["last"].number(), 0.5, 1e-12);
        close(m["peak"].number(), 1., 1e-12);
        close(m["q"].number(), -5e-9, 1e-20);
    }
}

#[test]
fn issue_2096_rounded_pwl_stop_keeps_the_incoming_derivative() {
    // Sample C*dV/dt on a 1 nF load. The final segment falls at 0.2 V/us,
    // whereas the next rises at 0.4 V/us. Vb ends its own ramp at the stop.
    let deck = Deck::new(
        "different slopes at a wrap
Va a 0 PWL(0 0 1u 0 6u 2 11u 1) r=1u
Ca a 0 Q='1n*x'
Bq q 0 V={1u*ddt(v(a)*v(a))}
Rq q 0 1k
Vb b 0 PWL(0 0 50u 0 51u 1 54u 1)
Bd d 0 V={1u*ddt(v(b))}
Rd d 0 1k
.tran 0.5u 51u
.save v(a) i(Va) v(q) v(d)
.end",
    );
    let csv = output(deck.run("sim", &[]));
    let row: Vec<f64> = csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(row[0], 51e-6);
    assert_eq!(row[1], 1.);
    close(row[2], 2e-4, 1e-15);
    close(row[3], -0.4, 1e-12);
    assert_eq!(row[4], 0.);
}

#[test]
fn issue_2096_pwl_and_pulse_publish_different_limits_at_the_same_stop() {
    let deck = Deck::new(
        "synchronous ramps
Va a 0 PWL(0 0 1u 0 11u 1) r=1u
Vb b 0 PULSE(0 1 1u 10u 1u 0 10u)
Ra a 0 1k
Rb b 0 1k
.tran 0.5u 51u
.meas tran last avg v(a) from=41u to=51u
.meas tran saw find v(a) at=51u
.meas tran pulse find v(b) at=51u
.end",
    );
    for method in ["trap", "be"] {
        for threads in ["1", "4"] {
            let report = json::parse(&output(
                deck.run("sim", &["--method", method, "--threads", threads, "--json"]),
            ));
            let m = &report["runs"].array()[0]["measurements"];
            close(m["last"].number(), 0.5, 1e-12);
            assert_eq!(m["saw"].number(), 1.);
            assert_eq!(m["pulse"].number(), 0.);
        }
    }
}

#[test]
fn issue_2099_pulse_filling_a_period_has_one_continuous_corner() {
    // The active duration rounds below PER in the series circuit and above
    // PER on the directly driven capacitor. Neither triangle has a reset.
    let rc = Deck::new(
        "series RC
V1 a 0 PULSE(0 1 0 0.49n 0.26n 0 0.75n)
C1 a b 10p
R1 b 0 50
.tran 0.015n 3.75n
.meas tran imax max i(V1)
.meas tran vbmin min v(b)
.end",
    );
    let report = batch_report(&rc, &[]);
    let m = &report["runs"].array()[0]["measurements"];
    close(m["imax"].number(), -m["vbmin"].number() / 50., 1e-12);
    close(m["imax"].number(), 10.313e-3, 2e-6);

    let cap = Deck::new(
        "capacitor
V1 a 0 PULSE(0 1 0 64n 61n 0 125n)
C1 a 0 10p
.tran 2.5n 2500n
.meas tran imax max i(V1)
.meas tran imin min i(V1)
.end",
    );
    let report = batch_report(&cap, &[]);
    let m = &report["runs"].array()[0]["measurements"];
    close(m["imax"].number(), 10e-12 / 61e-9, 1e-12);
    close(m["imin"].number(), -10e-12 / 64e-9, 1e-12);
}

#[test]
fn repeating_pwl_matches_explicit_transient_and_reports_invalid_repeat_at_origin() {
    let deck = Deck::new("delayed triangle\n.include drive.inc\nR1 x 0 1\n.tran 0.25 9");
    let simulate = || deck.run("sim", &["--probe", "v(x)"]);
    deck.write(
        "drive.inc",
        "V1 x 0 PWL(1 0 2 1 3 0 4 1 5 0 6 1 7 0 8 1 9 0)",
    );
    let reference = output(simulate());
    deck.write("drive.inc", "V1 x 0 PWL(0 0 1 1 2 0) R=0 TD=1");
    assert_eq!(output(simulate()), reference);
    deck.write("drive.inc", "V1 x 0 PWL(0 0 1 1 2 0) R=2 TD=1");
    let run = simulate();
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(!run.status.success() && run.stdout.is_empty(), "{err}");
    for field in ["drive.inc:1", "v1", "PWL", "before the last point"] {
        assert!(err.contains(field), "{err}");
    }
}

#[test]
fn stepped_pwl_file_current_sets_bias_for_each_nested_dc_sweep() {
    // #471: the first file sample (0.5 mA) is deliberately absent from the grid.
    let deck = Deck::new(
        "DC sweep
Vin in 0 2
Iload out 0 PWL FILE=\"bias.txt\"
R1 in out 1k
R2 out 0 1k
.step Iload list 0 1m 2m
.dc Vin 1 2 1",
    );
    deck.write("bias.txt", "0 0.0005\n1e-6 0.001\n");
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "iload,source_value,v(out)\n0,1,0.5\n0,2,1\n0.001,1,0\n0.001,2,0.5\n0.002,1,-0.5\n0.002,2,0\n"
    );
}

#[test]
fn file_source_dc_selection_respects_steps_and_mixed_language_cards() {
    let deck = Deck::new("sweep\nV1 in 0 DC 2 PWL FILE=\"v.txt\"\n.step V1 list 3 4");
    deck.write("v.txt", "0 0\n2n 1\n");
    let probe = ["--probe", "v(in)"];
    assert_eq!(output(deck.run("dc", &probe)), "v1,v(in)\n3,3\n4,4\n");
    deck.write(
        "test.sp",
        "simulator lang=spectre
r (in 0) resistor r=1k
simulator lang=spice
V1 in 0 DC 2 PWL FILE=\"v.txt\" AC 3
.tran 1n 2n",
    );
    assert_eq!(output(deck.run("dc", &probe)), "v(in)\n2\n");
    let reference = Deck::new("inline\nR1 in 0 1k\nV1 in 0 PWL(0 0 2n 1)\n.tran 1n 2n");
    assert_eq!(
        output(deck.run("sim", &probe)),
        output(reference.run("sim", &probe))
    );
}

#[test]
fn file_waveforms_follow_includes_and_protect_the_input() {
    let d = Deck::new("wave\n.include \"files/cell.inc\"\nX1 out cell\n.tran 0.5n 2n");
    fs::create_dir(d.0.join("files")).unwrap();
    let data = "# time and amplitude\n0, 1\n0, 0\n1n, 2 // peak\n2n, 0\n";
    d.write("files/Wave DATA.txt", data);
    d.write(
        "files/cell.inc",
        ".subckt cell out\nVwav out 0 PWL(FILE=\"Wave DATA.txt\") AC 3\n.ends",
    );
    let spice = output(d.run("sim", &["--probe", "v(out)"]));
    let samples: Vec<f64> = spice
        .lines()
        .skip(1)
        .map(|row| row.split(',').nth(1).unwrap().parse().unwrap())
        .collect();
    for (a, b) in samples.iter().zip([1., 2., 1., 0.]) {
        close(*a, b, 1e-7);
    }
    assert_eq!(samples.len(), 4);
    d.write("test.sp","simulator lang=spectre\ninclude \"files/cell.scs\"\ninst (out) cell\nrun tran step=0.5n stop=2n");
    d.write(
        "files/cell.scs",
        "subckt cell (out)\nwave (out 0) vsource type=pwl file=\"Wave DATA.txt\" mag=3\nends cell",
    );
    assert_eq!(spice, output(d.run("sim", &["--probe", "v(out)"])));
    assert!(output(d.run("ac", &["--probe", "v(out)", "--start", "1"])).contains(",3,0,3,0"));
    let collide = d.run(
        "sim",
        &["--probe", "v(out)", "--wave-out", "files/Wave DATA.txt"],
    );
    assert!(!collide.status.success());
    assert_eq!(
        fs::read_to_string(d.0.join("files/Wave DATA.txt")).unwrap(),
        data
    );
    for bad in ["1n NaN", "-1n 1", "2n 1 2"] {
        d.write("files/Wave DATA.txt", &format!("0 0\n{bad}"));
        let run = d.run("sim", &["--probe", "v(out)"]);
        assert!(
            !run.status.success()
                && String::from_utf8_lossy(&run.stderr).contains("Wave DATA.txt:2:")
        );
    }
}

#[test]
fn spectre_sweep_spacing_preserves_steps_and_explicit_frequencies() {
    let d = Deck::new("");
    for (card, grid) in [
        ("start=1k stop=3k lin=2", vec![1000., 2000., 3000.]),
        ("start=lo stop=100k log=2", vec![1000., 10000., 100000.]),
        ("values=[3k lo 2k]", vec![1000., 2000., 3000.]),
        (
            "start=1k stop=3.1k step=lo values=[1.5k 2k]",
            vec![1000., 1500., 2000., 3000.],
        ),
        ("freq=lo", vec![1000.]),
    ] {
        d.write("test.sp",&format!("simulator lang=spectre\nparameters lo=1k\nVtest(in 0) vsource mag=1\nscan ac {card} annotate=status"));
        let csv = output(d.run("ac", &["--probe", "v(in)"]));
        let rows: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|s| s.split(',').next().unwrap().parse().unwrap())
            .collect();
        assert_eq!(rows.len(), grid.len());
        for (freq, expected) in rows.into_iter().zip(grid) {
            close(freq, expected, 1e-9);
        }
    }
}

#[test]
fn large_file_current_source_matches_inline_and_is_rebuilt_for_alter() {
    use std::fmt::Write;
    let d=Deck::new("sampled current\nIwave 0 out PWL FILE='samples.csv'\nRload out 0 1k\n.tran 0.5n 1n\n.alter load\nRload out 0 2k");
    let mut points = String::new();
    for i in 0..100_000 {
        writeln!(points, "{i}e-9,{i}e-3").unwrap();
    }
    d.write("samples.csv", &points);
    let csv = output(d.run("sim", &["--probe", "v(out)"]));
    let reference=Deck::new("inline reference\nIwave 0 out PWL(0 0 1n 1m)\nRload out 0 1k\n.tran 0.5n 1n\n.alter load\nRload out 0 2k");
    assert_eq!(csv, output(reference.run("sim", &["--probe", "v(out)"])));
}

#[cfg(unix)]
fn compile_resistor(d: &Deck) {
    compile_resistor_with(d, &[]);
}

#[cfg(unix)]
fn compile_resistor_with(d: &Deck, flags: &[&str]) {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC", "-O2"])
        .args(flags)
        .arg(source)
        .args(["-lm", "-o"])
        .arg(d.0.join("fixture.osdi"))
        .status()
        .unwrap()
        .success());
}

fn deterministic_dc(deck: &Deck, file: &str, probe: &str) -> String {
    let run = |threads: &str| {
        output(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&deck.0)
                .env("RAYON_NUM_THREADS", threads)
                .args(["dc", "--netlist", file])
                .args(["--probe", probe, "--threads", threads])
                .output()
                .unwrap(),
        )
    };
    let csv = run("1");
    assert_eq!(csv, run("4"));
    csv
}

#[cfg(unix)]
#[test]
fn n_card_string_overrides_are_case_sensitive_and_instance_local() {
    let deck = Deck::new("");
    compile_resistor_with(&deck, &["-DINSTANCE_LABEL_PROBE"]);
    for (scale, label) in [
        ("1", r#""Y""#),
        ("{max(1,1)}", "Y"),
        ("{max(1,1)}", r#""Y""#),
    ] {
        deck.write(
            "test.sp",
            &format!(
                r#"string selectors
pre_osdi fixture.osdi
.model f resistor label="y" scale={scale}
V1 a 0 1
N1 a 0 f label={label}
N2 a 0 f
.op
.end"#
            ),
        );
        let csv = deterministic_dc(&deck, "test.sp", "i(v1)");
        // Only N1 uses 10 mS. N2 inherits the 1 mS model default.
        close(csv.lines().nth(1).unwrap().parse().unwrap(), -0.011, 1e-15);
    }
    for invalid in [r#"unknown="Y""#, "label={missing}", "label=2"] {
        deck.write(
            "test.sp",
            &format!(
                "bad input\npre_osdi fixture.osdi\n.model f resistor\nV1 a 0 1\nN1 a 0 f {invalid}"
            ),
        );
        let run = deck.run("dc", &["--probe", "i(v1)"]);
        assert_eq!(run.status.code(), Some(3), "{invalid}: {run:?}");
    }
}

#[cfg(unix)]
#[test]
fn issue_1913_pre_osdi_loads_each_library_relative_to_the_declaring_file() {
    let d = Deck::new("");
    let models = d.0.join("model kits");
    fs::create_dir(&models).unwrap();
    compile_resistor(&d);
    fs::rename(d.0.join("fixture.osdi"), models.join("load.osdi")).unwrap();
    compile_mock_mos(&models.join("mos model.osdi"));
    let circuit = ".model load resistor r=1k\n.model channel mos4\nV1 d 0 1\n\
                   N1 d 0 load\nN2 d d 0 0 channel\n";
    for (header, preload) in [
        (
            "title",
            ".control\npre_osdi load.osdi \"mos model.osdi\"\nop\nprint i(v1)\n.endc",
        ),
        ("title", "pre_osdi 'load.osdi' mos\\ model.osdi\n.op"),
        (
            "simulator lang=spice",
            "PRE_OSDI load.osdi 'mos model.osdi'\n.op",
        ),
    ] {
        d.write(
            "model kits/load.sp",
            &format!("{header}\n{circuit}{preload}\n.end\n"),
        );
        let [one, four] = ["1", "4"].map(|threads| {
            let run = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&d.0)
                .env("RAYON_NUM_THREADS", threads)
                .args(["model kits/load.sp", "--json", "--threads", threads])
                .output()
                .unwrap();
            let report = json::parse(&output(run));
            report["runs"].array()[0]["table"]["rows"].array()[0].array()[1].number()
        });
        assert_eq!(one.to_bits(), four.to_bits());
        close(one, -2.8e-3, 1e-15);
    }
}

#[test]
fn issue_1913_pre_osdi_rejects_empty_and_unterminated_operands_at_the_card() {
    for args in ["", "a.osdi ''", "a.osdi \"missing"] {
        let d = Deck::new(&format!("title\npre_osdi {args}\nV1 d 0 1\n.end\n"));
        let out = d.run("op", &[]);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(err.contains("test.sp:2: pre_osdi"), "{err}");
    }
}

#[cfg(unix)]
#[test]
fn osdi_integer_model_expression_preserves_near_integer_ratio() {
    let d = Deck::new(
        "integer scale
pre_osdi fixture.osdi
.model load resistor resistance=1k scale={300u/100u}
Nload out 0 load
Vin out 0 0.1",
    );
    compile_resistor(&d);
    let run = |threads| output(d.run("dc", &["--probe", "i(vin)", "--threads", threads]));
    let csv = run("1");
    assert_eq!(csv, run("20"));
    close(csv.lines().nth(1).unwrap().parse().unwrap(), -300e-6, 1e-15);
}

#[cfg(unix)]
#[test]
fn descriptor_unknowns_do_not_inherit_other_models_numeric_fields() {
    let d = Deck::new(
        r#"typed descriptor
pre_osdi fixture.osdi
.param x=1
.step param x list 1 2 3
.subckt cell p a=1
.model load resistor resistance="1000*a" scale={"a+1"} label="0003.20" vth0={missing}
Nload p 0 load
.ends
X1 out cell a=x
X2 out cell a=x
Vin out 0 0.1"#,
    );
    compile_resistor(&d);
    for workers in ["1", "4", "8"] {
        let run = d.run("dc", &["--probe", "i(vin)", "--threads", workers]);
        let warnings = String::from_utf8_lossy(&run.stderr);
        assert_eq!(
            warnings
                .matches("unknown resistor model parameter vth0")
                .count(),
            1,
            "{warnings}"
        );
        let csv = output(run);
        assert_eq!(csv.lines().count(), 4);
        for (row, a) in csv.lines().skip(1).zip([1., 2., 3.]) {
            let current = row.split(',').next_back().unwrap().parse().unwrap();
            close(current, -0.0002 * (a + 1.) / a, 1e-15);
        }
    }
}

#[cfg(unix)]
#[test]
fn spectre_alter_applies_osdi_aliases_in_epoch_order() {
    let deck = Deck::new(
        "simulator lang=spectre
model load osdi module=resistor resistance=4k
cell (out 0) load
drive (out 0) vsource dc=1
op1 dc
lower alter mod=load param=r value=2k
raise alter mod=load param=resistance value=8k
again alter mod=load param=r value=1k",
    );
    compile_resistor(&deck);
    let csv = output(deck.run("dc", &["--probe", "i(drive)", "--osdi", "fixture.osdi"]));
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 4);
    for (row, ohms) in rows.iter().zip([4000., 2000., 8000., 1000.]) {
        let current = row.split_once(',').unwrap().1.parse().unwrap();
        close(current, -1. / ohms, 1e-12);
    }
}

#[cfg(unix)]
#[test]
fn alter_model_cards_reconfigure_only_the_selected_case() {
    let d = Deck::new(
        "model variants
pre_osdi fixture.osdi
.model load resistor resistance=1k label=\"sample\"
Nload out 0 load
Vin out 0 1
.alter higher resistance
.model load resistor resistance=2k label=\"sample\"
.alter higher bias
Vin out 0 2",
    );
    compile_resistor(&d);
    let csv = output(d.run("dc", &["--probe", "i(vin)"]));
    let rows: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|s| s.split(',').nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(rows.len(), 3);
    for (i, expected) in rows.iter().zip([-1e-3, -0.5e-3, -2e-3]) {
        close(*i, expected, 1e-12);
    }
    d.write("test.sp","simulator lang=spectre\nmodel load osdi module=resistor\n+ resistance=1k label=\"Sample string\"\ncell (out 0) load\ndrive (out 0) vsource dc=1");
    let dc = output(d.run("dc", &["--probe", "i(drive)", "--osdi", "fixture.osdi"]));
    close(dc.lines().nth(1).unwrap().parse().unwrap(), -1e-3, 1e-12);
}

#[test]
fn issue_1561_escaped_probe_delimiters_are_not_expression_syntax() {
    let deck = Deck::new("");
    for probe in [r"v(a\,b)", r"v(a\(b)", r"v(a\)b)", r"i(v\,1)"] {
        deck.write(
            "test.scs",
            &format!(
                "simulator lang=spectre
v1 (a 0) vsource dc=2
v2 (b 0) vsource dc=1
b1 (y 0) bsource v=\"{probe}\"
op1 dc"
            ),
        );
        let run = deck.run_netlist("test.scs", "dc", &["--probe", "v(y)"]);
        assert_eq!(run.status.code(), Some(3), "{probe}: {run:?}");
        assert!(
            String::from_utf8_lossy(&run.stderr).contains("escaped probe delimiter"),
            "{probe}: {run:?}"
        );
    }
}

#[test]
fn issue_1561_direct_dc_rebinds_an_escaped_inline_source() {
    let deck = Deck::new("");
    deck.write(
        "test.scs",
        r"simulator lang=spectre
v\<1\> (out 0) driver dc=0
load (out 0) resistor r=1k
inline subckt driver (p n) dc=0
  driver (p n) vsource dc=2*dc
ends driver
dc1 dc dev=v\<1\> param=dc values=[0 0.5 1]",
    );
    assert_eq!(
        output(deck.run_netlist("test.scs", "dc", &["--probe", "v(out)"])),
        "v_3c_1_3e__dc,v(out)\n0,0\n0.5,1\n1,2\n"
    );
}

#[test]
fn cli_dc_escapes_the_sweep_column_for_an_inline_source() {
    let deck = Deck::new("");
    deck.write(
        "test.scs",
        r"simulator lang=spectre
v\<1\> (out 0) driver dc=0
load (out 0) resistor r=1k
inline subckt driver (p n) dc=0
  driver (p n) vsource dc=2*dc
ends driver
op1 dc",
    );
    assert_eq!(
        output(deck.run_netlist(
            "test.scs",
            "dc",
            &[
                "--source", "v<1>", "--start", "0", "--stop", "1", "--step", "0.5", "--probe",
                "v(out)",
            ]
        )),
        "v_3c_1_3e__dc,v(out)\n0,0\n0.5,1\n1,2\n"
    );
}

#[test]
fn issue_1561_dotted_device_has_a_valid_sweep_column() {
    let deck = Deck::new("");
    deck.write(
        "test.scs",
        "simulator lang=spectre
v1 (in 0) vsource dc=1
x1.r1 (in d) resistor r=1k
r2 (d 0) resistor r=1k
sw sweep dev=x1.r1 param=r values=[1k 3k] {
op1 dc
}",
    );
    assert_eq!(
        output(deck.run_netlist("test.scs", "dc", &["--probe", "v(d)"])),
        "x1_2e_r1_r,v(d)\n1000,0.5\n3000,0.25\n"
    );
}

#[test]
fn issue_1561_escaped_sweep_devices_and_model_alters_bind_by_name() {
    let deck = Deck::new("");
    for (cmd, analysis) in [("dc", "op1 dc"), ("ac", "ac1 ac freq=1k")] {
        let source = format!(
            r"simulator lang=spectre
v1 (in 0) vsource dc=1 mag=1
r\<1\> (in d) resistor r=1k
r2 (d 0) resistor r=1k
sw sweep dev=r\<1\> param=r values=[1k 3k] {{
{analysis}
}}"
        );
        deck.write("test.scs", &source);
        deck.write("plain.scs", &source.replace(r"r\<1\>", "r1"));
        let rows = |file| {
            let csv = output(deck.run_netlist(file, cmd, &["--probe", "v(d)"]));
            csv.split_once('\n').unwrap().1.to_owned()
        };
        assert_eq!(rows("test.scs"), rows("plain.scs"));
    }
    let model = r"simulator lang=spectre
V1 (in 0) vsource dc=0.7
model clamp\<1\> diode is=1p rs=1
D1 (in 0) clamp\<1\>
op1 dc
a alter mod=clamp\<1\> param=rs value=100";
    deck.write("test.scs", model);
    deck.write("plain.scs", &model.replace(r"clamp\<1\>", "clamp"));
    let current = |file| output(deck.run_netlist(file, "dc", &["--probe", "i(V1)"]));
    assert_eq!(current("test.scs"), current("plain.scs"));
}

#[test]
fn issue_1561_spectre_escaped_names_in_bsource_and_alter() {
    let deck = Deck::new("");
    for shunt in ["", "simulator lang=spice\n.options rshunt=1e12"] {
        deck.write(
            "test.scs",
            &format!(
                r"simulator lang=spectre
v1 (in 0) vsource dc=1
r1 (in d\<0\>) resistor r=1k
r2 (d\<0\> 0) resistor r=1k
b1 (y 0) bsource v=v(d\<0\>)*2
save y d\<0\>
op1 dc
{shunt}"
            ),
        );
        let csv = output(deck.run_netlist("test.scs", "dc", &[]));
        let (header, row) = csv.split_once('\n').unwrap();
        assert_eq!(header, "v(y),v(d<0>)");
        let (y, d) = row.trim().split_once(',').unwrap();
        close(y.parse().unwrap(), 1., 1e-9);
        close(d.parse().unwrap(), 0.5, 1e-9);
    }
    deck.write(
        "test.scs",
        r"simulator lang=spectre
v1 (in 0) vsource dc=1
r\<1\> (in d) resistor r=1k
r2 (d 0) resistor r=1k
save d
a alter dev=r\<1\> param=r value=3k
op1 dc",
    );
    assert_eq!(
        output(deck.run_netlist("test.scs", "dc", &[])),
        "alter,v(d)\n1,0.25\n"
    );
}

#[test]
fn translated_spectre_cards_keep_node_spelling_and_local_sweep_bindings() {
    let d=Deck::new("simulator lang=spectre\ndrive (Out 0) vsource mag=1\nload (out 0) resistor r=1k\na ac freq=1k");
    let err = d.run("ac", &["--probe", "v(out)"]);
    assert!(
        !err.status.success()
            && String::from_utf8_lossy(&err.stderr)
                .contains("test.sp:3: case-distinct Spectre nets")
    );
    d.write("test.sp","simulator lang=spectre\nparameters f=9M\nsubckt filter (out)\nparameters f=1k\nscan ac values=[f 2*f]\nends filter\ndrive (out 0) vsource mag=1\ninst (out) filter f=2k");
    let csv = output(d.run("ac", &["--probe", "v(out)"]));
    let hz: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|l| l.split(',').next().unwrap().parse().unwrap())
        .collect();
    assert_eq!(hz, [2000., 4000.]);
}

#[test]
fn vbic_area_and_copies_have_the_same_bias_and_shot_noise() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if !lib.is_file() {
        return;
    }
    let run = |size: &str| {
        let deck = Deck::new(
            &include_str!("../../../../tests/fixtures/issues/1206/area.sp").replace("area=4", size),
        );
        let path = lib.to_str().unwrap();
        let dc = output(deck.run("dc", &["--osdi", path, "--probe", "i(vb),i(vc)"]));
        let noise = output(deck.run("noise", &["--osdi", path, "--top-k", "20"]));
        (dc, noise)
    };
    let expected = run("m=4");
    assert!(expected.1.contains("Ibei shot noise"));
    let psd = expected
        .1
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(1)
        .unwrap();
    close(psd.parse().unwrap(), 1.2739e-18, 1e-22);
    for size in ["area=4", "4", "area={a} m=2", "{a} M=2"] {
        assert_eq!(run(size), expected, "{size}");
    }
}

#[test]
fn vbic_noise_matches_two_parallel_devices() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if !lib.is_file() {
        return;
    }
    for (device, model) in [("N", "vbic13_4t"), ("Q", "npn level=9")] {
        let output_psd = |instances: &str| {
            let deck = Deck::new(&format!(
                "VBIC collector noise
.model dut {model}
Vcc vc 0 1.5
Rl vc c 1k
Vin b 0 0.75 ac 1
{instances}
.noise V(c) Vin lin 1 1meg 1meg"
            ));
            let csv = output(deck.run("noise", &["--osdi", lib.to_str().unwrap()]));
            csv.lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        let pair = output_psd(&format!("{device}1 c b 0 0 dut\n{device}2 c b 0 0 dut"));
        let direct = output_psd(&format!("{device}1 c b 0 0 dut m=2"));
        let cell = output_psd(&format!(
            ".subckt cell c b\n{device}1 c b 0 0 dut m=1\n.ends\nX1 c b cell m=2"
        ));
        assert!(pair > 0.);
        close(direct, pair, pair * 1e-8);
        close(cell, pair, pair * 1e-8);
    }
}

#[test]
fn hierarchical_diode_noise_matches_flat_devices() {
    // "tap.v" needs component escaping in addition to the instance prefix.
    let d = Deck::new("internal terminals\n.subckt cell p\nR1 p tap.v 1k\nD1 tap.v 0 diode\n.model diode d(is=1p rs=470)\nC1 tap.v 0 1p\n.ends\nX1 in cell\nV1 in 0 0.5\n.tran 20p 1n");
    let noise = |deck: &Deck, probe| {
        let csv = output(deck.run(
            "pnoise",
            &["--period", "1n", "--frequency", "1e6", "--probe", probe],
        ));
        csv.lines()
            .nth(1)
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap()
    };
    let flat = Deck::new("flat\nR1 in tap 1k\nRseries tap junction 470\nD1 junction 0 diode\n.model diode d(is=1p)\nC1 tap 0 1p\nV1 in 0 0.5\n.tran 20p 1n");
    let expected = noise(&flat, "v(tap)");
    assert!(expected > 0.);
    close(noise(&d, "v(x1.tap%2ev)") / expected, 1., 1e-6);
}

#[test]
fn inverter_wire_preserves_charge_at_input_corners_and_reports_overshoot() {
    for wire in ["10u", "100u", "1m"] {
        let circuit = format!(
            "two inverters
Vdd vdd 0 1.8
V1 in 0 PULSE(0 1.8 5n 0.5n 0.5n 20n 50n)
MN1 x in 0 0 nm w=4u l=0.5u
MP1 x in vdd vdd pm w=10u l=0.5u
MN2 z x 0 0 nm w=4u l=0.5u
MP2 z x vdd vdd pm w=10u l=0.5u
Rw z n {wire}
Cz n 0 50f
.model nm nmos level=1 vto=0.5 kp=200u tox=10n cgso=0.2n cgdo=0.2n
.model pm pmos level=1 vto=-0.5 kp=80u tox=10n cgso=0.2n cgdo=0.2n
.tran 0.1n 60n
.meas tran m max v(z)
.end"
        );
        let deck = Deck::new(&circuit);
        // Compare both methods to the ngspice-47 peak at 2 ps.
        // The limit check refines the peak during replay.
        for method in ["be", "trbdf2"] {
            let report = json::parse(&output(deck.run("sim", &["--method", method, "--json"])));
            close(
                report["runs"].array()[0]["measurements"]["m"].number(),
                1.87436,
                0.002,
            );
        }
        let soa = deck.run("soa", &["--probe", "v(z)", "--limit", "1.5", "--json"]);
        deck.write(
            "test.sp",
            &circuit.replace(".end", ".assert v(z) 1.5\n.end"),
        );
        for result in [soa, deck.run("sim", &["--json"])] {
            assert_eq!(result.status.code(), Some(1), "{result:?}");
            let report = json::parse(&output(result));
            let check = &report["checks"].array()[0];
            assert_eq!(check["status"].string(), "FAIL");
            close(check["value"].number(), 1.87436, 0.0002);
        }
    }
}

#[test]
fn coarse_soa_resolves_time_dependent_behavioral_source() {
    let d = Deck::new("behavioral sine\nB1 out 0 V=sin(2*pi*1000*time)\n.tran 1 1");
    let report = output(d.run("soa", &["--probe", "v(out)", "--limit", "0.9"]));
    assert!(report.contains("\"violated\":true"), "{report}");
    let peak = report
        .split_once("\"peak_abs\":")
        .unwrap()
        .1
        .split(',')
        .next()
        .unwrap()
        .parse()
        .unwrap();
    close(peak, 1., 1e-4);
}

#[test]
fn conditional_alter_and_file_sources_follow_each_sweep_point() {
    let d = Deck::new(
        "conditional replacements
.subckt unused p
Vunused p 0 PWL FILE=never-instantiated.txt
.ends
.if 0
Xunused a.b unused
.endif
.step param enabled list 0 1
.if enabled
Vin a.b 0 3
.else
Vin a.b 0 4
.endif
.tran 1n 1n
.alter conditional file
.if enabled
Vin a.b 0 PWL FILE=wave.txt
.else
.if 0
Vin a.b 0 PWL FILE=missing.txt
.endif
.endif",
    );
    d.write("wave.txt", "0 7\n1n 7");
    let csv = output(d.run("sim", &["--probe", "v(a.b)"]));
    let volts: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|l| l.rsplit(',').next().unwrap().parse().unwrap())
        .collect();
    assert_eq!(volts, [4., 3., 4., 7.]);
}

#[test]
fn spectre_current_aliases_in_sensitivity_and_soa() {
    let d = Deck::new("simulator lang=spectre\nsupply (out 0) vsource dc=1\nload (out 0) resistor r=1k\nrun tran step=1n stop=1n");
    let sens = output(d.run("sens", &["--probe", "i(supply)"]));
    assert!(
        sens.contains("\"load\"") && sens.contains("\"supply.dc\""),
        "{sens}"
    );
    let soa = output(d.run("soa", &["--probe", "i(supply)", "--limit", "0.0009"]));
    assert!(soa.contains("\"violated\":true"), "{soa}");
}

#[test]
fn ngspice47_hot_bjt_and_sidewall_diode_sweep_replays_across_workers() {
    let deck = Deck::new(
        "BJT and diode bias sweep
.options gmin=1e-30 reltol=1e-10 abstol=1e-20
.temp 125
Vx x 0 .55
Vc c 0 1
Q1 c x 0 qm
.model qm npn(is=1e-16 rb=100 trb1=-.002 trb2=5e-6 bf=100)
Va a 0 .15
D1 a 0 dm pj=2
.model dm D(is=0 jsw=3e-15 n=2 tnom=37 eg=.7 xti=3.5)
.dc Vx .55 .60 .002
.end",
    );
    // ngspice-47 OP at the first point. Allow for the different k/q
    // constants in the built-in BJT and diode exponential laws.
    for (probe, expected) in [
        ("i(vx)", -8.253171197170756e-7_f64),
        ("i(va)", -3.7106002408087326e-11),
    ] {
        let run = |threads| output(deck.run("dc", &["--probe", probe, "--threads", threads]));
        let csv = run("1");
        assert_eq!(csv, run("20"));
        let value = csv.lines().nth(1).unwrap().split_once(',').unwrap().1;
        close(value.parse().unwrap(), expected, 1e-5 * expected.abs());
    }
}

#[test]
fn diode_models_use_local_tnom_and_inherit_sidewall_emission() {
    let deck = Deck::new(
        "diode defaults
.options gmin=1e-30 tnom=27
.subckt cell p q ref=57
D1 p 0 local
D2 q 0 fixed
.model local D(is=1.64e-14)
.model fixed D(is=1.64e-14 TNOM=27)
.options tnom={ref}
.ends
X1 a b cell
Va a 0 .55
Vb b 0 .55
Vs s 0 .552
Ds s 0 side pj=2
.model side D(is=0 jsw=3.19e-14 n=1.6)
.dc Va .55 .60 .002",
    );
    // ngspice-47 at the initial bias with TNOM explicit on each model.
    for (probe, expected) in [
        ("i(va)", -4.286691855554776e-7_f64),
        ("i(vb)", -2.817233436642303e-5),
        ("i(vs)", -3.959774313492428e-8),
    ] {
        let run = |threads| output(deck.run("dc", &["--probe", probe, "--threads", threads]));
        let csv = run("1");
        assert_eq!(csv, run("20"));
        let value = csv.lines().nth(1).unwrap().split_once(',').unwrap().1;
        close(value.parse().unwrap(), expected, 1e-5 * expected.abs());
    }
}

#[test]
fn spectre_mos1_ngspice47_dc_and_ac_are_bit_exact_across_workers() {
    let check = |temp, vd, vg: f64, geometry, analysis, probe, column: usize, expected: f64| {
        let sweep = if analysis == "dc" {
            format!("run dc dev=gate start={vg} stop={} step=0.01", vg + 0.01)
        } else {
            "run ac freq=1M".to_string()
        };
        let deck = Deck::new(&format!(
            "simulator lang=spectre
simOpts options temp={temp} tnom=27 gmin=1e-30
supply (d 0) vsource dc={vd}
gate (g 0) vsource dc={vg} mag=1
model dev mos1 type=n kp=100u vto=.45 lambda=.02 tox=10n cgso=0 cgdo=0 cgbo=0 cj=0 js=.01
fet (d g 0 0) dev w=10u l=1u {geometry}
{sweep}"
        ));
        let run = |threads| output(deck.run(analysis, &["--probe", probe, "--threads", threads]));
        let csv = run("1");
        assert_eq!(csv, run("20"));
        let value = csv.lines().nth(1).unwrap().split(',').nth(column).unwrap();
        close(value.parse().unwrap(), expected, 1e-11 * expected.abs());
    };
    // ngspice-47 voltage source branch currents. AC gate drive is one volt.
    check(
        125,
        1.,
        1.2,
        "",
        "dc",
        "i(supply)",
        1,
        -2.4040652687862366e-4,
    );
    check(
        125,
        1.,
        1.2,
        "",
        "ac",
        "i(supply)",
        1,
        -5.665732660375006e-4,
    );
    check(27, 1., 0.44, "", "dc", "i(supply)", 1, -1e-14);
    check(
        125,
        -0.5,
        -1.,
        "ad=2p as=3p m=2",
        "dc",
        "i(supply)",
        1,
        8.05986142861391e-3,
    );
    let omega = std::f64::consts::TAU * 1e6;
    for (vd, vg, cgg) in [
        (0., -1., 3.45314379969e-14),
        (0., 0., 2.5898578497674993e-14),
        (1., 1.2, 2.30209586646e-14),
    ] {
        check(27, vd, vg, "", "ac", "i(gate)", 2, -omega * cgg);
    }
}

#[test]
fn spectre_mos1_unequal_junction_poles_and_transient_match_spice() {
    // With the channel off, 1 MΩ sees 1 fF at D and 2 fF at S at zero bias.
    // The second case also detects a one-ULP difference in area scaling.
    for (options, areas) in [
        ("temp=27", "ad=10p as=20p"),
        ("temp=125 scale=1u", "ad=7 as=19 m=3"),
    ] {
        let spectre = Deck::new(&format!(
            "simulator lang=spectre
setup options {options}
Vin (in 0) vsource type=pwl wave=[0 0 100p 1] mag=1
Rd (in d) resistor r=1M
Rs (in s) resistor r=1M
Vb (b 0) vsource dc=0
M1 (d 0 s b) nm {areas}
model nm mos1 type=n vto=1 cj=1e-4
small ac lin=1 start=79577472 stop=159154943
run tran step=100p stop=3n"
        ));
        let spice = Deck::new(&format!(
            "Level one
.options {options}
Vin in 0 PWL(0 0 100p 1) AC 1
Rd in d 1meg
Rs in s 1meg
Vb b 0 0
M1 d 0 s b nm {areas}
.model nm nmos level=1 vto=1 cj=1e-4
.ac lin 2 79577472 159154943
.tran 100p 3n"
        ));
        // Compare binary phasors at both poles and every accepted transient step.
        for (analysis, grid) in [("ac", &[][..]), ("sim", &["--wave-grid", "accepted"])] {
            let file = format!("{analysis}.raw");
            let args = [&["--probe", "v(d),v(s)", "--raw-out", &file][..], grid].concat();
            let run = |deck: &Deck| {
                output(deck.run(analysis, &args));
                fs::read(deck.0.join(&file)).unwrap()
            };
            assert!(
                run(&spectre) == run(&spice),
                "{analysis} differs for {areas}"
            );
        }
    }
}

#[test]
fn spectre_mos1_gate_rc_in_accumulation_depletion_and_inversion() {
    // Ground drain, source and body so Cgg alone sets the RC pole.
    for (kind, sign) in [("n", 1.), ("p", -1.)] {
        for (bias, fraction) in [(-1., 1.), (0., 0.75), (1.2, 1.)] {
            let vg = sign * bias;
            let deck = Deck::new(&format!(
                "simulator lang=spectre
drive (in 0) vsource dc={vg} mag=1
res (in g) resistor r=1k
model dev mos1 type={kind} vth=.45 phi=.6 tox=10n cgso=0 cgdo=0 cgbo=0 cj=0
fet (0 g 0 0) dev w=1m l=10u
run ac freq=10M"
            ));
            let run = |threads| output(deck.run("ac", &["--probe", "v(g)", "--threads", threads]));
            let csv = run("1");
            assert_eq!(csv, run("20"));
            let mag = csv.lines().nth(1).unwrap().split(',').nth(3).unwrap();
            let cgg = fraction * 3.45314379969e-11;
            let expected = 1. / (1. + (std::f64::consts::TAU * 1e7 * 1e3 * cgg).powi(2)).sqrt();
            close(mag.parse().unwrap(), expected, 1e-11);
        }
    }
}

#[test]
fn spectre_mos1_pmos_pull_up_is_off_with_gate_at_supply() {
    for kind in ["pmos", "PMOS", "Pmos"] {
        let deck = Deck::new(&format!(
            "simulator lang=spectre
supply (vdd 0) vsource dc=1
model pullup {kind} level=1 kp=1m vto=-0.4
fet (out vdd vdd vdd) pullup w=1u l=1u
load (out 0) resistor r=1k
run tran step=1p stop=10p"
        ));
        let csv = output(deck.run("sim", &["--probe", "v(out)"]));
        let last = csv.lines().last().unwrap().split_once(',').unwrap().1;
        close(last.parse().unwrap(), 0., 1e-8);
    }
}

#[test]
fn spectre_mos1_supports_signed_depletion_thresholds() {
    for (polarity, drain, threshold) in [("n", "0.1", "-0.5"), ("p", "-0.1", "0.5")] {
        let text = format!("simulator lang=spectre\nsupply (d 0) vsource dc={drain}\nmodel dev mos1 type={polarity} kp=1m vto={threshold}\nfet (d 0 0 0) dev\nrun tran step=1n stop=1n");
        let d = Deck::new(&text);
        let csv = output(d.run("sim", &["--probe", "i(supply)"]));
        let current: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse()
            .unwrap();
        assert!(current.abs() > 1e-5, "{csv}");

        let sign = if polarity == "p" { "-" } else { "" };
        let sweep = |parameter: &str| {
            d.write(
                "test.sp",
                &format!(
                    "simulator lang=spectre
supply (d 0) vsource dc={sign}1
gate (g 0) vsource dc=0
model dev mos1 type={polarity} kp=1m lambda=0.02 {parameter}
fet (d g 0 0) dev w=1u l=1u
run dc dev=gate start=0 stop={sign}0.2 step={sign}0.1"
                ),
            );
            let run =
                |threads| output(d.run("dc", &["--probe", "i(supply)", "--threads", threads]));
            let csv = run("1");
            assert_eq!(csv, run("20"));
            let values: Vec<f64> = csv
                .lines()
                .skip(1)
                .map(|row| row.split_once(',').unwrap().1.parse().unwrap())
                .collect();
            assert_eq!(values.len(), 3);
            values
        };
        let reference = sweep(&format!("vto={threshold}"));
        close(reference[0].abs(), 127.5e-6, 1e-8);
        for values in [sweep(&format!("vt0={threshold}")), sweep("vth=-0.5")] {
            for (actual, expected) in values.iter().zip(&reference) {
                close(*actual, *expected, 1e-12);
            }
        }
        for current in sweep("vth=0.5") {
            close(current, 0., 1e-10);
        }
        d.write("test.sp", &text.replace("kp=1m", "kp=1m vth=1"));
        let run = d.run("sim", &["--probe", "i(supply)"]);
        assert!(
            !run.status.success()
                && String::from_utf8_lossy(&run.stderr).contains("conflicting MOS1 threshold")
        );
    }
}

#[test]
fn shooting_checks_state_correction_for_slow_rc() {
    let d = Deck::new("slow forced RC\nV1 in 0 SIN(1 0.1 31250000)\nR1 in out 1k\nC1 out 0 1\n.ic v(out)=0\n.tran 1n 32n");
    for method in ["be", "trbdf2"] {
        let run = d.run(
            "pss",
            &["--period", "32n", "--probe", "v(out)", "--method", method],
        );
        assert!(!String::from_utf8_lossy(&run.stderr).contains("newton_iterations=0"));
        let csv = output(run);
        for row in csv.lines().skip(1) {
            let volts = row.split_once(',').unwrap().1.parse().unwrap();
            // T/tau is 3.2e-11. The ripple is tiny and the mean is the 1 V DC drive.
            close(volts, 1., 5e-4);
        }
    }
}

#[test]
fn periodic_analysis_rejects_nonperiodic_forcing_aliases_and_unstable_noise() {
    let args = ["--period", "1", "--probe", "v(out)"];
    for source in [
        "V1 out 0 sin(0 1 1.5)",
        "B1 out 0 V=sin(3*pi*time)",
        "V1 out 0 PWL(0 0 2 0 3 1)",
    ] {
        let d = Deck::new(&format!("incompatible drive\n{source}\n.tran .03125 1"));
        let run = d.run("pss", &args);
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("period"),
            "{run:?}"
        );
    }
    let d = Deck::new("alias\nV1 out 0 0 AC 1\n.tran .03125 1");
    let run = d.run(
        "pac",
        &[&args[..], &["--frequency", "0", "--sideband", "32"]].concat(),
    );
    assert!(!run.status.success() && String::from_utf8_lossy(&run.stderr).contains("Nyquist"));
    let d = Deck::new("unstable RC\nR1 out 0 1\nC1 out 0 1\nB1 out 0 I=-2*v(out)\n.tran .03125 1");
    let run = d.run("pnoise", &[&args[..], &["--frequency", "0.1"]].concat());
    assert!(
        !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("stable orbit"),
        "{run:?}"
    );
}

#[test]
fn inactive_global_include_and_pwl_do_not_bind() {
    let deck = Deck::new(
        "scopes
Vexternal mid 0 12
.if 0
.global mid
.include missing.inc
Vbad bad 0 PWL FILE=
.else
.include cell.inc
.endif
X1 out cell
.tran 1n 1n",
    );
    deck.write(
        "cell.inc",
        ".subckt cell out\nVlocal mid 0 3\nBcopy out 0 V=V(mid)\n.ends",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out)"]));
    assert_eq!(
        csv.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .next_back()
            .unwrap()
            .parse::<f64>()
            .unwrap(),
        3.
    );
}

#[test]
fn unresolved_narrow_behavioral_pulse_cannot_pass_soa() {
    let deck = Deck::new("pulse\nB1 out 0 V=exp(-((time-0.1234567)/1e-6)^2)\n.tran 1 1");
    let run = deck.run("soa", &["--probe", "v(out)", "--limit", "0.5"]);
    let warning = String::from_utf8_lossy(&run.stderr).contains("undecidable");
    let report = output(run);
    assert!(
        report.contains("\"violated\":true") || warning && report.contains("\"violated\":null"),
        "{report}"
    );
}

#[test]
fn issue_1509_uic_subcircuit_multiplier_scales_each_winding_once() {
    let deck = Deck::new(
        "parallel instances
.subckt coil out
L1 out 0 3m m=1 ic=2m
.ends
X1 n coil m=3
R1 n 0 1k
.tran 1n 10n uic
.meas tran initial find i(x1.l1) at=0",
    );
    assert_eq!(measured_transient(&deck, "trap", "initial"), 3. * 2e-3);
}

#[test]
fn issue_1509_uic_parallel_windings_add_initial_currents() {
    let deck = Deck::new("");
    let run = |coils, workers| {
        deck.write(
            "test.sp",
            &format!(
                "parallel coils
V1 in 0 1
R1 in out 1k
{coils}
C1 out 0 1p
.tran 1n 300n uic
.options method=trbdf2 reltol=1e-6
.end"
            ),
        );
        let csv = output(deck.run("sim", &["--probe", "v(out)", "--threads", workers]));
        csv.lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap()
    };
    let expected = run("L1 out 0 1m ic=0.2m\nL2 out 0 1m ic=0.2m", "1");
    close(expected, 0.3302, 1e-4);
    let coil = "L1 out 0 1m ic=0.2m m=2";
    let actual = run(coil, "1");
    close(actual, expected, 1e-6);
    for workers in ["4", "8"] {
        assert_eq!(actual.to_bits(), run(coil, workers).to_bits());
    }
}

#[test]
fn uic_rc_and_rl_waveforms_match_spice_and_replay_across_workers() {
    // Both time constants are 1 us. Positive I(L1) flows from b to ground,
    // so the parallel resistor has negative voltage during discharge.
    let body = "startup
.param seed=2
C1 a 0 1n IC={seed}
R1 a 0 1k
L1 b 0 1m ic=2m
R2 b 0 1k
V1 supply 0 3
R3 supply c 1k
C3 c 0 1n
.nodeset v(c)=7
.tran 100n 2u 0 10n";
    let deck = Deck::new(body);
    let run = |command, workers, flag| {
        let mut args = vec!["--probe", "v(a),i(l1),v(b),v(c)", "--threads", workers];
        if flag {
            args.push("--uic");
        }
        let result = deck.run(command, &args);
        assert!(!String::from_utf8_lossy(&result.stderr).contains("is unused"));
        output(result)
    };
    let expected = run("sim", "1", true);
    let mut rows = expected.lines();
    assert_eq!(rows.next(), Some("time_s,v(a),i(l1),v(b),v(c)"));
    let mut count = 0;
    for row in rows {
        let [t, a, i, b, c]: [f64; 5] = row
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        count += 1;
        close(t, count as f64 * 1e-7, 1e-20);
        let factor = (-t / 1e-6).exp();
        close(a, 2. * factor, 3e-5);
        close(i, 0.002 * factor, 3e-8);
        close(b, -2. * factor, 3e-5);
        close(c, 3. * (1. - factor), 4e-5);
    }
    assert_eq!(count, 20);
    assert_eq!(run("sim", "20", true), expected);
    deck.write("test.sp", &format!("{body}, UiC"));
    for workers in ["1", "20"] {
        assert_eq!(run("sim", workers, false), expected);
        assert_eq!(run("sim", workers, true), expected);
    }
    let parallel = body
        .replace("1n IC=", "0.5n m=2 IC=")
        .replace("1m ic=2m", "2m m=2 ic=1m");
    deck.write("test.sp", &parallel);
    assert_eq!(run("sim", "1", true), expected);
}

#[test]
fn uic_starts_without_dc_and_diagnoses_conflicting_options_at_the_card() {
    // A constant current into an isolated capacitor has no DC solution.
    let deck = Deck::new("ramp\nI1 0 x 1m\nC1 x 0 1n\n.include run.inc");
    deck.write("run.inc", ".tran 100n 1u UIC");
    let probe = ["--probe", "v(x)"];
    let csv = output(deck.run("sim", &probe));
    assert_eq!(csv.lines().count(), 11);
    for row in csv.lines().skip(1) {
        let (time, value) = row.split_once(',').unwrap();
        close(
            value.parse().unwrap(),
            time.parse::<f64>().unwrap() * 1e6,
            1e-10,
        );
    }
    let failed = deck.run(
        "sim",
        &[
            "--probe",
            "v(x)",
            "--verify-ngspice",
            "--wave-out",
            "wave.zwf",
            "--wave-grid",
            "accepted",
        ],
    );
    let error = String::from_utf8_lossy(&failed.stderr);
    assert!(!failed.status.success() && failed.stdout.is_empty());
    assert!(
        error.contains("run.inc:1:") && error.contains("--wave-grid print"),
        "{error}"
    );
    deck.write("run.inc", ".tran 100n 1u UIC\n.tran 200n 2u");
    let failed = deck.run("sim", &probe);
    let error = String::from_utf8_lossy(&failed.stderr);
    assert!(!failed.status.success() && failed.stdout.is_empty());
    assert!(
        error.contains("run.inc:2: conflicting") && error.contains("run.inc:1"),
        "{error}"
    );
}

#[test]
fn issue_2035_uic_seeds_only_the_private_plate_of_a_series_capacitor() {
    let decay = 10. / 10.005 * (-50e-6_f64 / (10.005 * 10e-6)).exp();
    let check = |text: &str, probe: &str, volts: f64| {
        let deck = Deck::new(&format!("ESR\n{text}\n.ic v(out)=5\n.tran 1u 100u uic"));
        let csv = output(deck.run_exact("sim", &["--probe", probe]));
        let (t, v) = csv.lines().nth(50).unwrap().split_once(',').unwrap();
        close(t.parse().unwrap(), 50e-6, 1e-18);
        close(v.parse().unwrap(), volts * decay, 3e-5);
    };
    for (card, volts) in [
        ("C1 out 0 10u Rser=5m", 5.),
        ("C1 0 out 10u Rser=5m", 5.),
        ("C1 out 0 10u Rser=5m ic=1", 1.),
        (".subckt cell p\nC1 p 0 10u Rser=5m\n.ends\nX1 out cell", 5.),
        ("R__lt_0 out __lt_0 5m\nC1 __lt_0 0 10u", 0.),
    ] {
        check(&format!("{card}\nRL out 0 10"), "v(out)", volts);
    }
    for pins in ["out ref", "ref out"] {
        check(
            &format!("C1 {pins} 10u Rser=5m\nRL out ref 10\nVref ref 0 2\n.ic v(ref)=2"),
            "v(out,ref)",
            3.,
        );
    }
}

#[test]
fn uic_capacitor_ic_overrides_only_its_own_charge() {
    // C1 points from ground to x and contributes -2 nC. C2 takes
    // +6 nC from .ic. Charge sharing gives (6 - 2) / 3 volts.
    let deck = Deck::new(
        "parallel
.model mim C(cj=1)
.subckt cell p seed=2
C1 0 p mim l=1u w=1m ic={seed}
.ends
X1 x cell
C2 x 0 2n
R1 x 0 1k
.ic v(x)=3
.tran 100n 1u 0 10n uic",
    );
    let csv = output(deck.run("sim", &["--probe", "v(x)"]));
    assert_eq!(csv.lines().count(), 11);
    for row in csv.lines().skip(1) {
        let (time, value) = row.split_once(',').unwrap();
        close(
            value.parse().unwrap(),
            (4. / 3.) * (-time.parse::<f64>().unwrap() / 3e-6).exp(),
            2e-5,
        );
    }
}

#[test]
fn uic_switch_settles_only_after_capacitor_overrides() {
    // The .ic alone would turn the switch on. The final 0.5 V lies inside
    // the hysteresis band, so it must preserve the declared off state.
    let deck = Deck::new(
        "hysteresis
V1 rail 0 1
S1 rail out gate 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5 vh=0.2)
R1 out 0 1k
C1 gate 0 1n ic=0.5
.ic v(gate)=1
.tran 1n 2n uic",
    );
    let csv = output(deck.run("sim", &["--probe", "v(gate),v(out)"]));
    let row = csv.lines().nth(1).unwrap().split(',').collect::<Vec<_>>();
    close(row[1].parse().unwrap(), 0.5, 1e-9);
    close(row[2].parse().unwrap(), 1. / 1001., 1e-9);
}

#[test]
fn uic_table_capacitor_replaces_only_its_initial_charge() {
    // Q(1.5) = 3 nC replaces Q(0.5) = 0.5 nC. C2 retains 0.5 nC.
    // Above 1 V, Qtotal = (5 V - 3) nC, hence V = 1.3 V.
    let deck = Deck::new(
        "charge sharing
C1 x.y 0 TABLE (0 1 2) (300) (0 1n 5n) ic=1.5
C2 x.y 0 1n
.ic v(x.y)=0.5
.tran 1n 2n uic",
    );
    let csv = output(deck.run("sim", &["--probe", "v(x.y)"]));
    let (_, value) = csv.lines().nth(1).unwrap().split_once(',').unwrap();
    close(value.parse().unwrap(), 1.3, 1e-9);
}

#[test]
fn uic_consumers_use_the_cold_start_or_reject_it_explicitly() {
    let deck = Deck::new("discharge\nR1 x 0 1k\nC1 x 0 1n ic=2\n.tran 1n 10n uic");
    let report = output(deck.run("soa", &["--probe", "v(x)", "--limit", "1"]));
    assert!(report.contains("\"violated\":true"), "{report}");

    let dc = deck.run("dc", &["--probe", "v(x)"]);
    let err = String::from_utf8_lossy(&dc.stderr);
    assert!(!dc.status.success() && dc.stdout.is_empty());
    assert!(err.contains("test.sp:4:") && err.contains("UIC"), "{err}");

    let fixtures = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/cosim/");
    let sv = format!("{fixtures}sar.sv");
    let map = format!("{fixtures}map.json");
    let reject = |cmd: &str, failed: Output| {
        let err = String::from_utf8_lossy(&failed.stderr);
        assert!(
            !failed.status.success() && failed.stdout.is_empty(),
            "{cmd}: {err}"
        );
        assert!(err.contains(cmd) && err.contains("UIC"), "{err}");
    };
    for (cmd, args) in [
        ("tranmatch", &["--probe", "v(x)", "--threshold", "1"][..]),
        (
            "cosim",
            &["--sv", &sv, "--top", "sar", "--connect", &map][..],
        ),
    ] {
        reject(cmd, deck.run(cmd, args));
    }

    deck.write(
        "test.scs",
        "simulator lang=spectre
R1 (x 0) resistor r=1k
C1 (x 0) capacitor c=1n
tr tran step=1n stop=10n skipdc=yes",
    );
    for file in ["test.sp", "test.scs"] {
        for (cmd, args) in [
            ("pss", &["--probe", "v(x)", "--period", "5n"][..]),
            ("pss", &["--probe", "v(x)", "--autonomous"][..]),
            (
                "pnoise",
                &["--probe", "v(x)", "--autonomous", "--frequency", "1k"][..],
            ),
        ] {
            reject(cmd, deck.run_netlist(file, cmd, args));
        }
        let pvt = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args([
                "study",
                "pss",
                "--corner",
                &format!("TT={file}"),
                "--probe",
                "v(x)",
                "--vctrl",
                "1,2",
            ])
            .output()
            .unwrap();
        reject("study pss", pvt);
    }
}

#[test]
fn uic_restart_binds_mode_names_and_exact_initial_voltages() {
    let source = "checkpoint
R1 x 0 1k
C1 x 0 1n ic=2
C2 x 0 1n ic=-0
.meas tran initial find v(x) at=0
.tran 1n 10n uic";
    let deck = Deck::new(source);
    let save = [
        "--probe",
        "v(x)",
        "--save-state",
        "state",
        "--save-at",
        "4e-9s",
    ];
    let restart = ["--probe", "v(x)", "--restart", "state"];
    output(deck.run("sim", &save));
    let resumed = deck.run("sim", &restart);
    assert!(String::from_utf8_lossy(&resumed.stderr).contains("initial = 1"));
    assert!(output(resumed).lines().count() > 1);
    for changed in [
        source.replace("ic=2", "ic=3"),
        source.replace("ic=-0", "ic=0"),
        source.replace("C2", "C3"),
        source.replace(" uic", ""),
    ] {
        deck.write("test.sp", &changed);
        let failed = deck.run("sim", &restart);
        let err = String::from_utf8_lossy(&failed.stderr);
        assert!(
            !failed.status.success() && failed.stdout.is_empty(),
            "{changed}"
        );
        assert!(
            err.contains("checkpoint") && err.contains("mismatch"),
            "{err}"
        );
    }
    // UIC must also be part of the identity without overrides or measures.
    deck.write("test.sp", "plain\nR1 x 0 1k\nC1 x 0 1n\n.tran 1n 10n");
    output(deck.run("sim", &save));
    let failed = deck.run("sim", &[&restart[..], &["--uic"]].concat());
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("checkpoint"));
}

#[test]
fn uic_restart_binds_each_override_to_its_resolved_capacitor() {
    // Keep the solver's ordered terminal pairs and aggregate Q matrix fixed.
    // The table makes this a non-RLC circuit, where parallel linear stamps
    // can trade capacitance without changing the solver fingerprint.
    let source = "checkpoint
R1 x 0 1k
R2 y 0 1k
C1 x 0 1n ic=2
C2 x 0 2n
C3 y 0 1n
C4 x 0 1n
C5 y 0 TABLE (0 1 2) (300) (0 1n 5n) ic=1
.model empty C(cj=0)
C6 x 0 empty l=1u w=1u ic=3
.tran 1n 10n uic";
    let deck = Deck::new(source);
    output(deck.run("sim", &["--save-state", "state", "--save-at", "4e-9s"]));
    let restart = ["--probe", "v(x)", "--restart", "state"];
    assert!(output(deck.run("sim", &restart)).lines().count() > 1);
    for changed in [
        // Move the override to a different node or an identical parallel branch.
        source
            .replace("C1 x 0 1n ic=2", "C3 x 0 1n")
            .replace("C3 y 0 1n", "C1 y 0 1n ic=2"),
        source
            .replace("C4 x 0 1n", "C1 x 0 1n ic=2")
            .replacen("C1 x 0 1n ic=2", "C4 x 0 1n", 1),
        // A zero-capacitance model has no storage stamp. Only the bound
        // terminal indices distinguish these changes at the same ordinal.
        source.replace("C6 x 0", "C6 y 0"),
        source.replace("C6 x 0", "C6 x y"),
        source
            .replace("1n ic=2", "2n ic=2")
            .replace("C2 x 0 2n", "C2 x 0 1n"),
        source.replace("ic=1", "ic=1.5"),
    ] {
        deck.write("test.sp", &changed);
        let failed = deck.run("sim", &restart);
        let err = String::from_utf8_lossy(&failed.stderr);
        assert!(
            !failed.status.success() && failed.stdout.is_empty(),
            "{changed}"
        );
        assert!(
            err.contains("checkpoint startup mismatch")
                || err.contains("checkpoint circuit or configuration mismatch"),
            "{err}"
        );
    }
}

#[test]
fn uic_restart_rejects_untagged_and_name_only_checkpoints() {
    let source = "checkpoint
R1 x 0 1k
C1 x 0 1n ic=2
.meas tran initial find v(x) at=0
.tran 1n 10n uic";
    let deck = Deck::new(source);
    output(deck.run("sim", &["--save-state", "state", "--save-at", "4e-9s"]));
    let path = deck.0.join("state");
    let saved = fs::read(&path).unwrap();
    let start = saved.windows(10).position(|w| w == b"ZAMSSTART2").unwrap();
    let meas = saved.windows(9).position(|w| w == b"ZAMSMEAS2").unwrap();
    let measurements = &saved[meas..saved.len() - 8];
    // Recreate the V1 prefix for C1 without its four new binding words.
    let mut v1 = saved[start..meas - 4 * 8].to_vec();
    v1[..10].copy_from_slice(b"ZAMSSTART1");
    v1.extend(measurements);
    let dc = source.replace(" ic=2", "").replace(" uic", "");
    let plain = dc.replace(".meas tran initial find v(x) at=0\n", "");
    for (netlist, context) in [(source, v1.as_slice()), (&dc, measurements), (&plain, &[])] {
        // Keep both the context length and the outer ZAMSCKP checksum valid.
        let mut image = saved[..start - 8].to_vec();
        image.extend((context.len() as u64).to_le_bytes());
        image.extend(context);
        image.extend(zams_solve::fnv1a(zams_solve::FNV_OFFSET, &image).to_le_bytes());
        fs::write(&path, image).unwrap();
        deck.write("test.sp", netlist);
        let failed = deck.run("sim", &["--probe", "v(x)", "--restart", "state"]);
        let err = String::from_utf8_lossy(&failed.stderr);
        assert!(!failed.status.success() && failed.stdout.is_empty());
        assert!(
            err.contains("checkpoint startup mismatch")
                || err.contains("checkpoint circuit or configuration mismatch"),
            "{err}"
        );
    }
}

#[test]
fn temperature_sync_mixed_spice_inductors_use_scoped_tnom() {
    // At 85 C the two deltas are 50 and 25 C, giving factors 2.5 and 1.5.
    let deck = Deck::new(
        "scaled coils
I1 0 a AC 1
I2 0 b AC 1
L1 a 0 2.5m
L2 b 0 1.5m
.ac lin 3 1k 3k",
    );
    let response = |name, threads| {
        ["v(a)", "v(b)"].map(|probe| {
            output(deck.run_netlist(name, "ac", &["--probe", probe, "--threads", threads]))
        })
    };
    let expected = response("test.sp", "1");
    for (global, local) in [
        (
            "setup options temp=85 tnom=35",
            "simulator lang=spice\n.option TNOM = {ref}",
        ),
        (
            "simulator lang=spice\n.options temp=85 tnom=35",
            "setup options tnom=ref",
        ),
    ] {
        deck.write(
            "test.scs",
            &format!(
                "simulator lang=spectre
{global}
simulator lang=spectre
subckt coil (p) ref=60
{local}
simulator lang=spice
L2 p 0 1m tc1=.01 tc2=.0004
simulator lang=spectre
ends coil
X2 (b) coil
simulator lang=spice
I1 0 a AC 1
I2 0 b AC 1
L1 a 0 1m tc1=.01 tc2=.0004
.ac lin 3 1k 3k"
            ),
        );
        for threads in ["1", "20"] {
            assert_eq!(response("test.scs", threads), expected);
        }
    }
}

#[test]
fn uic_embedded_spice_inductors_apply_local_m_once_in_instance_scope() {
    let deck = Deck::new(
        "reference
R1 a 0 1k
R2 b 0 1k
L1 a 0 1m ic=4m
L2 b 0 0.5m ic=16m
.tran 10n 100n uic",
    );
    let args = ["--probe", "v(a),v(b)"];
    let expected = output(deck.run("sim", &args));
    for options in ["m={copies} ic={copies*1m}", "ic={copies*1m} m={copies}"] {
        deck.write(
            "test.scs",
            &format!(
                "simulator lang=spectre
R1 (a 0) resistor r=1k
R2 (b 0) resistor r=1k
simulator lang=spice
.subckt coil p copies=2
Lcoil p 0 l=2m {options}
.ends
X1 a coil
X2 b coil copies=4
.tran 10n 100n uic"
            ),
        );
        assert_eq!(output(deck.run_netlist("test.scs", "sim", &args)), expected);
    }
}

#[test]
fn uic_embedded_spice_inductor_evaluates_m_without_ic() {
    // Local m and the outer instance multiplicity both divide L once.
    let deck = Deck::new("reference\nI1 0 a 1m\nR1 a 0 1k\nL1 a 0 1m\n.tran 10n 50n uic");
    deck.write(
        "test.scs",
        "simulator lang=spectre
I1 (0 a) isource dc=1m
R1 (a 0) resistor r=1k
simulator lang=spice
.subckt coil p copies=3
L1 p 0 4m m={max(copies,1)}
.ends
X1 a coil copies=2 m=2
.tran 10n 50n uic",
    );
    let args = ["--probe", "v(a)"];
    assert_eq!(
        output(deck.run_netlist("test.scs", "sim", &args)),
        output(deck.run("sim", &args))
    );
}

#[test]
fn uic_mc_measures_initial_and_final_state_at_one_and_twenty_threads() {
    let body = "startup
.param seed={agauss(2,0.1,1)}
C1 x 0 1n
.ic v(x)={seed}
R1 x 0 1k
L1 y 0 1m ic={-seed/1000}
R2 y 0 1k
.meas tran vx find v(x) at=0
.meas tran il find i(l1) at=0
.tran 100n 1u 0 10n";
    let deck = Deck::new(body);
    let run = |workers, flag| {
        let mut args = vec![
            "--analysis",
            "tran",
            "--probe",
            "v(x),i(l1)",
            "--seed",
            "7",
            "--runs",
            "40",
            "--threads",
            workers,
        ];
        if flag {
            args.push("--uic");
        }
        output(deck.run("mc", &args))
    };
    let serial = run("1", true);
    assert_eq!(serial, run("20", true));
    deck.write("test.sp", &format!("{body} UIC"));
    assert_eq!(serial, run("1", false));
    assert_eq!(serial, run("20", false));
    assert_eq!(serial.lines().count(), 41);
    let mut seeds = Vec::new();
    for row in serial.lines().skip(1) {
        let [_, status, end_v, end_i, vx, il]: [&str; 6] =
            row.split(',').collect::<Vec<_>>().try_into().unwrap();
        assert_eq!(status, "ok", "{row}");
        let initial: f64 = vx.parse().unwrap();
        assert!(initial > 1. && initial < 3.);
        seeds.push(initial);
        close(il.parse().unwrap(), -initial * 1e-3, 1e-14);
        close(end_v.parse().unwrap(), initial * (-1f64).exp(), 3e-5);
        close(
            end_i.parse().unwrap(),
            -initial * 1e-3 * (-1f64).exp(),
            3e-8,
        );
    }
    assert!(seeds.windows(2).any(|w| w[0] != w[1]));
}

#[test]
fn uic_spectre_skipdc_and_mixed_control_share_startup_and_locate_conflicts() {
    let deck = Deck::new(
        "startup
C1 x 0 1n ic=2
L1 y 0 1m ic=-2m
R1 x 0 1k
R2 y 0 1k
.tran 100n 1u uic",
    );
    let args = ["--probe", "v(x),i(l1)"];
    let expected = output(deck.run("sim", &args));
    let circuit = "simulator lang=spectre
parameters seed=2
C1 (x 0) capacitor c=1n ic=seed
L1 (y 0) inductor l=1m ic=-2m
R1 (x 0) resistor r=1k
R2 (y 0) resistor r=1k";
    let write = |analysis| deck.write("test.scs", &format!("{circuit}\n{analysis}"));
    let run = |args: &[&str]| deck.run_netlist("test.scs", "sim", args);
    for analysis in [
        "tr tran step=100n stop=1u skipdc=YES",
        "simulator lang=spice\n.control\ntran 100n 1u\n+ uic\n.endc",
    ] {
        write(analysis);
        assert_eq!(output(run(&args)), expected);
    }
    write("tr tran step=100n stop=1u skipdc=no");
    let dc = output(run(&args));
    assert_eq!(dc.lines().count(), 11);
    for row in dc.lines().skip(1) {
        assert!(
            row.split(',')
                .skip(1)
                .all(|x| x.parse::<f64>().unwrap() == 0.),
            "{row}"
        );
    }
    let failed = run(&["--uic", "--probe", "v(x)"]);
    let error = String::from_utf8_lossy(&failed.stderr);
    assert!(!failed.status.success() && failed.stdout.is_empty());
    assert!(
        error.contains("test.scs:7:") && error.contains("--uic") && error.contains("skipdc=no"),
        "{error}"
    );
    write("tr tran step=100n stop=1u skipdc=maybe");
    let failed = run(&args);
    let error = String::from_utf8_lossy(&failed.stderr);
    assert!(!failed.status.success() && failed.stdout.is_empty());
    assert!(
        error.contains("test.scs:7:") && error.contains("skipdc"),
        "{error}"
    );
    // Native node ICs pass through the same scoped SPICE assignments.
    deck.write(
        "test.scs",
        &format!(
            "{}\nic x=seed\ntr tran step=100n stop=1u skipdc=yes",
            circuit.replace(" ic=seed", "")
        ),
    );
    assert_eq!(output(run(&args)), expected);
    deck.write(
        "test.scs",
        "simulator lang=spectre
R1 (x 0) resistor r=1k
R2 (y 0) resistor r=1k
simulator lang=spice
C1 x 0 c=1n ic=2
L1 y 0 l=1m ic=-2m
simulator lang=spectre
tr tran step=100n stop=1u skipdc=yes",
    );
    assert_eq!(output(run(&args)), expected);
    let failed = deck.run(
        "mc",
        &[
            "--analysis",
            "dc",
            "--uic",
            "--runs",
            "1",
            "--probe",
            "v(x)",
        ],
    );
    assert!(!failed.status.success() && failed.stdout.is_empty());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("--analysis tran"));
}

#[test]
fn startup_diagnostics_keep_warnings_off_stdout_and_errors_out_of_csv() {
    let deck = Deck::new("startup\nR1 out 0 1k\nC1 out 0 1n\n.ic v(out)=1\n.tran 1n 2n");
    let run = || deck.run("sim", &["--probe", "v(out)"]);
    let baseline = output(run());
    let body = "startup\nR1 out 0 1k\nC1 out 0 1n\n.ic v(out)=1\n.nodeset V(OUT)=0 v(out)=0";
    deck.write("test.sp", &format!("{body}\n.tran 1n 2n"));
    let seeded = run();
    let log = String::from_utf8_lossy(&seeded.stderr);
    assert_eq!(log.matches("warning:").count(), 1, "{log}");
    assert!(
        log.contains("test.sp:5: conflicting .ic and .nodeset for V(out)"),
        "{log}"
    );
    assert_eq!(output(seeded), baseline);

    for (card, reason) in [
        (".tran 1n 2n UiC UIC", "duplicate .tran UIC"),
        (".ic v(out)=2\n.tran 1n 2n", "conflicting .ic values"),
    ] {
        deck.write("test.sp", &format!("{body}\n{card}"));
        let failed = run();
        let log = String::from_utf8_lossy(&failed.stderr);
        assert!(
            !failed.status.success() && failed.stdout.is_empty(),
            "{log}"
        );
        assert!(log.contains(&format!("test.sp:6: {reason}")), "{log}");
        assert!(!log.contains("warning:"), "{log}");
    }
}

#[test]
fn dotted_initial_conditions_and_nodesets_resolve_in_their_instance() {
    let deck = Deck::new(
        "initial conditions
.subckt cell
R1 a.b 0 1k
C1 a.b 0 1n
.nodeset v(a.b)=8
.ic v(a.b)=3
.ends
X1 cell
.tran 1n 1n",
    );
    let csv = output(deck.run("sim", &["--probe", "v(x1.a.b)"]));
    let volts = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .next_back()
        .unwrap()
        .parse::<f64>()
        .unwrap();
    close(volts, 3. * (-1e-3_f64).exp(), 1e-8);
}

#[test]
fn pnoise_accepts_slow_decay_and_rejects_average_at_mesh_nyquist() {
    let deck = Deck::new("slow RC\nR1 out 0 1e14\nC1 out 0 1\n.tran .03125 1");
    let run = |hz| {
        deck.run(
            "pnoise",
            &[
                "--period",
                "1",
                "--method",
                "be",
                "--probe",
                "v(out)",
                "--frequency",
                hz,
                "--readout",
                "average",
            ],
        )
    };
    let critical = run("0.25");
    assert!(
        !critical.status.success()
            && String::from_utf8_lossy(&critical.stderr).contains("undecidable"),
        "{critical:?}"
    );
    deck.write(
        "test.sp",
        "slow stable RC\nR1 out 0 1e9\nC1 out 0 1\n.tran .03125 1",
    );
    output(run("0.25"));
    let alias = run("16");
    assert!(
        !alias.status.success() && String::from_utf8_lossy(&alias.stderr).contains("Nyquist"),
        "{alias:?}"
    );
}

#[test]
fn alter_subcircuit_replaces_a_selected_include() {
    let deck = Deck::new(
        "selected cell
.if 1
.include base.inc
.endif
X1 out cell
.alter direct replacement
.subckt cell p
V1 p 0 4
.ends
.alter included replacement
.if 1
.include other.inc
.endif
.alter unchanged",
    );
    deck.write("base.inc", ".subckt cell p\nV1 p 0 2\n.ends");
    deck.write("other.inc", ".subckt cell p\nV1 p 0 6\n.ends");
    for threads in ["1", "20"] {
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(out)", "--threads", threads])),
            "alter,v(out)\n0,2\n1,4\n2,6\n3,2\n"
        );
    }
}

#[test]
fn temperature_list_keeps_negative_corner_after_function() {
    let src = "rated corners
.param rated=125
.temp {min(rated,150)} -55
V1 out 0 {temper}";
    let deck = Deck::new(src);
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "temp,v(out)\n125,125\n-55,-55\n"
    );
    deck.write("test.sp", &src.replace("-55", "- 55"));
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "v(out)\n70\n"
    );
}

#[test]
fn guarded_alter_scalar_replaces_only_the_selected_temperature_list() {
    let deck = Deck::new(
        "guarded replacement
.temp 10 20
.if temper > 50
.param b=1
.else
.param b=2
.endif
.step param y list {b}
V1 out 0 {y+temp}
.alter hot
.if 1
.temp 85
.endif
.alter inherited
.if 0
.temp 90
.endif
.alter other
.if 1
.temp -40 -20
.endif",
    );
    for threads in ["1", "20"] {
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(out)", "--threads", threads])),
            "alter,temp,y,v(out)\n0,10,2,12\n0,20,2,22\n1,,1,86\n2,10,2,12\n2,20,2,22\n3,-40,2,-38\n3,-20,2,-18\n"
        );
    }
}

#[test]
fn selected_include_supplies_a_guarded_temperature_list() {
    let src = "included corners
.param enabled=1
.if enabled
.include corners.inc
.else
.include missing.inc
.endif
.step param gain list 1 2
V1 out 0 {temper*gain}";
    let deck = Deck::new(src);
    deck.write("corners.inc", ".param cold=-40\n.temp {cold} 25");
    for threads in ["1", "20"] {
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(out)", "--threads", threads])),
            "temp,gain,v(out)\n-40,1,-40\n-40,2,-80\n25,1,25\n25,2,50\n"
        );
    }
    deck.write(
        "test.sp",
        &src.replace(".if enabled", ".if gain==1")
            .replace("missing.inc", "other.inc"),
    );
    deck.write("other.inc", ".temp 30 40");
    let run = deck.run("dc", &["--probe", "v(out)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("conditional .temp list changes"));
}

#[test]
fn fixed_sweep_bounds_cannot_use_an_outer_step_default() {
    for (outer, inner, expected) in [
        (
            ".step param vdd list 1 3",
            ".step param vb {vdd/2} {vdd} {vdd/2}",
            ".step vb: range depends on .step-selected parameter vdd",
        ),
        (
            ".step param vdd list 1 3",
            ".step dec param vb 1 {alias} 2",
            ".step vb: range depends on .step-selected parameter vdd",
        ),
        (
            ".step param vdd list 1 3",
            ".step oct param vb 1 4 {VDD}",
            ".step vb: range depends on .step-selected parameter vdd",
        ),
        (
            ".step temp list 10 20",
            ".step lin param vb 0 100 {temper}",
            ".step vb: range depends on .step-selected parameter temp",
        ),
        (
            ".step param x list 1 3",
            ".temp {x*10} {x*20}",
            ".temp: list depends on .step-selected parameter x",
        ),
    ] {
        let deck = Deck::new(&format!(
            "dependent sweep
.param vdd=2 alias={{vdd*2}} vb=1 x=2
{outer}
{inner}
V1 out 0 {{vb}}"
        ));
        let run = deck.run("dc", &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(3), "{inner}: {run:?}");
        assert!(run.stdout.is_empty(), "{inner}: {run:?}");
        assert!(err.contains(&format!("test.sp:4: {expected}")), "{err}");
        assert!(err.contains("LIST"), "{err}");
    }
}

#[test]
fn dependent_step_lists_and_scalar_temperature_use_each_outer_point() {
    let deck = Deck::new(
        "dependent list
.param vdd=2 vb=1
.step param vdd list 1 3
.step param vb list {vdd/2} {vdd}
.temp {10*vdd}
V1 out 0 {vb+temper}",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "vdd,vb,v(out)\n1,0.5,10.5\n1,1,11\n3,1.5,31.5\n3,3,33\n"
    );
}

#[test]
fn mixed_scalar_and_list_temperatures_report_the_conflicting_card() {
    for (cards, location) in [
        (".temp 27 85\n.temp -40 125", "test.sp:3"),
        (".temp 27 85\n.temp 125", "test.sp:3"),
        (".temp 125\n.temp 27 85", "test.sp:3"),
        (".temp 27 85\n.include hot.inc", "hot.inc:1"),
        (".temp 27 85\n.if 1\n.temp 125\n.endif", "test.sp:4"),
    ] {
        let deck = Deck::new(&format!(
            "corners\n{cards}\nV1 out 0 {{temper}}\n.tran 1n 2n\n.assert v(out) max=100\n.end"
        ));
        deck.write("hot.inc", ".temp 125\n");
        let run = deck.run("sim", &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(3), "{cards}: {run:?}");
        assert!(
            err.contains(&format!("{location}: duplicate sweep axis temp")),
            "{err}"
        );
    }
}

#[test]
fn temperature_list_ignores_inactive_scalars_and_allows_alter_replacement() {
    let deck = Deck::new(
        "corners
V1 out 0 {temper}
.temp 27 85
.if 0
.temp 100
.endif
.alter new list
.temp -40 25
.alter scalar
.if 1
.temp 125
.endif
.end",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "alter,temp,v(out)\n0,27,27\n0,85,85\n1,-40,-40\n1,25,25\n2,,125\n"
    );
}

#[test]
fn temperature_list_in_selected_branch_sweeps_both_corners() {
    let src = "conditional corners
.param cold=1
.if cold
.temp -40 -20
.else
.temp 70 90
.endif
V1 out 0 {temper}";
    let deck = Deck::new(src);
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "temp,v(out)\n-40,-40\n-20,-20\n"
    );
    deck.write("test.sp", &src.replace("cold=1", "cold=0"));
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "temp,v(out)\n70,70\n90,90\n"
    );
    deck.write(
        "test.sp",
        &src.replace(".param cold=1", ".param cold=1\n.step param cold list 1 0"),
    );
    let run = deck.run("dc", &["--probe", "v(out)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("conditional .temp list changes"));
}

#[test]
fn temperature_list_uses_selected_parameter_declarations() {
    let source = "selected temperature list
.param a=3 b={a*2}
.temp {b} {b+5}
.if b==6
.param a=20
.else
.param a=10
.endif
V1 out 0 {a+temper}";
    for src in [
        source.to_owned(),
        source
            .replace(".temp", ".step param temp list")
            .replace(".param a=20", ".include hot.inc")
            .replace(".param a=10", ".include missing.inc"),
    ] {
        let deck = Deck::new(&src);
        deck.write("hot.inc", ".param a=20");
        for threads in ["1", "20"] {
            assert_eq!(
                output(deck.run("dc", &["--probe", "v(out)", "--threads", threads])),
                "temp,v(out)\n40,60\n45,65\n"
            );
        }
    }
}

#[test]
fn temperature_list_defers_unrelated_step_guards_and_checks_its_operands() {
    let src = "step guard
.param ambient=30
.temp {ambient} {ambient+10}
.step param enable list 0 1
.if enable
.param gain=2
.else
.param gain=1
.endif
V1 out 0 {temper*gain}";
    let deck = Deck::new(src);
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "temp,enable,v(out)\n30,0,30\n30,1,60\n40,0,40\n40,1,80\n"
    );
    let varying = Deck::new(&src.replace("gain=2", "gain=2 ambient=20"));
    let run = varying.run("dc", &["--probe", "v(out)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr)
        .contains("sweep axis depends on .step-selected temperature (ambient)"));
}

#[test]
fn selected_includes_supply_parameters_to_later_branches_and_alter() {
    let deck = Deck::new(
        "selected declarations
.param volts={level * 2}
.if 1
.include params.inc
.endif
.if level
.include source.inc
.else
.include missing.inc
.endif
.tran 1n 1n
.alter replace source
Vout out 0 9",
    );
    deck.write("params.inc", ".param level=3");
    deck.write("source.inc", "Vout out 0 {volts}");
    let csv = output(deck.run("sim", &["--probe", "v(out)"]));
    let values: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|row| row.rsplit(',').next().unwrap().parse().unwrap())
        .collect();
    assert_eq!(values, [6., 9.]);
}

#[test]
fn issue_1998_actimes_checks_motion_in_derivative_capacitors() {
    for (element, step) in [
        ("C1 out 0 C='1p*(1+v(out))'", "1n"),
        ("C1 out 0 C='1p*(1+v(out))'", "0.1n"),
        ("B1 out 0 I=1.8p*ddt(v(out))", "1n"),
        ("B1 out 0 I=1.8p*ddt(v(out))", "10p"),
    ] {
        let deck = Deck::new(&format!(
            "RC step
Vin in 0 DC 0.1 AC 1 PULSE(0.1 0.8 10n 1n 1n 1 2)
R1 in out 1k
{element}
.tran {step} 1u
.ac lin 1 100meg 100meg"
        ));
        let args = [
            "sim",
            "test.sp",
            "--probe",
            "v(out)",
            "--actimes",
            "0.3u,0.95u",
        ];
        let csv = String::from_utf8(crate::deterministic_cli(&deck.0, &args, 0)).unwrap();
        let gain = 1. / (std::f64::consts::TAU * 1e8 * 1e3 * 1.8e-12).hypot(1.);
        assert_eq!(csv.matches("reason_code=PASS").count(), 2);
        let rows: Vec<_> = csv.lines().filter(|s| s.starts_with("1e8,")).collect();
        assert_eq!(rows.len(), 2);
        for row in rows {
            close(row.split(',').nth(1).unwrap().parse().unwrap(), gain, 1e-12);
        }
        let early = deck.run("sim", &["--probe", "v(out)", "--actimes", "11n"]);
        assert_eq!(early.status.code(), Some(5), "{early:?}");
    }

    // The drift per print interval is only 0.1 nV and the current is
    // 0.18 pA, but the 0.1 V/s derivative is well above roundoff.
    let ramp = Deck::new(
        "slow drift
Vin in 0 AC 1 PWL(0 0.1 1 0.2)
R1 in out 1k
B1 out 0 I=1.8p*ddt(v(out))
.tran 1n 1u
.ac lin 1 100meg 100meg",
    );
    let run = ramp.run("sim", &["--probe", "v(out)", "--actimes", "0.3u"]);
    assert_eq!(run.status.code(), Some(5), "{run:?}");
}

#[test]
fn issue_1998_stbtimes_accepts_a_settled_variable_capacitor() {
    let deck = Deck::new(
        "unity-gain loop
Vin in 0 PWL(0 0 10n 0 11n 0.5)
G1 0 a in fb 1m
R1 a 0 100k
C1 a 0 C='10p*(1+0.1*v(fb))'
Vp a fb 0
.tran 1n 20u
.stb Vp dec 5 1k 1g",
    );
    let args = ["sim", "test.sp", "--stbtimes", "10u,19u"];
    let csv = String::from_utf8(crate::deterministic_cli(&deck.0, &args, 0)).unwrap();
    assert_eq!(csv.matches("settled=true").count(), 2, "{csv}");
}

#[test]
fn issue_1995_opaque_source_only_leaves_unprescribed_stress_unknown() {
    let src = "gate voltage limit
V1 g 0 PULSE(0 1.2 1n 0.1n 0.1n 2n 5n)
R1 g 0 1k
V2 a 0 1
B1 b 0 V='v(a)*v(a)'
R2 b 0 1k
.tran 10p 5n";
    let deck = Deck::new(src);
    let mut args = vec![
        "sim", "test.sp", "--soa", "--probe", "v(g)", "--limit", "1.25",
    ];
    let solo = crate::deterministic_cli(&deck.0, &args, 0);
    let peak = json::parse(std::str::from_utf8(&solo).unwrap());
    assert_eq!(peak["value"].number(), 1.2);
    assert!(matches!(peak["violated"], json::Json::False));
    args.extend(["--probe", "v(b)", "--limit", "1.25"]);
    let mixed = crate::deterministic_cli(&deck.0, &args, 5);
    let peaks = json::parse(std::str::from_utf8(&mixed).unwrap());
    assert!(matches!(peaks.array()[0]["violated"], json::Json::False));
    assert!(matches!(peaks.array()[1]["violated"], json::Json::Null));
    for (limit, exit) in [("1.25", 0), ("1.1", 1)] {
        deck.write("test.sp", &format!("{src}\n.assert v(g) max={limit}"));
        crate::deterministic_cli(&deck.0, &["sim", "test.sp", "--probe", "v(g)"], exit);
    }
}

#[test]
fn issue_1995_soa_keeps_a_behavioral_sine_peak_unresolved() {
    let deck = Deck::new("behavioral sine\nB1 p 0 V=sin(2*pi*(time+0.1234567))\n.tran 1 1");
    let args = [
        "sim", "test.sp", "--soa", "--probe", "v(p)", "--limit", "1.1",
    ];
    let output = crate::deterministic_cli(&deck.0, &args, 5);
    let peak = json::parse(std::str::from_utf8(&output).unwrap());
    assert!((0.9..1.1).contains(&peak["peak_abs"].number()));
    assert!(matches!(peak["violated"], json::Json::Null));
}

#[test]
fn soa_does_not_certify_indirect_conditional_peaks() {
    let deck = Deck::new("narrow threshold\nB1 p 0 V=sin(2*pi*(time+0.1234567))\nB2 out 0 V=if(V(p)>0.9999999999,10,0)\n.tran 1 1");
    let observed = output(deck.run("soa", &["--probe", "v(out)", "--limit", "5"]));
    assert!(!observed.contains("\"violated\":false"), "{observed}");
    let run = deck.run("soa", &["--probe", "v(out)", "--limit", "11"]);
    assert!(String::from_utf8_lossy(&run.stderr).contains("undecidable"));
    assert!(output(run).contains("\"violated\":null"));
}

#[test]
fn dependent_sources_are_ineligible_transfer_and_sweep_drives() {
    for (name, device) in [
        ("E1", "E1 out 0 in 0 2"),
        ("H1", "H1 out 0 V1 1"),
        ("B1", "B1 out 0 V=V(in)"),
    ] {
        for (command, analysis) in [
            ("tf", format!(".tf V(out) {name}")),
            ("tf", format!(".tf I({name}) V1")),
            ("dc", format!(".dc V1 0 1 1 {name} 0 1 1")),
            ("dc", format!(".dc {name} 0 1 1 V1 0 1 1")),
        ] {
            let d = Deck::new(&format!(
                "controlled\nV1 in 0 1\n{device}\nR1 out 0 1k\n{analysis}"
            ));
            let args: &[&str] = if command == "dc" {
                &["--probe", "v(out)"]
            } else {
                &[]
            };
            let run = d.run(command, args);
            assert!(
                !run.status.success()
                    && String::from_utf8_lossy(&run.stderr).contains("independent"),
                "{run:?}"
            );
        }
    }
}

#[test]
fn mixed_inactive_files_and_conditional_parasitic_pins() {
    let deck = Deck::new("simulator lang=spectre\nload (out 0) resistor r=1k\nsimulator lang=spice\n.if 0\n.include absent.inc\nV1 out 0 PWL FILE=absent.txt\n.else\n.include drive.inc\n.endif");
    deck.write("drive.inc", "V1 out 0 PWL FILE=wave.txt");
    deck.write("wave.txt", "0 3\n1 3");
    close(
        output(deck.run("dc", &["--probe", "v(out)"]))
            .lines()
            .nth(1)
            .unwrap()
            .parse()
            .unwrap(),
        3.,
        1e-12,
    );
    deck.write(
        "test.sp",
        "extraction\nV1 metal 0 1\n.if 0\nRload wrong 0 1k\n.else\n.include load.inc\n.endif",
    );
    deck.write("load.inc", "Rload metal 0 1k");
    deck.write(
        "pins.dspf",
        "*|NET metal 0\n*|I (load_end Rload p I 0 0 0)\nRwire metal load_end 1k",
    );
    close(
        output(deck.run(
            "dc",
            &["--probe", "v(load_end)", "--parasitics", "pins.dspf"],
        ))
        .lines()
        .nth(1)
        .unwrap()
        .parse()
        .unwrap(),
        0.5,
        1e-12,
    );
}

#[cfg(unix)]
#[test]
fn parallel_op_sweeps_native_instances() {
    let deck = Deck::new(
        "bias sweep
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0
Vd d 0 .2
Vg g 0 {bias}
.step param bias 0 1 .05
.op
.alter higher drain bias
Vd d 0 .4",
    );
    compile_mock_mos(&deck.0.join("mos.osdi"));
    for format in ["csv", "json"] {
        let run = |n| deck.formatted("op", &["--threads", n], format);
        let serial = run("1");
        let parallel = run("20");
        assert_eq!(parallel.stderr, serial.stderr);
        assert_eq!(serial_provenance(&output(parallel)), output(serial));
    }
}

#[test]
fn parallel_step_alter_matches_serial_tables_and_measurements() {
    let deck = Deck::new(
        "stepped filter
.step param r 1k 12k 1k
Vdrive in 0 DC 1 AC 2 90
Vsense in p 0
R1 p out {r}
R2 out 0 2k
C1 out 0 1n
.dc Vdrive 0 2 1
.ac lin 23 1k 23k
.noise v(out) Vdrive lin 23 1k 23k
.stb Vsense lin 23 1k 23k
.tf V(out) Vdrive
.meas dc bias find v(out) at=1
.meas ac amplitude find vm(out) at=1k
.alter second load
R2 out 0 500",
    );
    for (cmd, args) in [
        ("dc", &["--probe", "v(out)"][..]),
        ("ac", &["--probe", "v(out)"]),
        ("noise", &["--top-k", "2"]),
        ("stb", &[]),
        ("tf", &[]),
    ] {
        for format in ["csv", "json"] {
            let run = |n| deck.formatted(cmd, &[args, &["--threads", n]].concat(), format);
            let serial = run("1");
            let parallel = run("20");
            assert_eq!(parallel.stderr, serial.stderr, "{cmd} {format}");
            assert_eq!(
                serial_provenance(&output(parallel)),
                output(serial),
                "{cmd} {format}"
            );
        }
    }
}

#[test]
fn parallel_sweep_commits_through_the_first_failing_point() {
    let deck = Deck::new(
        "missing output on the first alternate
.step param r 1 24 1
V1 in 0 1
R1 in out {r}
R2 out 0 1
.tf V(out) V1
.alter first failure
.tf I(missing_first) V1
.alter later failure
.tf I(missing_later) V1",
    );
    let serial = deck.run("tf", &["--threads", "1"]);
    let parallel = deck.run("tf", &["--threads", "20"]);
    assert!(!parallel.status.success() && !serial.status.success());
    assert!(parallel.stdout.is_empty() && serial.stdout.is_empty());
    assert_eq!(parallel.stderr, serial.stderr);
    let diagnostic = String::from_utf8(parallel.stderr).unwrap();
    assert!(diagnostic.contains(".tf current output requires an independent voltage source"));
    assert_eq!(diagnostic.matches("sweep ").count(), 25);
}

#[test]
fn accepted_grid_restart_at_tstop_writes_an_empty_run() {
    let d = Deck::new("restart at tstop\nV1 out 0 1\n.tran 1n 10n\n.end");
    output(d.run("sim", &["--save-state", "state"]));
    output(d.run(
        "sim",
        &[
            "--restart",
            "state",
            "--probe",
            "v(out)",
            "--wave-grid",
            "accepted",
            "--wave-out",
            "suffix.zwf",
        ],
    ));
    let mut wave =
        zams_cli::zwf::Reader::open(fs::File::open(d.0.join("suffix.zwf")).unwrap()).unwrap();
    assert_eq!(wave.labels(), ["time_s", "v(out)"]);
    assert_eq!(wave.run_count(), 1);
    assert_eq!(wave.rows(), 0);
    assert_eq!(wave.run_rows(0).unwrap(), 0..0);
    assert_eq!(wave.time_window(0, 0., 1.).unwrap(), 0..0);
    assert_eq!(wave.min_max(1, 0..0).unwrap(), None);
    assert!(wave.run_rows(1).is_err());
}

#[test]
fn sky130_tt_reports_the_unbundled_cell_at_its_include_line() {
    let d = Deck::new("SKY130 TT\n.lib models/sky130.lib.spice tt\n.end");
    fs::create_dir(d.0.join("models")).unwrap();
    fs::create_dir_all(d.0.join("cells/nfet_01v8")).unwrap();
    // The first two includes and their line numbers are from the actual TT section.
    d.write(
        "models/sky130.lib.spice",
        include_str!("../pdk/sky130.lib.spice"),
    );
    d.write(
        "cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice",
        "* bundled cell",
    );
    let run = d.run("dc", &["--probe", "v(in)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert_eq!(run.status.code(), Some(3), "{err}");
    assert!(run.stdout.is_empty());
    let missing =
        d.0.join("cells/nfet_01v8_lvt/sky130_fd_pr__nfet_01v8_lvt__tt.corner.spice");
    let cause = zams_api::clean_canonicalize(&missing).unwrap_err();
    assert_eq!(cause.kind(), std::io::ErrorKind::NotFound);
    assert!(
        err.contains("sky130.lib.spice:21: cannot open include")
            && err.contains("nfet_01v8_lvt__tt.corner.spice")
            && err.contains(&cause.to_string()),
        "{err}"
    );
}

#[test]
fn pdk_includes_select_parameters_and_models_in_each_instance() {
    let d = Deck::new(
        "local PDK library
.include models/cells.lib
X1 a cell nx=1
X2 b cell nx=2
Vd1 p1 0 0.2
Vd2 p2 0 0.2
Xda p1 junction a=1
Xdb p2 junction a=3
.temp 27 37
.option tnom=27",
    );
    fs::create_dir(d.0.join("models")).unwrap();
    d.write(
        "models/cells.lib",
        ".subckt cell out nx=1
.include values.inc
Itest 0 out 1
R1 out 0 R = 'gain + 1' TC1={0.01} TC2=1m
.ends
.subckt junction pin a=1
.include diode.inc
D1 pin 0 local area={a}
.ends",
    );
    d.write(
        "models/values.inc",
        ".if (nx > 1 || nx == 0 && temper < 30)
.param gain=pow(nx, 3)
.else
.param gain={int(-2.9) + 4}
.endif
.if 0
.param gain={undefined}
.include missing.lib
.endif",
    );
    d.write(
        "models/diode.inc",
        ".model local d(is={1e-15 * (temper + 273) / 300})",
    );
    let probe = |probe| {
        let csv = output(d.run("dc", &["--probe", probe]));
        csv.lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().1.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let (v1, v2, i1, i2) = (
        probe("v(a)"),
        probe("v(b)"),
        probe("i(vd1)"),
        probe("i(vd2)"),
    );
    assert_eq!(v1.len(), 2);
    for (index, factor) in [1., 1.2].into_iter().enumerate() {
        close(v1[index], 3. * factor, 1e-10);
        close(v2[index], 9. * factor, 1e-10);
        // Only the junction current scales with area. Both shunts see 0.2 V.
        let shunt = 1e-12 * 0.2;
        close((i2[index] + shunt) / (i1[index] + shunt), 3., 1e-8);
    }
}

#[test]
fn named_capacitance_and_temperature_expressions_reach_the_solver() {
    let d = Deck::new(
        "capacitance
.param k={pow(2, int(2.8))}
V1 in 0 AC 1
R1 in out R=1
C1 out 0 C = {k / (2 * pi * temper)}
.option temp=40",
    );
    let csv = output(d.run(
        "ac",
        &["--source", "V1", "--start", "10", "--probe", "v(out)"],
    ));
    let row: Vec<f64> = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    close(row[1], 0.5, 1e-12);
    close(row[2], -0.5, 1e-12);
}

#[test]
fn inactive_include_preserves_forward_parameter_binding_in_later_guards() {
    let d = Deck::new("");
    for (early, final_value, expected) in [(1, 3, 1), (3, 1, 0)] {
        for prefix in ["", ".if (0)\n.include unused.inc\n.endif"] {
            d.write(
                "test.sp",
                &format!(
                    "forward parameter
{prefix}
.param bot={early}k
.if (bot>2k)
V1 out 0 1
.else
V1 out 0 0
.endif
.param bot={final_value}k
R1 out 0 {{bot}}"
                ),
            );
            assert_eq!(
                output(d.run("dc", &["--probe", "v(out)"])),
                format!("v(out)\n{expected}\n")
            );
        }
    }
}

#[test]
fn unrelated_active_parameter_preserves_forward_binding_in_later_guards() {
    let d = Deck::new(
        "forward parameter
.if 1
.param unrelated=1
.endif
.param bot=1k
.if bot>2k
V1 out 0 1
.else
V1 out 0 0
.endif
.param bot=3k
R1 out 0 {bot}",
    );
    assert_eq!(output(d.run("dc", &["--probe", "v(out)"])), "v(out)\n1\n");
}

#[test]
fn conditional_params_refresh_guard_dependencies_and_preserve_instance_overrides() {
    let d = Deck::new(
        "guarded declarations
.subckt load p k=1
.param twice=2*k
.if twice==2
.param k=3
.endif
.if twice==6
.param r=pow(k,2)
.else
.param r=twice
.endif
R1 p 0 {r}
.ends
X1 a load
X2 b load k=5
I1 0 a pow(1, 2)
I2 0 b int(1.9)
Bdiff out 0 V=v(b)-v(a)",
    );
    assert_eq!(output(d.run("dc", &["--probe", "v(out)"])), "v(out)\n1\n");
}

#[test]
fn default_temper_and_hbt_expression_in_a_model_continuation() {
    let d = Deck::new(
        "HBT temperature law
V1 a 0 0.1
D1 a 0 scaled
.param scale=1
.model scaled d
+ is='2.08e-13 * ((temper+273)/300)**0.7 * scale'",
    );
    let csv = output(d.run("dc", &["--probe", "i(v1)"]));
    let current: f64 = csv.lines().nth(1).unwrap().parse().unwrap();
    let vt = 1.380649e-23 / 1.602176634e-19 * 300.15;
    close(
        current,
        -2.08e-13 * f64::exp_m1(0.1 / vt) - 1e-12 * 0.1,
        1e-17,
    );
}

#[cfg(unix)]
fn compile_router_model(deck: &Deck, descriptor: &str) -> String {
    let cli = Path::new(env!("CARGO_MANIFEST_DIR"));
    let library = format!("{descriptor}.osdi");
    let status = Command::new("cc")
        .args(["-shared", "-fPIC", "-O2", "-I"])
        .arg(cli.join("../zams-osdi/tests/osdi_mock"))
        .arg(format!("-DMODEL_NAME=\"{descriptor}\""))
        .arg(cli.join("tests/pdk/router_model.c"))
        .arg("-o")
        .arg(deck.0.join(&library))
        .status()
        .unwrap();
    assert!(status.success());
    library
}

#[cfg(unix)]
#[test]
fn direct_osdi_bin_passes_supported_bounds_to_descriptor() {
    let deck = Deck::new("");
    let library = compile_router_model(&deck, "bsimbulk");
    // The descriptor accepts only lmin of the four selection bounds.
    for min in [1, 2] {
        deck.write(
            "test.sp",
            &format!(
                "direct descriptor
pre_osdi {library}
Vd d 0 1
M1 d 0 0 0 mod.1
.model mod.1 bsimbulk type=1 binunit=1 vgs_max=3 lmin={min} lmax=4 wmin=1 wmax=4"
            ),
        );
        let csv = output(deck.run("dc", &["--probe", "i(vd)"]));
        let amps = csv.lines().nth(1).unwrap().parse().unwrap();
        close(amps, -(10. + 1. + 1. + 3. + f64::from(min)), 1e-10);
        deck.write(
            "bin.scs",
            &format!(
                "simulator lang=spectre
vd (d 0) vsource dc=1
n1 (d 0 0 0) mod.1
model mod.1 bsimbulk type=1 binunit=1 vgs_max=3 lmin={min} lmax=4 wmin=1 wmax=4
op1 dc"
            ),
        );
        let spectre =
            output(deck.run_netlist("bin.scs", "dc", &["--probe", "i(vd)", "--osdi", &library]));
        assert_eq!(spectre, csv);
    }
}

#[cfg(unix)]
#[test]
fn router_binds_loaded_descriptor_parameters_and_aliases() {
    let deck = Deck::new("");
    for (descriptor, level, kind, polarity) in [
        ("bsim4_ecl", "54", "pmos", -1.),
        ("bsim4va", "54", "nmos", 1.),
        ("bsimbulk", "77", "nmos", 1.),
        ("vbic13_4t", "9", "pnp", -1.),
    ] {
        let library = compile_router_model(&deck, descriptor);
        let device = if kind == "pnp" {
            "Q1 d 0 0 0 bin.1"
        } else {
            "M1 d 0 0 0 bin.1"
        };
        let source = format!("routed {kind}\npre_osdi {library}\nVd d 0 1\n{device}\n.model bin.1 {kind}(level={level} version=1.2.3 binunit=1 vgs_max=3 vbe_max=88 lmin=2 lmax=4 wmin=1 wmax=4)");
        // The PDK can declare an unused family with a separate library.
        let source = format!("{source}\n.model unused nmos level=72");
        deck.write("test.sp", &source);
        let amps = |out: Output| output(out).lines().nth(1).unwrap().parse::<f64>().unwrap();
        let dc = || deck.run("dc", &["--probe", "i(vd)"]);
        if descriptor == "bsim4va" {
            for card in [
                &source,
                &format!(
                    "legacy\npre_osdi {library}\nVd d 0 1\nN1 d 0 0 0 dut\n.model dut bsim4va"
                ),
            ] {
                deck.write("test.sp", card);
                let out = dc();
                let error = String::from_utf8_lossy(&out.stderr);
                assert!(
                    !out.status.success()
                        && error.contains("legacy bsim4va")
                        && error.contains("bsim4_ecl.osdi"),
                    "{error}"
                );
            }
            continue;
        }
        close(amps(dc()), -(10. + polarity + 1. + 3. + 2.), 1e-10);
        deck.write(
            "test.sp",
            &source.replace("vgs_max=3", "vgs_max=3 soa_limit=5"),
        );
        close(amps(dc()), -(10. + polarity + 1. + 5. + 2.), 1e-10);
        if descriptor == "bsim4_ecl" {
            deck.write("test.sp", &source.replace("binunit=1", "binunit=2"));
            close(amps(dc()), -(10. + polarity + 2. + 3. + 2.), 1e-10);
            deck.write(
                "test.sp",
                &source.replace("binunit=1", "binunit=1 lintnoi=-1e-7"),
            );
            close(amps(dc()), -(10. + polarity + 1. + 3. + 2.), 1e-10);
            let commands: &[(&str, &[&str])] = &[
                ("dc", &["--probe", "i(vd)"]),
                ("op", &[]),
                ("gm-id", &["--instance", "m1"]),
                (
                    "mc",
                    &[
                        "--probe", "i(vd)", "--source", "Vd", "--mean", "1", "--sigma", ".1",
                        "--runs", "2",
                    ],
                ),
                ("sim", &["--probe", "i(vd)"]),
                ("ac", &["--probe", "i(vd)", "--source", "Vd"]),
                ("stb", &[]),
                ("tf", &[]),
                ("sens", &[]),
            ];
            let circuit = format!(
                "{source}
.dc Vd 1 2 1
.tran 1n 2n
.ac lin 1 1 1
.tf v(d) Vd
.sens v(d)
Rp p 0 1k
Rn n 0 2k
Cf p n 1u
Vprobe p n 0
.stb Vprobe dec 1 1 1g"
            );
            deck.write("test.sp", &circuit);
            let baseline: Vec<_> = commands
                .iter()
                .map(|(cmd, flags)| output(deck.run(cmd, flags)))
                .collect();
            deck.write(
                "test.sp",
                &circuit.replace("binunit=1", "binunit=1 lintnoi=-1e-7"),
            );
            for ((cmd, flags), expected) in commands.iter().zip(baseline) {
                assert_eq!(output(deck.run(cmd, flags)), expected, "{cmd}");
            }
            deck.write(
                "test.sp",
                &circuit.replace("binunit=1", "lintnoi_typo=-1e-7"),
            );
            let noise = deck.run("noise", &[]);
            assert!(
                !noise.status.success()
                    && String::from_utf8_lossy(&noise.stderr).contains("lintnoi_typo")
            );
            deck.write("map.json", r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"sense","node":"d"}]}}}"#);
            for (card, flags) in [
                ("", vec!["--noise-fmax", "1meg"]),
                (".trannoise fmax=1meg", vec![]),
            ] {
                deck.write(
                    "test.sp",
                    &format!(
                        "{}\n{card}",
                        circuit.replace("binunit=1", "binunit=1 lintnoi_typo=-1e-7")
                    ),
                );
                let out = deck.run("cosim", &[&["--connect", "map.json"][..], &flags].concat());
                assert!(
                    !out.status.success()
                        && String::from_utf8_lossy(&out.stderr).contains("lintnoi_typo"),
                    "{out:?}"
                );
            }
        }
        for operand in ["88", "{undefined_limit}"] {
            deck.write(
                "test.sp",
                &source.replace("vbe_max=88", &format!("typo_max={operand}")),
            );
            let run = dc();
            let warnings = String::from_utf8_lossy(&run.stderr);
            assert!(warnings.contains("test.sp:5"), "{warnings}");
            assert_eq!(warnings.matches("model parameter typo_max").count(), 1);
            close(amps(run), -(10. + polarity + 1. + 3. + 2.), 1e-10);
        }
        deck.write(
            "test.sp",
            &source.replace("vbe_max=88", "typo_max=88 TYPO_MAX=90"),
        );
        let failure = dc();
        let err = String::from_utf8_lossy(&failure.stderr);
        assert!(
            !failure.status.success() && err.contains("test.sp:5") && err.contains("typo_max"),
            "{err}"
        );
        deck.write(
            "test.sp",
            &source.replace(&format!("pre_osdi {library}"), ""),
        );
        let failure = dc();
        let err = String::from_utf8_lossy(&failure.stderr);
        let expected = if descriptor == "bsim4_ecl" {
            // The native fallback validates the version before routing parameters.
            "unsupported BSIM4 version=1.2.3, expected 4.0 through 4.8.x".to_owned()
        } else {
            format!("requires loaded OSDI descriptor {descriptor}")
        };
        assert!(
            !failure.status.success() && err.contains(&expected),
            "{err}"
        );
    }
}

#[test]
fn mc_resamples_deck_parameters_by_trial_and_replays_across_workers() {
    let deck = Deck::new("sampled supply\n.param die={agauss(2,1,1)}\nV1 out 0 {die}\nR1 out 0 1k");
    let run = |threads| {
        output(deck.run(
            "mc",
            &[
                "--probe",
                "v(out)",
                "--seed",
                "7",
                "--runs",
                "12",
                "--threads",
                threads,
            ],
        ))
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    let mut rows = serial.lines();
    assert_eq!(rows.next(), Some("run,v(out)"));
    let readings: Vec<_> = rows.map(|row| row.split_once(',').unwrap().1).collect();
    assert_eq!(readings.len(), 12);
    assert!(readings.windows(2).all(|p| p[0] != p[1]));
    let dc = output(deck.run("dc", &["--probe", "v(out)", "--param-seed", "7"]));
    assert_eq!(dc.lines().last().unwrap(), readings[0]);
}

#[test]
fn deferred_library_and_include_set_the_active_temperature() {
    let deck = Deck::new(
        "temperature from selected library
.step param hot list 0 1
R1 out 0 {temper} tc1=.1
I1 0 out 1
.if hot
.lib corners.lib hot
.else
.include cool.inc
.endif",
    );
    deck.write("corners.lib", ".lib hot\n.include hot.inc\n.endl hot");
    deck.write("hot.inc", ".options tnom=30 temp=40");
    deck.write("cool.inc", ".temp 20\n.option tnom=20");
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "hot,v(out)\n0,20\n1,80\n"
    );
}

#[test]
fn poly_coefficients_draw_independently_and_replay_by_seed() {
    let deck = Deck::new(
        "POLY draws
Vin in 0 -1
Eout out 0 POLY(1) in 0 {agauss(0,1,1)} {agauss(0,1,1)}",
    );
    // At -1 the output is P0 - P1, which vanishes if both draws share a key.
    let run = |seed| output(deck.run("dc", &["--probe", "v(out)", "--param-seed", seed]));
    let first = run("7");
    assert_ne!(first.lines().last().unwrap().parse::<f64>().unwrap(), 0.);
    assert_eq!(first, run("7"));
    assert_ne!(first, run("8"));
}

#[test]
fn pwl_ac_magnitude_and_phase_have_independent_repeatable_draws() {
    let deck =
        Deck::new("ac draws\nVwave out 0 PWL FILE=wave.txt AC {agauss(20,1,1)} {agauss(20,1,1)}");
    deck.write("wave.txt", "0 2\n1 3");
    let args = ["--probe", "v(out)", "--start", "1", "--param-seed", "73"];
    let ac = output(deck.run("ac", &args));
    assert_eq!(ac, output(deck.run("ac", &args)));
    let readings: Vec<f64> = ac
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    let mag = readings[1].hypot(readings[2]);
    let phase = readings[2].atan2(readings[1]).to_degrees();
    assert!((mag - phase).abs() > 1e-10, "{ac}");
}

#[test]
fn mc_with_step_and_alter_replays_all_trials_under_one_thread_budget() {
    let deck = Deck::new("nested MC\n.step param gain list 1 2\n.param v={agauss(1,.1,1)}\nV1 out 0 {gain*v}\n.alter second\nV1 out 0 {2*gain*v}");
    let run = |threads| {
        deck.run(
            "mc",
            &["--probe", "v(out)", "--runs", "21", "--threads", threads],
        )
    };
    let serial = output(run("1"));
    assert_eq!(serial.lines().count(), 1 + 4 * 21);
    assert_eq!(serial, output(run("20")));
    assert!(String::from_utf8_lossy(&run("0").stderr).contains("--threads"));
}

#[test]
fn table_extraction_binds_sense_pins_and_preserves_parameters() {
    let d = Deck::new("");
    d.write("pins.spef", "*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 KOHM\n*C_UNIT 1 FF\n*D_NET b 0\n*CONN\n*P b I\n*I Eout:cn I\n*I Rload:p I\n*RES\n1 b Eout:cn 1\n2 Eout:cn Rload:p 1\n*END\n");
    for control in ["TABLE = { V(a, b) }", "TABLE 'V(a, b)'", "a b TABLE"] {
        let deck = format!(
            "table pins\n.param top=4\nVa a 0 4\nVb b 0 3\n\
             Eout out 0 {control} = ((0,0)({{top}},{{top + 2}})) INTERP = pChIp\nRload b 0 1k"
        );
        d.write("test.sp", &deck);
        let csv = output(d.run("dc", &["--probe", "v(out)", "--parasitics", "pins.spef"]));
        // The extracted return is at 2 V. The midpoint of this cubic is 3 V.
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 3., 1e-12);
    }
    for (law, expected) in [
        ("td = {2p + 1p} TABLE = { V(a, b) } = (0,0) (4,8)", 4.),
        ("TD=3p POLY(1) (a,b) 0 3", 6.),
        ("tD = 3p a b 4", 8.),
    ] {
        d.write(
            "test.sp",
            &format!("leading delay\nVa a 0 4\nVb b 0 3\nEout out 0 {law}\nRload b 0 1k"),
        );
        let csv = output(d.run("dc", &["--probe", "v(out)", "--parasitics", "pins.spef"]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            expected,
            1e-10,
        );
    }
    d.write(
        "test.sp",
        "table pins\nVa a 0 4\nVb b 0 3\nEout out 0 TABLE {2*v(a,b)} (0,0) (4,6)\nRload b 0 1k",
    );
    let run = d.run("dc", &["--probe", "v(out)", "--parasitics", "pins.spef"]);
    assert!(
        !run.status.success()
            && String::from_utf8_lossy(&run.stderr).contains("unknown extraction pin eout:cn")
    );
}

#[test]
fn extracted_transmission_line_binds_far_port_pins() {
    let d = Deck::new(
        "line pins\nV1 a 0 1\nT1 a 0 b ret z0=50 td=1n\nRload b ret 100\nVret ret 0 0\n.end",
    );
    d.write("line.dspf", "*|NET b 0\n*|I (tap_b T1 3 I 0 0 0)\nRwire b tap_b 100\n*|NET ret 0\n*|I (tap_ret T1 4 I 0 0 0)\nRreturn ret tap_ret 100\n");
    let csv = output(d.run("dc", &["--probe", "v(b)", "--parasitics", "line.dspf"]));
    close(csv.lines().nth(1).unwrap().parse().unwrap(), 1. / 3., 1e-10);
}

#[test]
fn xf_inherits_ac_table_rows_only_with_the_ac_grid() {
    let circuit = include_str!("../../../../tests/fixtures/issues/1179/data.sp");
    let d = Deck::new(circuit);
    for args in [
        &["--probe", "v(out)"][..],
        &["--probe", "v(out)", "--start", "1k"],
    ] {
        let csv = output(d.run("xf", args));
        assert!(csv.starts_with("tbl,rt,frequency_hz,"));
        assert_eq!(
            csv.lines().skip(1).collect::<Vec<_>>(),
            [
                r#"0,1000,1000,"v1","V/V",0.5,0,0.5,0"#,
                r#"1,3000,1000,"v1","V/V",0.75,0,0.75,0"#,
            ]
        );
    }
    let json = json::parse(&output(
        d.run("xf", &["--probe", "v(out)", "--start", "1k", "--json"]),
    ));
    let table = &json["runs"].array()[0]["table"];
    assert_eq!(table["total_rows"].number(), 2.);
    let rows = table["rows"].array();
    assert_eq!(rows[0].array()[5].number(), 0.5);
    assert_eq!(rows[1].array()[5].number(), 0.75);
    d.write(
        "test.sp",
        &circuit.replace(".end\n", ".XF v(out) lin 1 4k 4k\n.end\n"),
    );
    let csv = output(d.run("xf", &[]));
    assert!(csv.starts_with("frequency_hz,"));
    assert_eq!(csv.lines().count(), 2);
    assert!(csv.lines().nth(1).unwrap().starts_with("4000,"));
}

#[test]
fn xf_unit_drives_are_complex_differential_and_reproducible() {
    let spice = "XF\nVin in ref 0 AC 3 19\nIs out 0 0 AC 2 -31\nVref ref 0 1\nR1 in out 1k\nC1 out ref 1u\n.xf V(out, ref) lin 41 0 1000";
    let spectre = "simulator lang=spectre\nVin (in ref) vsource dc=0 mag=7\nIs (out 0) isource dc=0\nVref (ref 0) vsource dc=1\nR1 (in out) resistor r=1k\nC1 (out ref) capacitor c=1u\ntransfer (out ref) xf start=0 stop=1000 lin=40";
    let d = Deck::new(spice);
    let run = |threads, format| {
        serial_provenance(&output(d.formatted("xf", &["--threads", threads], format)))
    };
    for format in ["csv", "json"] {
        d.write("test.sp", spice);
        let expected = run("1", format);
        assert_eq!(expected, run("20", format));
        d.write(
            "test.sp",
            &spice
                .replace("AC 3 19", "AC 0")
                .replace("AC 2 -31", "AC 30 42"),
        );
        assert_eq!(expected, run("20", format));
        d.write("test.sp", spectre);
        assert_eq!(expected, run("1", format));
        assert_eq!(expected, run("20", format));
        if format == "csv" {
            let mut rows = expected.lines();
            assert_eq!(
                rows.next(),
                Some("frequency_hz,source,units,real,imag,magnitude,phase_deg")
            );
            for i in 0..=40 {
                let hz = f64::from(i) * 25.;
                let wrc = std::f64::consts::TAU * hz * 1e-3;
                for (name, unit, gain) in [
                    ("is", "V/A", -1000.),
                    ("vin", "V/V", 1.),
                    ("vref", "V/V", 0.),
                ] {
                    let row: Vec<_> = rows.next().unwrap().split(',').collect();
                    assert_eq!(
                        (row[1].trim_matches('"'), row[2].trim_matches('"')),
                        (name, unit)
                    );
                    let re = gain / (1. + wrc * wrc);
                    let im = -re * wrc;
                    close(row[0].parse().unwrap(), hz, 1e-10);
                    for (v, want) in row[3..6].iter().zip([re, im, re.hypot(im)]) {
                        close(v.parse().unwrap(), want, 1e-10);
                    }
                    if gain != 0. && i != 0 {
                        close(row[6].parse().unwrap(), im.atan2(re).to_degrees(), 1e-10);
                    }
                }
            }
            assert!(rows.next().is_none());
        }
    }
}

#[test]
fn extracted_ltra_binds_both_differential_ports() {
    let d = Deck::new("cable\nV1 a 0 1\nVref ret 0 0.2\nO1 (a 0 b ret) cable\n.model cable LTRA (r=10 l=250n c=100p len=1)\nRload b ret 100");
    d.write("cable.dspf", "*|NET a 0\n*|I (tap_a O1 1 I 0 0 0)\nR1 a tap_a 20\n*|NET b 0\n*|I (tap_b O1 3 I 0 0 0)\nR2 tap_b b 30\n*|NET ret 0\n*|I (tap_ret O1 4 I 0 0 0)\nR3 tap_ret ret 40\n");
    let csv = output(d.run("dc", &["--probe", "v(b)", "--parasitics", "cable.dspf"]));
    close(
        csv.lines().nth(1).unwrap().parse().unwrap(),
        0.2 + 100. / 200.,
        1e-10,
    );
}

#[test]
fn extracted_coupled_mtl_far_terminal_matches_explicit_wiring() {
    let deck = "coupled line
Vsrc s 0 AC 1
Rs s a 50
O1 (a 0 b 0 x 0 y 0) feed
R1 b 0 50
R2 x 0 50
R3 y 0 50
.model feed MTL(len=1 r11=10 r12=2 r22=14 l11=250n l12=40n l22=310n c11=110p c12=-8p c22=90p)
.ac lin 1 10meg 10meg";
    let d = Deck::new(deck);
    let probe = ["--probe", "v(x)"];
    let bare = output(d.run("ac", &probe));
    d.write(
        "taps.dspf",
        "*|NET x 0\n*|I (tap_x O1 5 I 0 0 0)\nR1 x tap_x 20\n",
    );
    let extracted = output(d.run("ac", &[probe, ["--parasitics", "taps.dspf"]].concat()));
    d.write(
        "test.sp",
        &(deck.replace("b 0 x 0", "b 0 tap_x 0") + "\nRtap x tap_x 20"),
    );
    assert_ne!(extracted, bare);
    assert_eq!(extracted, output(d.run("ac", &probe)));
}

#[test]
fn xf_uses_the_requested_ltra_fit_band() {
    let cable = "cable\nV1 a 0 DC 1 AC 1\nRsrc a near 50\nO1 near 0 far 0 line\n.model line LTRA (r=10 l=250n c=100p len=1)\nRload far 0 50";
    let d = Deck::new(&format!("{cable}\n.ac lin 1 600meg 600meg"));
    let ac = output(d.run("ac", &["--probe", "v(far)"]));
    let ac: Vec<_> = ac.lines().nth(1).unwrap().split(',').collect();
    // The XF override and the AC card both request the transfer at 600 MHz.
    d.write("test.sp", &format!("{cable}\n.xf v(far) lin 1 1meg 1meg"));
    let xf = output(d.run("xf", &["--start", "6e8"]));
    let xf: Vec<_> = xf.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(xf[0], ac[0]);
    for (unit_drive, transfer) in ac[1..3].iter().zip(&xf[3..5]) {
        close(
            unit_drive.parse().unwrap(),
            transfer.parse().unwrap(),
            1e-10,
        );
    }
}

#[test]
fn behavioral_resistor_noise_uses_bias_resistance_and_operating_temperature() {
    // A 0.5 mA bias gives the voltage-dependent R a 1 V drop. Its DC
    // resistance is 2 kΩ, but its small-signal resistance is 4 kΩ.
    for (value, resistance, differential) in [
        ("r='1k*(1+v(out,in))'", 2000., 4000.),
        ("r='1k*(1-1k*i(Vctrl))' tc1=0.01", 3600., 3600.),
        ("'1k*(1-1k*i(Vctrl))'", 3000., 3000.),
    ] {
        let d = Deck::new(&format!("noise\nVdrive in 0 dc 0 ac 1\nVctrl ctrl 0 2\nIctrl ctrl 0 2m\nIload 0 out 0.5m\nR1 out in {value}\n.temp 47\n.options tnom=27\n.noise v(out) Vdrive lin 1 1k 1k"));
        let expected = (4. * 1.380649e-23 * 320.15 / resistance) * differential * differential;
        for args in [&[][..], &["--top-k", "1"]] {
            let csv = output(d.run("noise", args));
            let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
            close(row[1].parse::<f64>().unwrap() / expected, 1., 1e-7);
        }
    }
}

#[test]
fn behavioral_resistor_converges_from_nonpositive_supply_guesses_silently() {
    for expr in ["1k*(v(ctrl)-1)", "500*v(ctrl)"] {
        let d = Deck::new(&format!(
            "gated resistor\nVctrl ctrl 0 2\nVdrive in 0 1\nR1 in out r='{expr}'\nRload out 0 1k"
        ));
        let run = d.run("dc", &["--probe", "v(out)"]);
        assert!(
            run.stderr.is_empty(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        close(
            output(run).lines().nth(1).unwrap().parse().unwrap(),
            0.5,
            1e-10,
        );
    }
}

#[test]
fn behavioral_resistor_rejects_late_negative_states() {
    for (cmd, source, analysis) in [
        ("dc", "1", ".dc Vctrl 1 -1 -2"),
        ("dc", "1", ".dc Vctrl 1 -1 -2 Vother 1 2 1"),
        ("sim", "pwl(0 1 1n -1)", ".tran 1n 2n"),
        ("hb", "sin(1 2 1k)", ".hb 1k 3"),
    ] {
        // Zero voltage across the resistor keeps the electrical solution exact
        // even when its independently driven resistance crosses zero.
        let d = Deck::new(&format!(
            "late invalid R\nVctrl ctrl 0 {source}\nVother out 0 1\nRbad out out r='1k*v(ctrl)'\n{analysis}"
        ));
        let run = d.run(cmd, &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success()
                && err.contains("rbad: behavioral resistance must be finite and positive"),
            "{cmd}: {err}"
        );
    }
}

#[test]
fn dc_failure_diagnoses_supply_control_after_a_valid_starting_guess() {
    let d = Deck::new(
        "cancelled load\nVctrl ctrl 0 2\nI1 0 out 1\nRbad out 0 r='1k*(1-v(ctrl))'\nRload out 0 1k",
    );
    let run = d.run("dc", &["--probe", "v(out)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && err.contains("at linearized DC bias")
            && err.contains("rbad: behavioral resistance must be finite and positive, got -1000"),
        "{err}"
    );
}

#[test]
fn dc_failure_includes_resistance_at_the_starting_guess() {
    let d = Deck::new(
        "singular\nVctrl ctrl 0 1\nI1 0 out 1\nRbad out 0 r='-1k+0*v(ctrl)'\nRload out 0 1k",
    );
    let run = d.run("dc", &["--probe", "v(out)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && err.contains("at DC starting guess")
            && err.contains("rbad: behavioral resistance must be finite and positive"),
        "{err}"
    );
}

#[test]
fn behavioral_resistors_reject_zero_and_negative_evaluated_resistance() {
    for expr in ["0*i(Vctrl)", "1-v(ctrl)"] {
        let d = Deck::new(&format!(
            "bad resistor\nVctrl ctrl 0 2\nVdrive in 0 1\nRbad out in r='{expr}'\nRload out 0 1k"
        ));
        let run = d.run("dc", &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success());
        assert!(
            err.contains("rbad: behavioral resistance must be finite and positive"),
            "{err}"
        );
    }
}

#[test]
fn diode_trailing_off_preserves_area_expression() {
    let deck = |instance: &str| {
        Deck::new(&format!(
            "diode area\n.param off=2\nV1 a 0 0.4\n.model dm d(is=1p)\nD1 a 0 dm {instance}"
        ))
    };
    let current = |instance| output(deck(instance).run("dc", &["--probe", "i(v1)"]));
    let expected = current("area=2");
    for instance in ["area=2 OFF", "area={1+1} off", "area= off", "area=0 + off"] {
        assert_eq!(current(instance), expected);
    }
}

#[test]
fn diode_off_preserves_surrounding_assignments() {
    let current = |instance| {
        let d = Deck::new(&format!(
            "diode geometry\nV1 a 0 0.4\n.model dm d(is=1p jsw=1u)\nD1 a 0 dm {instance}"
        ));
        output(d.run("dc", &["--probe", "i(v1)"]))
    };
    let expected = current("area=2 pj=10u");
    assert_ne!(expected, current("area=2"));
    assert_ne!(expected, current("pj=10u"));
    assert_eq!(current("area=2 off pj=10u"), expected);
}

#[test]
fn capacitor_model_applies_scaled_dimensions_and_preserves_zero_capacitance() {
    for (geometry, cap) in [
        ("l=3", 2. * 5. * 6. + 5. + 6.),
        ("l=3 w=5", 2. * 5. * 8. + 5. + 8.),
        ("l=3 m=0", 0.),
        ("l=0.5 w=1", 0.),
    ] {
        let d = Deck::new(&format!("geometry\n.model plate C(cj=2 cjsw=0.5 defw=8 short=1 narrow=2)\nV1 a 0 AC 1\nC1 a 0 plate {geometry}\n.options scale=2\n.ac lin 1 1 1"));
        let csv = output(d.run("ac", &["--probe", "i(v1)"]));
        let im: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(2)
            .unwrap()
            .parse()
            .unwrap();
        close(im, -std::f64::consts::TAU * cap, 1e-10);
    }
}

#[test]
fn passive_model_tnom_follows_the_declaration_through_a_subcircuit() {
    let src = "* nominal temperatures
.temp 77
.model film r(rsh=100 tc1=.01)
.model plate c(cj=1m tc1=.01)
.subckt cell p
.options tnom=77
R1 p 0 film l=10u w=1u
C1 p 0 plate l=10u w=10u
.ends
X1 in cell
V1 in 0 AC 1
.options tnom=27
.ac lin 1 1meg 1meg";
    let ac = |src: &str| deterministic_rows(&Deck::new(src), "ac", "i(v1)");
    let actual = ac(src);
    close(actual[0][1], -1. / 1500., 1e-16);
    close(actual[0][2], -std::f64::consts::TAU * 1e6 * 150e-15, 1e-19);
    assert_eq!(actual, ac(&src.replace("tc1=.01", "tc1=.01 tnom=27")));
}

#[test]
fn capacitor_temperature_defaults_follow_model_and_instance_scopes() {
    let src = "* nominal temperatures
.temp 77
.model plate c(cj=.1 tc1=.01)
.model fixed c(cap=100f tc1=.01)
.subckt cell a b
.options tnom=77
C1 a 0 plate l=1µ w=1μ
C2 b 0 fixed
.ends
X1 a b cell
Va a 0 AC 1
Vb b 0 AC 1
.ac lin 1 1 1";
    let explicit = src
        .replace("cj=.1", "cj=.1 tnom=27")
        .replace("cap=100f", "cap=100f tnom=27");
    let ac = |deck: &Deck, threads: &str| {
        output(deck.run("ac", &["--probe", "i(va),i(vb)", "--threads", threads]))
    };
    let expected = ac(&Deck::new(&explicit), "1");
    let deck = Deck::new(src);
    for threads in ["1", "4", "8"] {
        assert_eq!(ac(&deck, threads), expected);
    }
}

#[test]
fn capacitor_model_geometry_and_temperature_use_lexical_scope() {
    // The local definition shadows the root. Its parameters see the declaring
    // cell even when the child that uses it shadows density and temper varies.
    let d = Deck::new("geometry\n.model plate C(cj=2)\n.subckt cell p params: density=3\nX1 p leaf\n.model plate C(cj={density} cjsw=0.5 tc1=0.01 tnom=20)\n.subckt leaf p params: density=100\nC1 p 0 plate l=2 w=4 scale=3\n.ends\n.ends\n.subckt unused p\n.model broken C(cj={undefined})\nCbad p 0 broken\n.ends\nX1 a cell density=5\nVin a 0 AC 1\n.temp 30\n.options scale=2\n.ac lin 1 1 1");
    let csv = output(d.run("ac", &["--probe", "i(vin)"]));
    let im: f64 = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(2)
        .unwrap()
        .parse()
        .unwrap();
    let cap = (5. * 4. * 8. + 4. + 8.) * 3. * 1.1;
    close(im, -std::f64::consts::TAU * cap, 1e-9);
}

#[test]
fn xf_reads_the_active_spectre_grid_and_all_terminated_ports() {
    let d = Deck::new("simulator lang=spectre\nsubckt meas (p n)\ngain (p n) xf values=[0 2 4]\nends meas\nsubckt unused (z)\nunselected (z 0) xf values=[1 3 5]\nends unused\na (in 0) port r=50 num=1\nb (out 0) port r=50 num=2\nlink (in out) resistor r=100\nsp1 sp freq=1k ports=[a]\nmeasure (out in) meas");
    let gains = output(d.run("xf", &[]));
    let expected: Vec<_> = [0, 2, 4]
        .into_iter()
        .flat_map(|hz| {
            [
                format!("{hz},\"a\",\"V/V\",-0.5,0,0.5,180"),
                format!("{hz},\"b\",\"V/V\",0.5,0,0.5,0"),
            ]
        })
        .collect();
    assert_eq!(gains.lines().skip(1).collect::<Vec<_>>(), expected);
    let reversed = output(d.run("xf", &["--start", "0", "--probe", "v(in,out)"]));
    assert_eq!(
        reversed.lines().skip(1).collect::<Vec<_>>(),
        [
            "0,\"a\",\"V/V\",0.5,0,0.5,0",
            "0,\"b\",\"V/V\",-0.5,0,0.5,180",
        ]
    );
}

#[test]
fn frequency_analyses_fit_the_same_five_ns_cable_on_the_actual_grid() {
    let line = "O1 near 0 far 0 wire\n.model wire LTRA (r=10 l=250n c=100p len=1)";
    let driven = format!(
        "* cable\n{line}\nV1 a 0 AC 1\nRsrc a near 50\nRload far 0 50\n.ac lin 1 1meg 1meg"
    );
    let d = Deck::new(&driven);
    let data = |command, args: &[&str]| {
        let table = output(d.run(command, args));
        let row = table.lines().find(|s| s.starts_with("600000000,")).unwrap();
        row.split(',').map(str::to_owned).collect::<Vec<_>>()
    };
    let xf = data("xf", &["--probe", "v(far)", "--start", "6e8"]);
    let number = |row: &[String], col: usize| row[col].parse::<f64>().unwrap();
    let (re, im) = (number(&xf, 3), number(&xf, 4));
    let ac = data("ac", &["--probe", "v(far)", "--start", "6e8"]);
    close(number(&ac, 1), re, 1e-9);
    close(number(&ac, 2), im, 1e-9);

    let range = ["--start", "1e6", "--stop", "6e8", "--points", "2"];
    let ac = data("ac", &[&range[..], &["--probe", "v(far)"]].concat());
    close(number(&ac, 1), re, 1e-9);
    close(number(&ac, 2), im, 1e-9);

    let sens = output(d.run("sens", &["--probe", "v(far)", "--start", "6e8"]));
    let derivative: Vec<_> = sens
        .lines()
        .find(|row| row.contains("\"v1.acmag\""))
        .unwrap()
        .split(',')
        .collect();
    close(derivative[3].parse().unwrap(), re, 1e-9);
    close(derivative[4].parse().unwrap(), im, 1e-9);

    // A 10 mS feedback current into the 50 ohm source termination
    // gives the loop half the gain of the voltage-driven reference.
    d.write("test.sp", &format!("* loop\n{line}\nRin near 0 50\nVprobe far p 0\nRload p 0 50\nGfeedback near 0 p 0 0.01\n.stb Vprobe lin 1 600meg 600meg"));
    let stb = data("stb", &[]);
    close(number(&stb, 1), 0.5 * re, 1e-9);
    close(number(&stb, 2), 0.5 * im, 1e-9);

    // Spectre's explicit last frequency lies outside the low-frequency AC card.
    // Compare the input-referred noise gain and both SP assembly paths to XF.
    let mixed = |circuit: &str, analysis: &str| {
        format!("simulator lang=spice\n{circuit}\nsimulator lang=spectre\n{analysis}")
    };
    d.write(
        "test.sp",
        &mixed(&driven, "n1 (far) noise iprobe=v1 values=[1M 600M]"),
    );
    for args in [&[][..], &["--top-k", "1"]] {
        let noise = data("noise", args);
        close(
            number(&noise, 1) / number(&noise, 2),
            re * re + im * im,
            1e-9,
        );
    }
    for noise in ["yes", "no"] {
        d.write(
            "test.sp",
            &mixed(
                line,
                &format!("p1 (near 0) port r=50\np2 (far 0) port r=50\ns1 sp donoise={noise} values=[600M 1M]"),
            ),
        );
        let sp = data("sp", &[]);
        close(number(&sp, 5), 2. * re, 1e-8);
        close(number(&sp, 6), 2. * im, 1e-8);
    }
}

#[test]
fn local_capacitor_model_shadows_outer_line_without_evaluating_unused_geometry() {
    let d = Deck::new("shadow\n.model wire LTRA (r=10 l=250n c=100p len=1)\n.subckt cell a b\nO1 a 0 b 0 wire\n.model wire C(cj={undefined})\n.ends\nX1 in out cell\nV1 in 0 1\nR1 out 0 50");
    let run = d.run("dc", &["--probe", "v(out)"]);
    assert!(!run.status.success());
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("requires an LTRA model"),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
}

#[test]
fn capacitor_geometry_rejects_individually_invalid_parameters_and_duplicate_names() {
    for (model, params, extra, diagnostic) in [
        ("cj=1", "l=-1 w=2 m=0", "", "l must"),
        ("cj=1", "w=0", "", "w must"),
        ("cj=1", "scale=0", "", "scale must"),
        ("cj=1", "m=-1", "", "m must"),
        ("cj=1 short=2", "l=1", "", "effective length"),
        ("cj=1 narrow=2", "w=1", "", "effective width"),
        ("cj=-1 cjsw=10", "l=1 w=1", "", "cj must"),
        ("cj=10 cjsw=-1", "l=1 w=1", "", "cjsw must"),
        ("cj=0 tnom=26 tc1=-1", "l=1", "", "temperature factor"),
        ("cj=1", "l=1", "c1 a 0 plate l=2", "duplicate capacitor"),
        ("cj=1", "l=1", "c1 a 0 1p", "duplicate capacitor"),
    ] {
        let d = Deck::new(&format!(
            "geometry\n.model plate C({model})\nV1 a 0 1\nC1 a 0 plate {params}\n{extra}"
        ));
        let run = d.run("dc", &["--probe", "v(a)"]);
        assert!(!run.status.success());
        assert!(
            String::from_utf8_lossy(&run.stderr).contains(diagnostic),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
    }
}

#[test]
fn spectre_bare_xf_and_noise_terminals_bind_and_xf_preserves_declared_ports() {
    let deck = "simulator lang=spectre\npa (a 0) port r=50\npb (b 0) port r=50\nlink (a b) resistor r=100\ns1 sp freq=1k ports=[pb]\ndrive (ref 0) vsource dc=0\nr (a ref) resistor r=200";
    let d = Deck::new(deck);
    for (cmd, options) in [("xf", ""), ("noise", "iprobe=drive")] {
        for nodes in ["a", "a ref"] {
            let run = |pins: &str| {
                d.write(
                    "test.sp",
                    &format!("{deck}\ntransfer {pins} {cmd} freq=1k {options}"),
                );
                output(d.run(cmd, &[]))
            };
            let bare = run(nodes);
            assert_eq!(bare, run(&format!("({nodes})")));
            if cmd == "xf" {
                assert!(
                    bare.find("\"pa\"").unwrap() < bare.find("\"pb\"").unwrap(),
                    "{bare}"
                );
            }
        }
    }
}

#[test]
fn voltage_dependent_resistance_uses_local_control_nodes_and_parameters() {
    let deck = Deck::new(
        "controlled resistance
.subckt cell in out control ref r0=1k
Rload (in out) r='r0*(1+v(control, ref))'
.ends
Vbias in 0 2
Vctrl c 0 1
Vref ref 0 0.5
X1 in out c ref cell r0=2k
R1 out 0 1k
.dc Vctrl 0.5 1.5 0.5",
    );
    let result = output(deck.run("dc", &["--probe", "v(out)"]));
    let rows: Vec<_> = result
        .lines()
        .skip(1)
        .map(|l| l.split_once(',').unwrap().1.parse::<f64>().unwrap())
        .collect();
    assert_eq!(rows.len(), 3);
    for (got, want) in rows.iter().zip([2. / 3., 0.5, 0.4]) {
        assert!((got - want).abs() < 1e-10);
    }
}

#[test]
fn bragg_limit_uses_the_harmonic_order_of_behavioral_sources() {
    let deck = Deck::new("");
    // The adaptive LTRA model resolves the second and fourth harmonics.
    // The sixteenth needs 640 sections (4 * 32 GHz * 5 ns), over its 512 limit.
    for (power, accepted) in [("^k", true), ("**(k+2)", true), ("**(k+14)", false)] {
        deck.write("test.sp", &format!("sine power\n.param k=2\nBdrive a 0 I=sin(2*pi*2G*time){power}\nRs a 0 50\nO1 a 0 b 0 wire\nRl b 0 50\n.model wire LTRA(len=1 r=10 l=250n c=100p)\n.tran 10p 50p"));
        let run = deck.run("sim", &["--probe", "v(b)"]);
        if accepted {
            output(run);
        } else {
            assert!(
                !run.status.success()
                    && String::from_utf8_lossy(&run.stderr)
                        .contains("source bandwidth 3.2e10 Hz within the section budget"),
                "{run:?}"
            );
        }
    }
}

#[test]
fn laplace_preserves_slashes_in_both_control_terminals() {
    for law in [
        "LAPLACE sense/2 ref/3",
        "LAPLACE sense/2,ref/3",
        "sense/2 ref/3 LAPLACE",
    ] {
        let deck = Deck::new(&format!(
            "hierarchical controls\nV1 sense/2 0 4\nV2 ref/3 0 1\nEf out 0 {law} ({{6 / 2}})/(2)"
        ));
        let csv = output(deck.run("dc", &["--probe", "v(out)"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 4.5, 1e-12);
    }
}

const CONTROL_DIVIDER: &str =
    "divider\nV1 in 0 1 ac 1\nR1 in out 1k tc1=10m\nR2 out 0 1k\nC1 out 0 1n\n.save v(out)";

#[test]
fn issue_2090_cli_temp_overrides_guarded_control_and_include() {
    let deck = Deck::new(CONTROL_DIVIDER);
    let block = ".control\noption temp=127\nop\nprint v(out)\n.endc";
    deck.write("script.inc", block);
    for selected in [block, ".include script.inc"] {
        deck.write(
            "test.sp",
            &format!("{CONTROL_DIVIDER}\n.if 1\n{selected}\n.endif\n.temp 27\n.end"),
        );
        // Establish that the selected command actually overrides the deck.
        for (args, expected) in [(&[][..], 1. / 3.), (&["--temp", "27"][..], 0.5)] {
            let csv = output(deck.run("op", args));
            close(
                csv.lines().last().unwrap().parse().unwrap(),
                expected,
                1e-12,
            );
        }
    }
}

fn spectre_control_dividers() -> [String; 3] {
    let mixed = CONTROL_DIVIDER.replace(
        "divider",
        "simulator lang=spectre\nparameters mult=1\nsimulator lang=spice",
    );
    let native = mixed.replace(
        "R2 out 0 1k",
        "simulator lang=spectre\nr2 (out 0) resistor r=1k\nsimulator lang=spice",
    );
    // A resistor named r2 can be translated to SPICE. A name without
    // the R prefix forces the native template even with .save present.
    let named = native.replace("r2 (out 0)", "load (out 0)");
    [mixed, native, named]
}

#[test]
fn issue_2090_native_spectre_batch_keeps_set_temp_with_shunt() {
    let [_, _, named] = spectre_control_dividers();
    let shunt = "option rshunt=1k";
    for (options, card, expected) in [
        (shunt, ".temp 27", &[0.2, 0.5][..]),
        ("", ".temp 27", &[1. / 3., 0.5]),
        (shunt, ".temp 27 77", &[0.2, 0.5, 0.4]),
        (shunt, ".step temp list 27 77", &[0.2, 0.5, 0.4]),
    ] {
        let deck = Deck::new(&format!(
            "{named}
.control
set temp=127
{options}
op
print v(out)
reset
op
print v(out)
.endc
{card}
.end"
        ));
        let log = output(run_spice(&deck, &["-b"]));
        let values: Vec<f64> = log
            .lines()
            .filter_map(|s| s.strip_prefix("v(out) = "))
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(values.len(), expected.len(), "{log}");
        for (value, &want) in values.into_iter().zip(expected) {
            close(value, want, 1e-12);
        }
    }
}

#[test]
fn issue_2090_control_overrides_later_deck_settings_and_sweeps() {
    let body = CONTROL_DIVIDER;
    let [mixed, native, named] = spectre_control_dividers();
    let deck = Deck::new(body);
    for (command, card) in [
        ("option rshunt=1k", ".options rshunt=1e12"),
        ("option temp=127", ".temp 27"),
    ] {
        let block = format!(".control\n{command}\nop\nprint v(out)\n.endc");
        for netlist in [
            format!("{body}\n{card}\n{block}"),
            format!("{body}\n{block}\n{card}"),
            format!("{body}\n.if 1\n{block}\n.endif\n{card}"),
            format!("{mixed}\n{block}\n{card}"),
            format!("{native}\n{block}\n{card}"),
            format!("{named}\n{block}\n{card}"),
        ] {
            deck.write("test.sp", &format!("{netlist}\n.end"));
            let csv = output(deck.run("op", &[]));
            close(csv.lines().last().unwrap().parse().unwrap(), 1. / 3., 1e-12);
            let log = output(run_spice(&deck, &[]));
            let value = log
                .lines()
                .find_map(|s| s.strip_prefix("v(out) = "))
                .unwrap();
            close(value.parse().unwrap(), 1. / 3., 1e-12);
        }
        for circuit in [&mixed, &named] {
            deck.write(
                "test.sp",
                &format!("{circuit}\n.if 0\n{block}\n.endif\n{card}\n.end"),
            );
            let csv = output(deck.run("op", &[]));
            close(csv.lines().last().unwrap().parse().unwrap(), 0.5, 1e-9);
        }
    }
    for (kind, command, card, probe, expected) in [
        ("dc", "dc V1 0 2 0.5", ".dc V1 0 10 0.5", "v(out)", 1.),
        (
            "ac",
            "ac lin 1 1k 1k",
            ".ac lin 1 1meg 1meg",
            "vm(out)",
            0.5 / (std::f64::consts::PI * 1e-3).hypot(1.),
        ),
    ] {
        let block = format!(".control\n{command}\nmeas {kind} top max {probe}\n.endc");
        deck.write("test.sp", &format!("{body}\n{block}\n{card}\n.end"));
        let report = json::parse(&output(deck.run(kind, &["--probe", "v(out)", "--json"])));
        close(
            report["runs"].array()[0]["measurements"]["top"].number(),
            expected,
            1e-12,
        );
        if kind == "dc" {
            deck.write(
                "m.json",
                r#"{"schema_version":2,"cases":[{"name":"s","netlist":"test.sp","analysis":"dc","meas":[{"name":"top","min":4,"max":6}]}]}"#,
            );
            let check = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&deck.0)
                .args(["check", "--manifest", "m.json"])
                .output()
                .unwrap();
            assert_eq!(check.status.code(), Some(1), "{check:?}");
        }

        // A guarded include is parsed lazily. Its explicit command must
        // still run before the measurement in the batch interpreter.
        deck.write("script.inc", &block);
        deck.write(
            "test.sp",
            &format!("{body}\n.if 1\n.include script.inc\n.endif\n{card}\n.end"),
        );
        for report in [
            batch_report(&deck, &[]),
            json::parse(&output(deck.run(kind, &["--probe", "v(out)", "--json"]))),
        ] {
            close(
                report["runs"].array()[0]["measurements"]["top"].number(),
                expected,
                1e-12,
            );
        }
    }
}

#[test]
fn issue_2090_batch_option_reports_its_site_for_a_structural_spectre_sweep() {
    let deck = Deck::new(
        "simulator lang=spectre
parameters pick=1
if (pick) { load (out 0) resistor r=1k }
else { alt (out 0) resistor r=2k }
simulator lang=spice
V1 in 0 1
R1 in out 1k
.step param pick list 1 0
.control
option rshunt=1k
op
print v(out)
.endc
.end",
    );
    let run = run_spice(&deck, &[]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert_eq!(run.status.code(), Some(3), "{run:?}");
    assert!(err.contains("test.sp:10: batch option"), "{err}");
}

#[test]
fn issue_2090_guarded_batch_options_apply_only_to_subsequent_runs() {
    let deck = Deck::new("guarded");
    let script = ".control
run
meas tran first max v(out)
option rshunt=1k temp=127
tran 1n 2n
meas tran short max v(out)
run
meas tran changed max v(out)
reset
run
meas tran original max v(out)
.endc";
    deck.write("script.inc", script);
    let spice = "guarded\nV1 in 0 1\nR1 in out 1k tc1=10m\nR2 out 0 1k";
    let native = "simulator lang=spectre
parameters shunt=1k
load (out 0) resistor r=1k
simulator lang=spice
V1 in 0 1
R1 in out 1k tc1=10m";
    let parameterized = script.replace("rshunt=1k", "rshunt={shunt}");
    for (body, block) in [
        (spice, script),
        (spice, ".include script.inc"),
        (native, parameterized.as_str()),
    ] {
        deck.write(
            "test.sp",
            &format!(
                "{body}
.save v(out)
.if 1
{block}
.endif
.options rshunt=2k
.temp 27
.tran 1n 4n
.end"
            ),
        );
        let report = batch_report(&deck, &[]);
        let runs = report["runs"].array();
        assert_eq!(runs.len(), 4);
        for (run, (name, points, expected)) in runs.iter().zip([
            ("first", 5., 0.4),
            ("short", 3., 0.2),
            ("changed", 5., 0.2),
            ("original", 5., 0.4),
        ]) {
            assert_eq!(run["points"].number(), points);
            close(run["measurements"][name].number(), expected, 1e-12);
        }
    }
}

#[test]
fn issue_2090_control_stb_overrides_the_deck_but_noise_requires_separate_plots() {
    let body = "sweeps\nV1 in 0 1 ac 1\nVtest in out 0\nR1 out 0 1k";
    let deck = Deck::new(body);
    for command in ["stb", "lstb"] {
        deck.write(
            "test.sp",
            &format!("{body}\n.if 1\n.control\n{command} Vtest lin 2 10 20\n.endc\n.endif\n.stb Vtest lin 2 10 50"),
        );
        let report = json::parse(&output(deck.run("stb", &["--json"])));
        assert_eq!(
            report["runs"].array()[0]["table"]["rows"].array()[1].at(0),
            20.
        );
    }

    let block = ".control\nrun\nnoise v(out) V1 lin 2 10 20\n.endc";
    let card = ".noise v(out) V1 lin 2 10 50";
    for order in [format!("{block}\n{card}"), format!("{card}\n{block}")] {
        deck.write("test.sp", &format!("{body}\n{order}\n.end"));
        let error = deck.run("noise", &[]);
        assert_eq!(error.status.code(), Some(3));
        assert!(String::from_utf8_lossy(&error.stderr).contains("multiple .noise"));
        let report = batch_report(&deck, &[]);
        let runs = report["runs"].array();
        assert_eq!(runs.len(), 2);
        for (run, stop) in runs.iter().zip([50., 20.]) {
            assert_eq!(run["table"]["rows"].array()[1].at(0), stop);
        }
    }
}

#[test]
fn issue_2094_continued_quotes_end_before_the_inline_comment() {
    for comment in ["; old ratio=3", "$ old ratio=3", "// old ratio=3", "; load"] {
        let deck = Deck::new(&format!(
            "continued parameter
.param rload='500*
+ 2' ratio=1 {comment}
V1 in 0 1
R1 in out 1k
R2 out 0 {{rload*ratio}}
.op
.save v(out)
.end"
        ));
        assert_eq!(output(deck.run("op", &[])), "v(out)\n0.5\n");
    }
    let deck = Deck::new(
        "continued call
V1 in 0 1
X1 in out half w='0.5*
+ 2' mult=1 $ was mult=4
.subckt half a b w=1 mult=1
R1 a b 1k
R2 b 0 {1k*w*mult}
.ends
.op
.save v(out)
.end",
    );
    assert_eq!(output(deck.run("op", &[])), "v(out)\n0.5\n");
}

#[test]
fn xschem_control_matches_dot_cards_without_running_output_commands() {
    let body = "** sch_path: rc.sch
**.subckt rc
V1 in 0 PULSE(0 1 1n 1n 1n 5n 10n)
R1 in out 1k
C1 out 0 1p
**** begin user architecture code";
    let control = ".CONTROL
  save all
  set filetype=ascii
  set numdgt = 17
  set wr_singlescale
  TrAn 0.1n 8n
  write rc.raw
  wrdata rc.dat v(in) v(out)
  plot v(out)
  print v(out)
  quit
.endc
**** end user architecture code
**.ends
.end";
    let dot = Deck::new(&format!("{body}\n.tran 0.1n 8n\n.end"));
    let schematic = Deck::new(&format!("{body}\n{control}"));
    for extra in [&[][..], &["--json"][..]] {
        let run = |deck: &Deck, threads: &str| {
            output(deck.run(
                "sim",
                &[&["--threads", threads, "--probe", "v(out)"], extra].concat(),
            ))
        };
        let reference = run(&dot, "1");
        assert!(!reference.is_empty());
        assert_eq!(serial_provenance(&run(&dot, "20")), reference);
        for threads in ["1", "20"] {
            assert_eq!(serial_provenance(&run(&schematic, threads)), reference);
        }
    }
    for path in ["rc.raw", "rc.dat"] {
        assert!(!schematic.0.join(path).exists());
    }
}

#[test]
fn control_rejects_setplot_before_measuring_the_wrong_transient() {
    for header in ["two transients", "simulator lang=spice"] {
        for command in ["SetPlot tran1", "Linearize v(x)", "LINEARIZE"] {
            let deck = Deck::new(&format!(
                "{header}
V1 x 0 PWL(0 0 4n 4)
.control
tran 1n 2n
tran 1n 4n
{command}
meas tran peak MAX v(x)
.endc
.end"
            ));
            let run = deck.run("sim", &["--json"]);
            let err = String::from_utf8_lossy(&run.stderr);
            assert_input_error(&run);
            assert!(
                err.contains(&format!(
                    "test.sp:6: unsupported .control command: {}",
                    command.to_ascii_lowercase()
                )),
                "{err}"
            );
        }
    }
}

#[test]
fn control_rejects_edits_and_loops_before_reporting_measurements() {
    for header in ["control test", "simulator lang=spice"] {
        for edit in [
            "alterparam bias=2",
            "alter V1=2",
            "foreach bias 1 2",
            "let bias = 2",
        ] {
            let deck = Deck::new(&format!(
                "{header}\n.param bias=1\nV1 out 0 {{bias}}\n.control\n{edit}\ntran 1n 4n\nmeas tran peak max v(out)\n.endc\n.end"
            ));
            let out = deck.run("sim", &["--json"]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert_input_error(&out);
            assert!(
                err.contains(&format!("test.sp:5: unsupported .control command: {edit}")),
                "{err}"
            );
            assert!(!err.contains("peak ="), "{err}");
        }
    }
}

#[test]
fn control_rejects_state_changes_at_the_physical_line() {
    let deck = Deck::new("test\nV1 out 0 1\n.include controls.inc\n.end");
    for cmd in [
        "aLtEr V1=2",
        "altermod jd is=0",
        "alterparam a=1",
        "reset extra",
        "option reltol=1",
        "options temp=0",
        "set temp=37",
        "SET TEMP = 60",
        "set numdgt=17 temp=50",
        "while 1",
        "dowhile 1",
        "foreach a 1 2",
        "repeat 4",
        "if 1",
        "unknown_edit",
    ] {
        deck.write(
            "controls.inc",
            &format!(".control\n* comment\ntran 1p 2p\n  {cmd}\n.endc"),
        );
        let out = deck.run("sim", &["--probe", "v(out)"]);
        assert_eq!(out.status.code(), Some(3), "{cmd}");
        assert!(out.stdout.is_empty());
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            err.contains("controls.inc:4:")
                && err.contains(".control")
                && err.contains(&cmd.split_whitespace().next().unwrap().to_ascii_lowercase()),
            "{err}"
        );
    }
    deck.write("controls.inc", ".control\ntran 1p 2p\n.endc");
    let baseline = output(deck.run("sim", &["--probe", "v(out)"]));
    deck.write(
        "controls.inc",
        ".control\ntran 1p 2p\nreset\nlet gain = v(out)\nplot gain\n.endc",
    );
    assert_eq!(output(deck.run("sim", &["--probe", "v(out)"])), baseline);

    let mixed = Deck::new("simulator lang=spectre\nsimulator lang=spice\nV1 out 0 1\n.control\ntran 1p 2p\nlet gain = v(out)\nplot gain\nmeas tran peak max gain\n.endc");
    let out = mixed.run("sim", &["--probe", "v(out)"]);
    assert_eq!(out.status.code(), Some(3));
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(out.stdout.is_empty());
    assert!(
        err.contains("test.sp:8: unsupported .control command: meas")
            && err.contains("uncomputed let vector gain"),
        "{err}"
    );
}

#[test]
fn port_gaussians_are_independent_and_replay_by_field() {
    // With a one amp sink the node voltage is DC - Z0.
    let make = |args: &str| format!("port draws\nP1 out 0 {args}\nI1 out 0 1");
    let draw = "{agauss(50,1,1)}";
    let deck = Deck::new(&make(&format!("Z0={draw} DC={draw}")));
    let run = |threads| {
        output(deck.run(
            "mc",
            &[
                "--probe",
                "v(out)",
                "--seed",
                "7",
                "--runs",
                "16",
                "--threads",
                threads,
            ],
        ))
    };
    let csv = run("1");
    assert_eq!(csv, run("4"));
    let voltages: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|row| row.split(',').next_back().unwrap().parse().unwrap())
        .collect();
    assert_eq!(voltages.len(), 16);
    assert!(voltages.iter().any(|v| v.abs() > 0.5), "{csv}");
    for args in [format!("dc={draw} r={draw}"), format!("1 {draw} {draw}")] {
        deck.write("test.sp", &make(&args));
        assert_eq!(csv, run("1"));
    }
}

#[test]
fn spice_scale_prefixes_accept_trailing_unit_letters() {
    for (value, expected) in [
        ("1um", 1e-6),
        ("130nm", 130e-9),
        ("1mm", 1e-3),
        ("10pFarad", 10e-12),
        ("1uHenry", 1e-6),
    ] {
        let deck = Deck::new(&format!(
            "bare and parameterized sources in series
.param w={value}
V1 in 0 {value}
V2 out in {{w}}
.model n nmos level=1
M1 in in 0 0 n w=1um l=1um
C1 in 0 10pFarad
L1 in load 1uHenry
R1 load 0 1k"
        ));
        let csv = output(deck.run("dc", &["--probe", "v(out)"]));
        let voltage = csv.lines().nth(1).unwrap().parse::<f64>().unwrap();
        assert_eq!(voltage, 2. * expected, "{value}");
    }
}

#[test]
fn spice_mil_works_in_native_and_specialized_decks() {
    for expr in ["1MIL", "{dist}", "{max(dist, 1u)}"] {
        let deck = Deck::new(&format!("mil\n.param dist=1mil\nV1 out 0 {expr}"));
        let csv = output(deck.run("dc", &["--probe", "v(out)"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 25.4e-6, 1e-19);
    }
    let deck = Deck::new("simulator lang=spectre\nV1 (out 0) vsource dc=1mil");
    let bad = deck.run("dc", &["--probe", "v(out)"]);
    assert!(!bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("mil"));
}

#[test]
fn bound_parasitic_pins_share_literal_deck_nodes_across_reduction() {
    let deck = Deck::new("pins\nVdrive in 0 1\nRload in 0 1k");
    for (src, pin, canonical) in [
        ("pins.dspf", "Rload:1", "rload:1"),
        ("pins.dspf", "Rload.1", "rload%2e1"),
        ("pins.dspf", "tap%2e.1", "tap%252e%2e1"),
        ("pins.spef", "Rload.1", "rload%2e1"),
    ] {
        let text = if src.ends_with(".spef") {
            format!("*SPEF \"IEEE 1481-1998\"\n*DELIMITER .\n*R_UNIT 1 KOHM\n*D_NET in 0\n*CONN\n*P in I\n*I {pin} I\n*RES\n1 in {pin} 1\n*END\n")
        } else {
            format!(
                "*|NET in 0\n*|P (in I 0 0 0)\n*|I ({pin} Rload 1 I 0 0 0)\nRwire in {pin} 1k\n"
            )
        };
        deck.write(src, &text);
        let reduced = reduce_extraction(&deck, src, "out.dspf", "20");
        assert!(
            reduced.contains(&format!("*|I ({} rload 1 ", pin.to_ascii_lowercase())),
            "{reduced}"
        );
        for file in [src, "out.dspf"] {
            let read = |probe: &str| -> f64 {
                let csv = output(deck.run("dc", &["--probe", probe, "--parasitics", file]));
                csv.lines().nth(1).unwrap().parse().unwrap()
            };
            close(read("i(vdrive)"), -0.0005, 1e-12);
            close(read(&format!("v({pin})")), 0.5, 1e-12);
            close(read(&format!("v({canonical})")), 0.5, 1e-12);
        }
    }
    deck.write(
        "collision.dspf",
        "*|NET in 0\n*|I (Rload.1 Rload 1 I 0 0 0)\nRwire in Rload.1 1k\nRother Rload%2e1 0 1k",
    );
    let run = deck.run(
        "dc",
        &["--probe", "i(vdrive)", "--parasitics", "collision.dspf"],
    );
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("ambiguous extraction"));
}

#[test]
fn global_comments_do_not_capture_local_nodes_or_drop_continuations() {
    let deck = Deck::new("");
    for comment in ["$", ";"] {
        for specialized in [false, true] {
            let globals = format!(
                ".GLOBAL VDD {comment} bias supply\n+ spare aux {comment} bias\n+ rail$ref {comment} bias"
            );
            deck.write("rails.inc", &globals);
            let declaration = if specialized {
                ".if (1)\n.include rails.inc\n.else\n.global bias\n.endif"
            } else {
                &globals
            };
            deck.write(
                "test.sp",
                &format!(
                    "global nodes
Vdd vdd 0 3
Vbias bias 0 1
Vref rail$ref 0 4
Vaux aux 0 5
.subckt div out
R1 vdd bias 1k
R2 bias out 1k
R3 out 0 1k
R4 rail$ref copy 1k
R5 aux other 1k
.ends
X1 out div
{declaration}"
                ),
            );
            for (probe, expected) in [
                ("v(out)", 1.),
                ("v(x1.bias)", 2.),
                ("v(bias)", 1.),
                ("v(x1.copy)", 4.),
                ("v(x1.other)", 5.),
            ] {
                let csv = output(deck.run("dc", &["--probe", probe]));
                close(
                    csv.lines().nth(1).unwrap().parse().unwrap(),
                    expected,
                    1e-12,
                );
            }
        }
    }
}

#[test]
fn reduced_dspf_round_trips_dollar_names_and_pin_binding() {
    let deck = Deck::new("pins\nVdrive m$1 0 1\nR$load m$1 0 1k");
    deck.write("pins.spef", "*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET m$1 1\n*CONN\n*P m$1 I\n*I R$load:1 I\n*CAP\n1 m$1 1\n*RES\n1 m$1 R$load:1 1000\n*END\n");
    for (src, dest) in [("pins.spef", "once.dspf"), ("once.dspf", "twice.dspf")] {
        output(deck.run_netlist(src, "rc", &["--reduce", dest]));
        let reduced = fs::read_to_string(deck.0.join(dest)).unwrap();
        assert!(reduced.contains(r"+ m\$1 r\$load:1"), "{reduced}");
        assert!(reduced.contains(r"*|I (r\$load:1 r\$load 1"), "{reduced}");
        let csv = output(deck.run("dc", &["--probe", "i(vdrive)", "--parasitics", dest]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), -0.0005, 1e-12);
    }
}

#[test]
fn subcircuit_body_m_is_overridden_without_multiplying_the_instance() {
    let deck = Deck::new("");
    for resistance in ["{m*1k}", "{max(m,1)*1k}"] {
        deck.write(
            "test.sp",
            &format!(
                "body default
.subckt cell p
.param m=2
Rload p 0 {resistance}
.ends
V1 out 0 1
X1 out cell M=4"
            ),
        );
        let csv = output(deck.run("dc", &["--probe", "i(v1)"]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            -1. / 4000.,
            1e-12,
        );
    }
}

#[test]
fn specialized_calls_distinguish_instance_multiplicity_from_formal_m() {
    let deck = Deck::new(
        "replicated subcircuits
.param m=2
.subckt leaf p
.if (m == 2)
Rload p 0 {m*1k}
.else
Rload p 0 1k
.endif
.ends
.subckt wrapper p
Xinner p leaf m=3
.ends
.subckt formal p m=1
Rload p 0 {m*1k}
.ends
V1 out 0 1
Xouter out wrapper M={copies}
Xformal out formal m=4
.step param copies list 1 2
.op",
    );
    let csv = output(deck.run("dc", &["--probe", "i(v1)"]));
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 2);
    for (row, copies) in rows.iter().zip([1., 2.]) {
        let current = row.rsplit(',').next().unwrap().parse().unwrap();
        close(current, -(3. * copies / 2000. + 1. / 4000.), 1e-12);
    }
}

#[test]
fn dcmatch_nested_bias_clamps_the_swept_draw_on_both_perturbations() {
    let deck = Deck::new(
        "swept source is fixed
.param level=agauss(4,1,1)
V1 x 0 {level}
V2 y 0 0
R1 x n 1k
R2 n y 1k
.dc V1 1 2 1 V2 3 4 1",
    );
    let csv = output(deck.run("dcmatch", &["--probe", "v(n)"]));
    assert_eq!(
        csv,
        "outer_value,inner_value,draw,nominal,variance,sigma,sensitivity,contribution
3,1,\"level.[0]\",2,0,0,0,0
3,2,\"level.[0]\",2.5,0,0,0,0
4,1,\"level.[0]\",2.5,0,0,0,0
4,2,\"level.[0]\",3,0,0,0,0
"
    );
}

#[test]
fn nested_m_scales_extracted_resistance_and_current_laws_once() {
    let deck = Deck::new(
        "parallel nonlinear loads
.subckt leaf p m=1
Rbeh p 0 r={m*1k*v(p)}
Bload p 0 i={v(p)*1m}
Gload p 0 p 0 1m
Rplain p 0 1k
.ends
.subckt unit p
Xleaf p leaf m=2
.ends
.subckt group p
Xunit p unit m=3
.ends
Vdrive out 0 1
Xgroup out group m={copies}
.step param copies list 1 2
.op",
    );
    let csv = output(deck.run("dc", &["--probe", "i(vdrive)"]));
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 2);
    for (row, copies) in rows.iter().zip([1., 2.]) {
        let current = row.rsplit(',').next().unwrap().parse().unwrap();
        close(current, -3. * copies * 0.0035, 1e-12);
    }
}

#[test]
fn nested_m_uses_per_copy_branch_currents_in_controlled_sources() {
    let deck = Deck::new(
        "replicated current controls
.subckt cell p b f v h
Vsense p n 0
Rload n 0 1k
Bmirror 0 b I={1m+1k*I(Vsense)^2}
Fmirror 0 f Vsense 3
Bread v 0 V={1k*I(Vsense)}
Hread h 0 Vsense 2k
.ends
.subckt group p b f v h
Xcell p b f v h cell m=3
.ends
Vdrive p 0 1
Xgroup p b f v h group m=2
Rb b 0 1k
Rf f 0 1k
.op",
    );
    // Six copies each sense 1 mA, supply 2 and 3 mA, and read 1 and 2 V.
    for (probe, expected) in [
        ("i(vdrive)", -0.006),
        ("v(b)", 12.),
        ("v(f)", 18.),
        ("v(v)", 1.),
        ("v(h)", 2.),
    ] {
        let csv = output(deck.run("dc", &["--probe", probe]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            expected,
            1e-10,
        );
    }
}

#[test]
fn multiplied_file_and_laplace_currents_keep_their_waveform_and_gain() {
    for src in [
        "current laws
.subckt cell p
Ifile p 0 PWL FILE=wave.txt AC 1m
Gfilter p 0 LAPLACE p 0 2m / 1
.ends
Vdrive out 0 1 AC 1
Xdut out cell m=3",
        "simulator lang=spectre
subckt cell (p)
file (p 0) isource type=pwl file=\"wave.txt\" mag=1m
filter (p 0 p 0) svccs numer=[1] denom=[1] gain=2m
ends
Vdrive (out 0) vsource dc=1 mag=1
dut (out) cell m=3",
    ] {
        let deck = Deck::new(src);
        deck.write("wave.txt", "0 0.001\n1 0.002");
        let dc = output(deck.run("dc", &["--probe", "i(vdrive)"]));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), -0.009, 1e-12);
        let ac = output(deck.run("ac", &["--probe", "i(vdrive)", "--start", "1"]));
        let real = ac.lines().nth(1).unwrap().split(',').nth(1).unwrap();
        close(real.parse().unwrap(), -0.009, 1e-12);
    }
}

#[test]
fn behavioral_comparisons_require_explicit_relational_grouping() {
    let deck = Deck::new(
        "comparison grouping
Vcmd cmd 0 1
Vsense sense 0 2
Beq eq 0 V=v(cmd)==v(sense)>0.5
Bne ne 0 V=v(cmd)!=v(sense)>0.5
Bgeq geq 0 V=v(cmd)==(v(sense)>0.5)
Bgne gne 0 V=v(cmd)!=(v(sense)>0.5)",
    );
    for (probe, expected) in [("v(eq)", 0.), ("v(ne)", 1.), ("v(geq)", 1.), ("v(gne)", 0.)] {
        let csv = output(deck.run("dc", &["--probe", probe]));
        assert_eq!(
            csv.lines().nth(1).unwrap().parse::<f64>().unwrap(),
            expected
        );
    }
}

fn reduce_extraction(deck: &Deck, src: &str, dest: &str, threads: &str) -> String {
    output(deck.run_netlist(src, "rc", &["--reduce", dest, "--threads", threads]));
    fs::read_to_string(deck.0.join(dest)).unwrap()
}

#[test]
fn reduction_preserves_named_formal_return_current() {
    let d = Deck::new("");
    let original = "*|GROUND_NET vSS
.subckt extracted in out
+ VsS ; positional return
*|NET VSS 0
*|P (vSs B 0 0 0)
*|I (VsS C1 2 B 0 0 0)
R1 in out 100
C1 out VSS 1p
.ends";
    let current = |extraction: &str| {
        d.write(
            "test.sp",
            &format!(
                "AC return
V1 in 0 AC 1
Vreturn ret 0 0
Xtest in out ret extracted
{extraction}
.end"
            ),
        );
        output(d.run(
            "ac",
            &["--source", "V1", "--start", "1e9", "--probe", "i(vreturn)"],
        ))
    };
    let expected = current(original);
    let magnitude = expected
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(3)
        .unwrap()
        .parse()
        .unwrap();
    close(
        magnitude,
        1. / 100_f64.hypot(1e3 / std::f64::consts::TAU),
        1e-14,
    );
    // Reduced DSPF includes source provenance. Hold the path and element
    // line numbers fixed while moving only the ground declaration.
    let late = original
        .replace("*|GROUND_NET vSS", "*")
        .replace(".ends", "*|GROUND_NET Vss\n.ends");
    d.write("input.dspf", &late);
    let late_output = reduce_extraction(&d, "input.dspf", "late-out.dspf", "1");
    d.write("input.dspf", original);
    assert_eq!(
        late_output,
        reduce_extraction(&d, "input.dspf", "early-out.dspf", "1")
    );
    for (src, dest, threads) in [("input.dspf", "a.dspf", "1"), ("a.dspf", "b.dspf", "20")] {
        let reduced = reduce_extraction(&d, src, dest, threads);
        assert!(
            reduced.starts_with(".subckt extracted\n+ in out vss\n"),
            "{reduced}"
        );
        assert!(reduced.contains("*|GROUND_NET vss\n"));
        assert!(reduced.contains("*|I (vss c1 2 "));
        let cap = reduced.lines().find(|s| s.starts_with('C')).unwrap();
        assert!(
            cap.contains(" out vss ") || cap.contains(" vss out "),
            "{cap}"
        );
        assert_eq!(current(&reduced), expected);
    }

    // An explicit zero remains global even alongside the named return.
    let mixed = original.replace(".ends", "C2 in 0 1p\n.ends");
    d.write("mixed.dspf", &mixed);
    let reduced = reduce_extraction(&d, "mixed.dspf", "mixed-out.dspf", "20");
    assert!(reduced.contains(" in 0 ") || reduced.contains(" 0 in "));
    assert_eq!(current(&reduced), expected);
    let global = original.replace("+ VsS ; positional return", "");
    d.write("global.dspf", &global);
    let reduced = reduce_extraction(&d, "global.dspf", "global-out.dspf", "1");
    assert!(reduced.contains(" out 0 ") || reduced.contains(" 0 out "));
}

#[test]
fn spef_reduction_preserves_shorted_host_terminals() {
    let d = Deck::new("shorts\nV1 in 0 2\nRload out ret 1k\nRreturn ret 0 1k");
    for extra in ["", "6 in 0 500"] {
        d.write(
            "shorts.spef",
            &format!(
                "*R_UNIT 1 OHM *PORTS in I out O
             *D_NET in 0 *CONN *P ret B
             *RES 1 in tap 0 2 tap out 0 3 out in 0
             4 ret GND 0 5 0 ret 0 {extra} *END"
            ),
        );
        let dc = |file, threads| {
            ["v(out)", "v(ret)"].map(|probe| {
                output(d.run(
                    "dc",
                    &["--parasitics", file, "--probe", probe, "--threads", threads],
                ))
            })
        };
        let reference = dc("shorts.spef", "1");
        assert_eq!(reference, ["v(out)\n2\n", "v(ret)\n0\n"]);
        let mut baseline = None;
        for (src, threads) in [
            ("shorts.spef", "1"),
            ("shorts.spef", "20"),
            ("out.dspf", "1"),
        ] {
            let dest = if src == "out.dspf" {
                "again.dspf"
            } else {
                "out.dspf"
            };
            output(d.run_netlist(
                src,
                "rc",
                &["--reduce", dest, "--rtol", "0", "--threads", threads],
            ));
            let reduced = fs::read_to_string(d.0.join(dest)).unwrap();
            assert!(reduced.contains("+ in out ret 0\n"), "{reduced}");
            assert_eq!(dc(dest, threads), reference);
            if let Some(first) = &baseline {
                assert_eq!(first, &reduced);
            } else {
                baseline = Some(reduced);
            }
        }
    }
}

#[test]
fn exact_spef_reduction_resolves_a_late_lumped_pin_on_both_branch_types() {
    let d = Deck::new("lumped load\nVsrc in 0 1\nRload out 0 1k");
    d.write(
        "wire.spef",
        "*R_UNIT 1 KOHM
*C_UNIT 1 PF
*D_NET in 1
*CONN
*P in I
*RES
1 in Rload:p 1
*CAP
1 in Rload:p 1
*END
*D_NET out 0
*CONN
*I Rload:p I
*END",
    );
    let report = output(d.run_netlist("wire.spef", "rc", &["--reduce", "out.dspf", "--rtol", "0"]));
    assert!(
        report.contains("eliminated=0 resistors=1 capacitors=1"),
        "{report}"
    );
    let reduced = fs::read_to_string(d.0.join("out.dspf")).unwrap();
    assert!(!reduced.contains("rload:p"), "{reduced}");
    for file in ["wire.spef", "out.dspf"] {
        let dc = output(d.run("dc", &["--parasitics", file, "--probe", "v(out)"]));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-12);
    }
}

#[test]
fn rc_summary_counts_lumped_spef_pin_aliases_once_before_and_after_reduction() {
    // #500: the owner and both pins share one node, plus ground.
    let deck = Deck::new("");
    deck.write(
        "loads.spef",
        "*SPEF \"IEEE 1481-1998\"
*C_UNIT 1 PF
*D_NET in 1
*CONN
*P in I
*I R2:1 I
*I R3:1 I
*CAP
1 R2:1 1
*END",
    );
    let summary = output(deck.run_netlist("loads.spef", "rc", &[]));
    assert_eq!(summary, "nodes=2 resistors=0 capacitors=1\n");
    let reduced = output(deck.run_netlist(
        "loads.spef",
        "rc",
        &["--reduce", "loads.dspf", "--rtol", "0"],
    ));
    assert!(
        reduced.contains("eliminated=0 resistors=0 capacitors=1"),
        "{reduced}"
    );
    assert_eq!(output(deck.run_netlist("loads.dspf", "rc", &[])), summary);
}

#[test]
fn lumped_spef_pins_share_the_owners_dc_and_ac_node() {
    let d = Deck::new("lumped\nV1 in 0 1\nRload in 0 1k");
    let check = |file: &str, capacitance: f64| {
        let args = ["--probe", "i(v1)", "--parasitics", file];
        let dc = output(d.run("dc", &args));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), -0.001, 1e-15);
        let ac = output(d.run(
            "ac",
            &[&args[..], &["--source", "V1", "--start", "1e9"]].concat(),
        ));
        let row: Vec<f64> = ac
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .map(|x| x.parse().unwrap())
            .collect();
        close(row[1], -0.001, 1e-15);
        close(row[2], -std::f64::consts::TAU * 1e9 * capacitance, 1e-15);
    };
    for (pin, node) in [
        ("", "in"),
        ("*I Rload:1 I", "in"),
        ("*I Rload:1 I", "Rload:1"),
    ] {
        d.write(
            "in.spef",
            &format!(
                "*SPEF \"IEEE 1481-1998\"
*C_UNIT 1 PF
*D_NET in 1
*CONN
*P in I
{pin}
*CAP
1 {node} 1
*END"
            ),
        );
        check("in.spef", 1e-12);
    }

    // The distributed net refers to the lumped pin before its definition.
    // Both 0.5 pF couplings are mirrored. The last capacitor shorts to itself.
    d.write(
        "test.sp",
        "mixed\nV1 in 0 1\nRload in 0 1k\nV2 aux 0 1\nRother aux 0 1k",
    );
    d.write(
        "mixed.spef",
        "*SPEF \"IEEE 1481-1998\"
*DELIMITER |
*R_UNIT 1 OHM
*C_UNIT 1 PF
*NAME_MAP
*1 IN
*2 Rload
*3 aux
*4 Rother
*D_NET *3 1
*CONN
*P *3 I
*I *4|1 I
*CAP
1 *3 *2|1 0.5
2 *3 *2|1 0.5
*RES
1 *3 *4|1 1000
*END
*D_NET *1 2
*CONN
*P *1 I
*I *2|1 I
*CAP
1 *2|1 1
2 *2|1 *3 0.5
3 *2|1 *3 0.5
4 *2|1 *1 9
*RES
*END",
    );
    for file in ["mixed.spef", "once.dspf", "twice.dspf"] {
        check(file, 2e-12);
        let dc = output(d.run("dc", &["--probe", "i(v2)", "--parasitics", file]));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), -0.0005, 1e-15);
        if file != "twice.dspf" {
            let dest = if file == "mixed.spef" {
                "once.dspf"
            } else {
                "twice.dspf"
            };
            let reduced = reduce_extraction(&d, file, dest, "20");
            assert!(reduced.contains("*|I (in rload 1 "), "{reduced}");
            assert!(!reduced.contains("rload|1"));
            assert!(reduced.contains("*|I (rother|1 rother 1 "));
        }
    }
}

#[test]
fn nested_m_resistor_reads_per_copy_sense_current() {
    let cell = "parallel loads
.subckt cell p out
Vsense p n 0
Rload n 0 1k
Rbeh out 0 r={1k+1e9*i(Vsense)^2}
.ends
.subckt group p out
Xcell p out cell m=3
.ends
Vdrive p 0 1
Vtest out 0 2";
    let grouped = Deck::new(&format!("{cell}\nXgroup p out group m=2"));
    let explicit = Deck::new(&format!(
        "{cell}\n{}",
        (0..6)
            .map(|i| format!("X{i} p out cell\n"))
            .collect::<String>()
    ));
    for deck in [grouped, explicit] {
        let csv = output(deck.run("dc", &["--probe", "i(vtest)"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), -0.006, 1e-12);
    }
}

#[test]
fn duplicate_elements_fail_before_native_or_separate_stamping() {
    for (src, name) in [
        ("native\nV1 n 0 1\nR1 n 0 1k\nr1 n 0 2k", "r1"),
        (
            "coupling\nV1 n 0 1\nR1 n a 1\nLp a 0 1m\nLs b 0 1m\nK12 Lp Ls .4\nK12 Lp Ls .4",
            "k12",
        ),
        (
            "conditional\nV1 n 0 1\nR1 n 0 1k\n.if 1\n.include more.inc\n.endif",
            "r1",
        ),
        ("source\nV1 n 0 DC 1 SIN(0 1 50)\nv1 n 0 1", "v1"),
        (
            "local\nV1 n 0 1\n.subckt cell p\nR1 p 0 1k\nR1 p 0 1k\n.ends\nX1 n cell",
            "r1",
        ),
    ] {
        let deck = Deck::new(src);
        deck.write("more.inc", "r1 n 0 3k");
        let run = deck.run("dc", &["--probe", "v(n)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty(), "{src}");
        assert!(
            err.contains(&format!("duplicate element {name}")) && err.contains("first defined at"),
            "{err}"
        );
    }
    let deck = Deck::new("distinct\nV1 n 0 1\n.subckt cell p\nR1 p 0 1k\n.ends\nX1 n cell\nX2 n cell\n.if 0\nR1 n 0 3k\n.else\nR1 n 0 2k\n.endif\n.alter swap\nR1 n 0 1k");
    let csv = output(deck.run("dc", &["--probe", "i(v1)"]));
    assert_eq!(csv, "alter,i(v1)\n0,-0.0025\n1,-0.003\n");

    let mixed = Deck::new("simulator lang=spectre\nV1 (n 0) vsource dc=1\nR1 n 0 resistor r=1k\nsimulator lang=spice\nr1 n 0 2k");
    let run = mixed.run("dc", &["--probe", "v(n)"]);
    assert!(!run.status.success() && run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("duplicate Spectre instance r1"));

    let direct = Deck::new("duplicate resistor\nV1 n 0 1\nR1 n 0 1k\nR1 n 0 1k\n.tran 1u 5u");
    let run = direct.run("sim", &["--probe", "v(n)"]);
    assert!(!run.status.success() && run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("duplicate element r1"));
}

#[test]
fn op_spice_front_end_accepts_the_solver_option_vocabulary() {
    let circuit = "* SPICE options
V1 in 0 1
R1 in 0 1k";
    let advisory = "klu parser warn acct noacct list node opts nopage sparse
+ ITL2=50 itl3=4 itl4=10 itl5=5000 itl6=10 numdgt=6 pivtol=1e-13 pivrel=1e-3
+ gminsteps=10 srcsteps=10 interp nomod noinit noopiter maxwarns=5";
    let configured = "wnflag=1 res2dw=0 post=2 accurate probe ingold=1 plotwinsize=0 maxord=2
+ savecurrents=on temp=27 tnom=25 scale=1 reltol=1e-4 epsmin=1e-28 inilim=0
+ abstol=1p vntol=1u gmin=1p rshunt=1e12 cshunt=0 defw=1u itl1=100 method=trap
+ errpreset=moderate trtol=7 chgtol=1e-14 switch=branch trannoise_fmax=1meg
+ trannoise_seed=1 trannoise_scale=1 trannoise_flicker=0 trannoise_ticer=off
+ parhier=local savecurrent v_bypass=1e-6";
    for src in [
        circuit.to_owned(),
        format!("{circuit}\n.options {configured}"),
    ] {
        let expected = output(Deck::new(&src).run("op", &[]));
        let deck = Deck::new(&format!("{src}\n.options {advisory}"));
        for threads in ["1", "4", "8"] {
            assert_eq!(output(deck.run("op", &["--threads", threads])), expected);
        }
    }
    let failure = Deck::new(&format!("{circuit}\n.options maxwarns=5 rseries=10")).run("op", &[]);
    assert_eq!(failure.status.code(), Some(3));
    assert!(failure.stdout.is_empty());
    assert!(String::from_utf8_lossy(&failure.stderr)
        .contains("test.sp:4: unknown .options name rseries"));
}

#[test]
fn op_accepts_micro_suffixes_in_values_and_preserves_net_names() {
    for text in [
        "* literal\nI1 0 out1µ 10µ\nR1 out1µ 0 1k\nC1 out1µ 0 4.7μF",
        "* specialized\n.param drive={2.5µm*4}\nI1 0 out1µ {drive} m=1\nR1 out1µ 0 1k",
        "simulator lang=spectre\nparameters drive=2.5µm\nI1 (0 out) isource dc=drive*4 m=1\nR1 (out 0) resistor r=1k\nC1 (out 0) capacitor c=4.7μF",
    ] {
        let ascii = text.replace("10µ", "10u").replace("2.5µm", "2.5u").replace("4.7μF", "4.7u");
        let expected = output(Deck::new(&ascii).run("op", &[]));
        if text.contains("out1µ") {
            assert!(expected.contains("v(out1µ)"), "{expected}");
        }
        let deck = Deck::new(text);
        for threads in ["1", "4", "8"] {
            assert_eq!(output(deck.run("op", &["--threads", threads])), expected);
        }
    }
    for bad in ["10Ω", "10µΩ", "10kμ", "1µk", "1μk"] {
        let deck = Deck::new(&format!("* invalid\nI1 0 out {bad}\nR1 out 0 1k"));
        let failure = deck.run("op", &[]);
        assert_eq!(failure.status.code(), Some(3));
        assert!(failure.stdout.is_empty());
        let error = String::from_utf8_lossy(&failure.stderr);
        assert!(
            error.contains("test.sp:2:") && error.contains("numeric suffix"),
            "{error}"
        );
    }
}

#[test]
fn unknown_options_fail_before_output_in_all_frontends() {
    for (src, key) in [
        ("plain\nV1 n 0 1\n.options rseries=10", "rseries"),
        ("specialized\nB1 n 0 v=1\n.OPTION temp=25 RelTolX=1u method=gear", "reltolx"),
        ("simulator lang=spectre\nV1 (n 0) vsource dc=1\nsimulator lang=spice\n.options reltol=1m unknownflag", "unknownflag"),
    ] {
        let run = Deck::new(src).run("dc", &["--probe", "v(n)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(err.contains(&format!("unknown .options name {key}")), "{err}");
        assert!(!run.status.success() && run.stdout.is_empty(), "{src}");
        if key != "rseries" {assert!(err.contains("test.sp:"),"{err}");}
    }
    let deck = Deck::new("selected\nV1 n 0 1\n.if 0\n.option bogus=2\n.endif\n.options TEMP=25 reltol=1e-5 abstol=1p vntol=1u method=trap");
    assert_eq!(output(deck.run("dc", &["--probe", "v(n)"])), "v(n)\n1\n");
}

#[test]
fn unknown_series_resistance_never_simulates_a_lossless_inductor() {
    let deck = Deck::new(
        "inductor\nV1 in 0 1\nR1 in out 10\nL1 out 0 1m\n.tran 1u 5u\n.options rseries=10",
    );
    for cmd in ["dc", "sim"] {
        let run = deck.run(cmd, &["--probe", "v(out)"]);
        assert!(!run.status.success() && run.stdout.is_empty());
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            err.contains("unknown .options name rseries") && err.contains("resistor in series"),
            "{err}"
        );
    }
    let explicit = Deck::new("winding\nV1 in 0 1\nR1 in out 10\nRw out tap 10\nL1 tap 0 1m");
    assert_eq!(
        output(explicit.run("dc", &["--probe", "v(out)"])),
        "v(out)\n0.5\n"
    );
}

#[test]
fn model_names_are_unique_within_the_selected_lexical_scope() {
    let first = ".model DD d(is=1p)";
    let second = ".MODEL dd d(is=2p)";
    for declarations in [
        format!("{first}\n{second}"),
        format!(".subckt cell pin\n{first}\n{second}\n.ends\nX1 n cell"),
        format!("{first}\n.if 1\n{second}\n.endif"),
        format!("{first}\n.include more.inc"),
    ] {
        let d = Deck::new(&format!("duplicates\nV1 n 0 1\n{declarations}"));
        d.write("more.inc", second);
        let run = d.run("dc", &["--probe", "v(n)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(
            err.contains("duplicate .model dd") && err.contains("first defined at"),
            "{err}"
        );
    }
    let deck = Deck::new(&format!(
        "shadow\nV1 n 0 1\n{first}\n.subckt cell pin\n{second}\n.ends\nX1 n cell\nX2 n cell"
    ));
    assert_eq!(output(deck.run("dc", &["--probe", "v(n)"])), "v(n)\n1\n");
    let deck = Deck::new(&format!(
        "selection\nV1 n 0 1\n.if 1\n{first}\n.else\n{second}\n.endif\n.alter replace\n{second}"
    ));
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(n)"])),
        "alter,v(n)\n0,1\n1,1\n"
    );
}

#[test]
fn signed_two_field_sources_use_transient_defaults() {
    let deck = Deck::new(
        "signed amplitudes
V1 a 0 SIN(0 -1) AC 1
I1 0 b EXP(0 -1m)
R1 b 0 1k
.tran .125 1 0 .0001",
    );
    let mut args = vec!["--probe", "v(a),v(b)"];
    if zams_cli::env_compat::bundled_ngspice(&zams_cli::env_compat::osdi_dir(None).unwrap())
        .is_file()
    {
        args.push("--verify-ngspice");
    }
    let csv = output(deck.run("sim", &args));
    let rows: Vec<Vec<f64>> = csv
        .lines()
        .skip(1)
        .map(|row| row.split(',').map(|s| s.parse().unwrap()).collect())
        .collect();
    // SIN defaults to one cycle per run. EXP starts after one print
    // interval and reaches 1 - exp(-1) of its excursion after two.
    close(rows[0][2], 0., 1e-9);
    close(rows[1][1], -1., 1e-6);
    close(rows[1][2], (-1_f64).exp() - 1., 1e-6);
    close(rows[5][1], 1., 1e-5);
}

#[test]
fn sibling_overrides_resolve_the_same_with_controlled_sources() {
    for extra in ["", "E1 b 0 a 0 1"] {
        let deck = Deck::new(&format!(
            "sibling overrides
.subckt cell p Pi=1m Po=2m
I1 0 p {{Po}}
.ends
X1 a cell Pi=10m Po={{0.8*Pi}}
R1 a 0 1
{extra}"
        ));
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(a)"])),
            "v(a)\n0.008\n"
        );
    }
}

#[test]
fn continued_comma_parameters_shadow_globals_for_both_source_kinds() {
    let deck = Deck::new(
        "local reference
.param vref=1
.subckt cell a b
.param vdd=5
+ ,vref={vdd/2}
V1 a 0 {vref}
B1 b 0 V={vref}
.ends
X1 a b cell
V2 c 0 {vref}",
    );
    for (node, expected) in [("a", 2.5), ("b", 2.5), ("c", 1.)] {
        let probe = format!("v({node})");
        assert_eq!(
            output(deck.run("dc", &["--probe", &probe])),
            format!("{probe}\n{expected}\n")
        );
    }
}

#[test]
fn combined_sources_preserve_dc_ac_and_transient_components() {
    for (volts, amps) in [
        ("SIN(0 1 1k) DC 2 AC 3", "PULSE(0 3 1u 1u 1u 1m 3m) DC 4"),
        ("AC 3 SIN(0 1 1k) DC 2", "DC 4 PULSE(0 3 1u 1u 1u 1m 3m)"),
        ("DC 2 AC 3 SIN(0 1 1k)", "4 PULSE(0 3 1u 1u 1u 1m 3m)"),
        ("2 SIN(0 1 1k) AC 3", "DC 4 PULSE(0 3 1u 1u 1u 1m 3m)"),
        (
            "DC {bias} SIN(0 1 1k) AC 3",
            "{bias*2} pulse (0 3 1u 1u 1u 1m 3m)",
        ),
    ] {
        let make = |v: &str, i: &str| {
            Deck::new(&format!("sources\n.param bias=2\nV1 in 0 {v}\nI1 0 out {i}\nR1 out 0 1\n.tran 100u 1m\n.ac lin 1 10 10"))
        };
        let deck = make(volts, amps);
        for (probe, value) in [("v(in)", 2), ("v(out)", 4)] {
            assert_eq!(
                output(deck.run("dc", &["--probe", probe])),
                format!("{probe}\n{value}\n")
            );
        }
        let ac = output(deck.run("ac", &["--probe", "v(in)"]));
        assert!(ac.ends_with("10,3,0,3,0\n"), "{ac}");
        let reference = make("SIN(0 1 1k) AC 3", "PULSE(0 3 1u 1u 1u 1m 3m)");
        let args = ["--probe", "v(in),v(out)"];
        assert_eq!(
            output(deck.run("sim", &args)),
            output(reference.run("sim", &args))
        );
    }
}

#[test]
fn bare_step_keeps_parameter_when_no_active_top_level_source_matches() {
    for (name, extra) in [
        ("vdd", ".if 0\nVDD other 0 5\n.endif"),
        ("vdd", ".if 0\n.include missing.inc\n.endif"),
        ("vdd", ".if 1\n.include local.inc\n.endif\nX1 other cell"),
        ("ibias", ".if 1\n.lib corners.lib tt\n.endif"),
    ] {
        let d = Deck::new(&format!(
            "parameter sweep\n.param {name}=9\nV1 out 0 {{{name}}}\n.step {name} list 1 2\n{extra}"
        ));
        d.write("local.inc", ".subckt cell n\nVDD n 0 5\n.ends");
        d.write("corners.lib", ".lib tt\n.param scale=3\n.endl tt");
        assert_eq!(
            output(d.run("dc", &["--probe", "v(out)"])),
            format!("{name},v(out)\n1,1\n2,2\n"),
            "{extra}"
        );
    }
}

#[test]
fn bare_step_selects_source_or_parameter_at_each_point() {
    let d = Deck::new(
        "conditional source
.param vdd=9 copy={vdd}
.step param enable list 0 1
.step vdd list 1 2
.if enable
.include supply.inc
.else
Vfallback supply 0 5
.endif
V1 out 0 {copy}",
    );
    d.write("supply.inc", "VDD supply 0 7");
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "enable,vdd,v(out)\n0,1,1\n0,2,2\n1,1,9\n1,2,9\n"
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(supply)"])),
        "enable,vdd,v(supply)\n0,1,5\n0,2,5\n1,1,1\n1,2,2\n"
    );
}

#[test]
fn bare_step_skips_includes_disabled_by_a_later_source() {
    let d = Deck::new(
        "provisional include
.param vdd=9
.step vdd list 1 2
.if vdd<5
.include missing.inc
.endif
.if 1
VDD supply 0 7
.endif
Vout out 0 {vdd}",
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "vdd,v(out)\n1,9\n2,9\n"
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(supply)"])),
        "vdd,v(supply)\n1,1\n2,2\n"
    );
    let active = Deck::new(
        "active include\n.param vdd=9\n.step vdd list 1 2\n.if vdd<5\n.include missing.inc\n.endif\nVout out 0 {vdd}",
    );
    let error = active.run("dc", &["--probe", "v(out)"]);
    assert!(!error.status.success() && error.stdout.is_empty());
    assert!(String::from_utf8_lossy(&error.stderr).contains("cannot open include missing.inc"));
}

#[test]
fn bare_step_reselects_guards_after_binding_an_included_source() {
    let d = Deck::new(
        "guarded supply
.param vdd=9 copy={vdd}
.step param enable list 0 1
.step vdd list 1 2
.if copy>5
Vbefore before 0 9
.else
Vbefore before 0 0
.endif
.if enable
.include supply.inc
.else
Vfallback supply 0 5
.endif
.if vdd>5
Vafter total before {copy}
.else
Vafter total before 0
.endif",
    );
    d.write("supply.inc", "VDD supply 0 7");
    assert_eq!(
        output(d.run("dc", &["--probe", "v(total)"])),
        "enable,vdd,v(total)\n0,1,0\n0,2,0\n1,1,18\n1,2,18\n"
    );
}

#[test]
fn reselecting_guards_can_restore_a_second_parameter_step() {
    let d = Deck::new(
        "two candidate sources
.param vdd=9 vaux=7
.step vdd list 1 2
.step vaux list 3 4
.if vdd<5
Vaux aux 0 5
.endif
.if 1
VDD supply 0 0
.endif
Vout out 0 {vaux}",
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "vdd,vaux,v(out)\n1,3,3\n1,4,4\n2,3,3\n2,4,4\n"
    );
}

#[test]
fn source_steps_leave_same_named_parameter_dependencies_intact() {
    for extra in ["", ".if 1\nR2 out 0 1k\n.endif"] {
        let d = Deck::new(&format!(
            "independent source and parameter
.param V2=1000 copy={{V2}}
V2 out 0 9
I1 0 aux 1m
R1 aux 0 {{copy}}
.step V2 list 1 2
{extra}"
        ));
        assert_eq!(
            output(d.run("dc", &["--probe", "v(out)"])),
            "v2,v(out)\n1,1\n2,2\n"
        );
        assert_eq!(
            output(d.run("dc", &["--probe", "v(aux)"])),
            "v2,v(aux)\n1,1\n2,1\n"
        );
    }
}

#[test]
fn source_steps_rebind_every_point_without_stepping_same_named_parameters_or_locals() {
    for extra in ["", ".if 1\nR1 out 0 1k\n.endif"] {
        let d = Deck::new(&format!(
            "sources\nV2 out 0 DC 1 AC 4\n.step V2 list 1 2 1 -3\n{extra}\n.ac lin 1 10 10"
        ));
        assert_eq!(
            output(d.run("dc", &["--probe", "v(out)"])),
            "v2,v(out)\n1,1\n2,2\n1,1\n-3,-3\n"
        );
        let ac = output(d.run("ac", &["--probe", "v(out)"]));
        assert_eq!(
            ac.lines().filter(|s| s.ends_with(",10,4,0,4,0")).count(),
            4,
            "{ac}"
        );
    }
    let d = Deck::new(
        "local\n.subckt cell n\nV2 n 0 5\n.ends\nX1 out cell\nV2 other 0 0\n.step v2 list 1 2",
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "v2,v(out)\n1,5\n2,5\n"
    );
    let d = Deck::new(
        "param\n.param v2=0\nV2 n 0 9\nI1 0 out 1\nR1 out 0 2\n.step param V2 list 1 2\n.step lin I1 2 1 -1",
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(n)"])),
        "v2,i1,v(n)\n1,2,9\n1,1,9\n2,2,9\n2,1,9\n"
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "v2,i1,v(out)\n1,2,4\n1,1,2\n2,2,4\n2,1,2\n"
    );
}

#[test]
fn transient_crossings_count_from_print_start_and_keep_absolute_at() {
    let deck = Deck::new(
        "delayed crossings
V1 trig 0 PWL(0 0 1 2 2 0 3 2 4 0)
V2 out 0 PWL(0 0 2 2 4 8)
.meas tran atstart when v(trig)=1 rise=1
.meas tran picked find v(out) when v(trig)=1 td=1
.meas tran slope deriv v(out) when v(trig)=1 rise=1
.meas tran later when v(trig)=1 td=3
.meas tran second when v(trig)=1 cross=2
.meas tran dt trig v(trig) val=1 cross=1 targ v(trig) val=1 cross=1 td=3
.meas tran fixed trig at=1 targ v(trig) val=1 rise=1
.meas tran reverse trig v(trig) val=1 rise=1 targ at=1
.tran 0.25 4 2.5",
    );
    let run = deck.run("sim", &["--probe", "v(out)"]);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    for (name, expected) in [
        ("atstart", 2.5),
        ("picked", 3.5),
        ("slope", 3.),
        ("later", 3.5),
        ("second", 3.5),
        ("dt", 1.),
        ("fixed", 1.5),
        ("reverse", -1.5),
    ] {
        let value = log
            .lines()
            .find_map(|l| l.strip_prefix(&format!("{name} = ")))
            .unwrap();
        close(value.parse().unwrap(), expected, 1e-12);
    }
}

#[test]
fn find_when_interpolates_the_requested_probe_at_the_selected_crossing() {
    let d = Deck::new(
        "find\nV1 trig 0 PWL(0 0 1m 2 2m 0 3m 2)\nV2 out 0 PWL(0 0 3m 12)
.tran 0.4m 3m
.meas tran first FIND v(out) WHEN v(trig)=1 rise=1
.measure tran falling find v(out) when v(trig) = 1 fall=last
.meas tran last find v(out,trig) when v(trig)=1 cross=last
.meas tran delayed find v(out) when v(trig)=1 td=1m",
    );
    let run = d.run("sim", &["--probe", "v(out)"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    output(run);
    for (name, expected) in [
        ("first", 2.),
        ("falling", 6.),
        ("last", 9.),
        ("delayed", 6.),
    ] {
        let val = log
            .lines()
            .find_map(|l| l.strip_prefix(&format!("{name} = ")))
            .unwrap();
        close(val.parse().unwrap(), expected, 1e-10);
    }
    let d = Deck::new("divider\nV1 in 0 0\nR1 in out 1\nR2 out 0 1\n.dc V1 0 4 1\n.meas dc result FIND v(out) WHEN v(in)=1.25");
    let run = d.run("dc", &["--probe", "v(out)"]);
    assert!(String::from_utf8_lossy(&run.stderr).contains("result = 6.25000000000000000e-1"));
    output(run);
}

#[test]
fn inductor_ic_and_delayed_transient_measurements_replay_across_workers() {
    let deck = Deck::new(
        "delayed output
.param seed=2m
V1 in 0 PWL(0 0 1n 1 5n 1)
R1 in out 1k
L1 out 0 1u IC={-seed}
.tran .25n 5n 2n
.meas tran low MIN v(in)
.meas tran mean AVG v(in)
.meas tran early MIN v(in) FROM=0",
    );
    let run = |threads| {
        let result = deck.run("sim", &["--probe", "i(l1)", "--threads", threads]);
        let log = String::from_utf8_lossy(&result.stderr);
        let values = ["low", "mean", "early"].map(|name| {
            let prefix = format!("{name} = ");
            log.lines()
                .find_map(|line| line.strip_prefix(&prefix))
                .unwrap_or_else(|| panic!("{log}"))
                .parse::<f64>()
                .unwrap()
        });
        (output(result), values.map(f64::to_bits))
    };
    let serial = run("1");
    assert_eq!(serial, run("20"));
    assert_eq!(serial.1.map(f64::from_bits), [1., 1., 1.]);
}

#[test]
fn transient_measurements_default_to_the_output_start() {
    let d = Deck::new(
        "ramp
V1 in 0 PWL(0 0 10n 10)
R1 in 0 1k
.meas tran low min v(in)
.meas tran mean avg v(in) to=9n
.meas tran early min v(in) from=0
.meas tran full avg v(in) from=0
.meas tran power avg p(in,v1)
.tran 2n 10n 3n
.end",
    );
    let run = d.run("sim", &["--probe", "v(in)"]);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    for (key, expected) in [
        ("low", 3.),
        ("mean", 6.),
        ("early", 3.),
        ("full", 6.5),
        ("power", (1000. - 27.) / 21_000.),
    ] {
        let prefix = format!("{key} = ");
        let value = log
            .lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap();
        close(value.parse().unwrap(), expected, 1e-10);
    }
}

#[cfg(unix)]
#[test]
fn gm_id_accepts_only_dc_tables_as_unswept_operating_points() {
    let deck = Deck::new("");
    compile_mock_mos(&deck.0.join("mos.osdi"));
    let circuit = "gate bias
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0
Vd d 0 0.2
Vg g 0 {bias}
.data corners bias
-0.0
1
1
.enddata";
    deck.write("test.sp", &format!("{circuit}\n.dc sweep data=corners"));
    let run = |threads| output(deck.run("gm-id", &["--threads", threads, "--instance", "M1"]));
    let csv = run("1");
    assert_eq!(csv, run("20"));
    assert_eq!(csv, output(deck.run("dc", &[])));
    // Only the DC table defines bias. An independent OP needs a nominal value.
    let op = deck.run("op", &[]);
    assert_eq!(op.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&op.stderr).contains("undefined parameter bias"));
    assert!(csv.starts_with("corners,bias,instance,gm_S"), "{csv}");
    assert_eq!(csv.lines().count(), 4);
    assert!(csv.contains("\n0,-0,"), "{csv}");
    let override_sweep = output(deck.run(
        "gm-id",
        &[
            "--source", "Vg", "--start", "0", "--stop", "1", "--step", "1",
        ],
    ));
    assert!(override_sweep.starts_with("corners,bias,source_value,"));
    assert_eq!(override_sweep.lines().count(), 7);
    for analysis in [".op", ".step param bias list 0 1\n.op"] {
        deck.write("test.sp", &format!("{circuit}\n.param bias=1\n{analysis}"));
        let bad = deck.run("gm-id", &[]);
        assert!(!bad.status.success() && bad.stdout.is_empty());
        assert!(String::from_utf8_lossy(&bad.stderr).contains("gm-id requires a .dc"));
    }
}

#[test]
fn dc_data_leaves_operating_points_and_studies_at_nominal() {
    let nominal = "reference
.param code=0 rload=100
V1 in 0 2
R1 in out {1k+10*code}
R2 out 0 {rload}
.op";
    let d = Deck::new(&format!(
        "{nominal}\n.data cases rload\n1k\n.enddata\n.dc data=cases\n.end"
    ));
    d.write("control.sp", nominal);
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "cases,rload,v(out)\n0,1000,1\n"
    );
    let mc = ["--runs", "1", "--probe", "v(out)", "--analysis", "op"];
    for (cmd, args) in [("op", &[][..]), ("mc", &mc[..]), ("mc", &mc[..4])] {
        assert_eq!(
            output(d.run(cmd, args)),
            output(d.run_netlist("control.sp", cmd, args))
        );
    }
    let mixed = nominal.replace("reference", MIXED_CONTROL_HEADER);
    d.write(
        "mixed.scs",
        &format!("{mixed}\n.data cases rload\n1k\n.enddata\n.dc data=cases\n.end"),
    );
    d.write("control.scs", &mixed);
    assert_eq!(
        output(d.run_netlist("mixed.scs", "op", &[])),
        output(d.run_netlist("control.scs", "op", &[]))
    );
    d.write(
        "targets.json",
        r#"{"deck":"test.sp","analysis":"op",
        "specs":[{"metric":"v(out)","min":0.9,"max":1.1}]}"#,
    );
    for (kind, plan) in [
        (
            "trim",
            r#"{"deck":"test.sp","analysis":"op","probe":"v(out)",
            "code_param":"code","code_min":0,"code_max":15,"target":1,"tol":0.02}"#,
        ),
        (
            "faults",
            r#"{"deck":"test.sp","analysis":"op","probe":"v(out)",
            "detect_delta":0.3,"min_coverage":1,
            "faults":[{"name":"short","kind":"short_to_gnd","node":"out"}]}"#,
        ),
        (
            "center",
            r#"{"schema":"zams.center/1","design_axes":["code"],"initial":[0],
            "bounds":[[0,15]],"grid_step":[0],"radius":0.25,"radius_min":0.001,
            "max_steps":8,"max_evals":64,"surfaces":[{"spec_name":"deck:targets.json",
            "surface_id":0,"beta":0,"gradient":[0]}]}"#,
        ),
    ] {
        d.write("plan.json", plan);
        let run = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args(["study", kind, "plan.json"])
            .output()
            .unwrap();
        assert_eq!(run.status.code(), Some(1), "{kind}: {run:?}");
    }
}

#[test]
fn noise_sensitivity_uses_its_own_data_rows() {
    let circuit = "noise rows
.param rr=1k
V1 in 0 DC 0 AC 1
R1 in o {rr}
C1 o 0 1n
R2 o 0 10k
.noise v(o) V1 lin 1 100k 100k";
    let d = Deck::new(&format!(
        "{circuit} sweep data=d\n.data d rr\n1k\n3k\n.enddata"
    ));
    d.write("step.sp", &format!("{circuit}\n.step rr list 1k 3k"));
    let args = ["--analysis", "noise", "--probe", "v(o)", "--start", "100k"];
    let csv = output(d.run("sens", &args));
    let rows: Vec<_> = csv
        .lines()
        .skip(1)
        .map(|line| line.split_once(',').unwrap().1)
        .collect();
    let control = output(d.run_netlist("step.sp", "sens", &args));
    assert_eq!(csv.matches(r#""r1""#).count(), 2, "{csv}");
    assert!(rows.into_iter().eq(control.lines().skip(1)), "{csv}");
}

#[test]
fn mixed_spectre_sensitivity_selects_dc_and_noise_tables_independently() {
    let circuit = format!(
        "{MIXED_CONTROL_HEADER}
.param rr=5k
V1 in 0 DC 2 AC 1
R1 in o {{rr}}
C1 o 0 1n
R2 o 0 10k"
    );
    let noise = ".noise v(o) V1 lin 1 100k 100k";
    let d = Deck::new(&format!(
        "{circuit}
.dc data=bias
.data bias rr
1k
2k
.enddata
{noise} sweep data=psd
.data psd rr
3k
4k
.enddata"
    ));
    let dc = ["--probe", "v(o)"];
    let psd = ["--analysis", "noise", "--probe", "v(o)", "--start", "100k"];
    for (args, table, values) in [(&dc[..], "bias", "1k 2k"), (&psd[..], "psd", "3k 4k")] {
        d.write(
            "step.scs",
            &format!("{circuit}\n{noise}\n.step rr list {values}"),
        );
        let csv = output(d.run("sens", args));
        let control = output(d.run_netlist("step.scs", "sens", args));
        assert!(csv.starts_with(&format!("{table},rr,")), "{csv}");
        assert_eq!(csv.matches(r#""r1""#).count(), 2, "{csv}");
        let rows = csv.lines().map(|line| line.split_once(',').unwrap().1);
        assert!(rows.eq(control.lines()), "{csv}\n{control}");
    }
}

#[test]
fn dc_data_measures_each_operating_point_independently() {
    let deck = Deck::new(
        "bias points
.data corners bias
2
1
1
.enddata
V1 in 0 {bias}
R1 in 0 1k
.dc data=corners
.meas dc peak max v(in)
.meas dc bias_at_zero find v(in) at=0
.end",
    );
    let run = deck.run("dc", &["--probe", "v(in)"]);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    assert_eq!(run.stdout, b"corners,bias,v(in)\n0,2,2\n1,1,1\n2,1,1\n");
    for name in ["peak", "bias_at_zero"] {
        let values: Vec<f64> = log
            .lines()
            .filter_map(|s| s.strip_prefix(&format!("{name} = ")))
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(values, [2., 1., 1.], "{log}");
    }
}

#[cfg(unix)]
#[test]
fn dc_device_table_reports_the_same_measurements_and_failures_as_probe_mode() {
    let deck = Deck::new("");
    compile_mock_mos(&deck.0.join("mos.osdi"));
    let circuit = "bias sweep
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0
Vd d 0 0.2
Vg g 0 0";
    for sweep in [
        ".dc Vg 0 1 0.5",
        ".dc Vg list 0 1 0.5",
        ".dc Vg 0 1 0.5 Vd 0.2 0.4 0.2",
    ] {
        deck.write(
            "test.sp",
            &format!(
                "{circuit}\n{sweep}
.meas dc gate when v(g)=0.75 rise=1
.meas dc id_on find i(Vd) at=1
.meas dc drain find @m1[ids] at=1"
            ),
        );
        let probe = deck.run("dc", &["--probe", "v(g)"]);
        let table = deck.run("dc", &[]);
        let log = String::from_utf8_lossy(&table.stderr);
        assert!(
            log.contains("gate = 7.50000000000000000e-1")
                && log.contains("id_on = ")
                && log.contains("drain = 1.00000000000000002e-3"),
            "{log}"
        );
        assert_eq!(table.stderr, probe.stderr);
        output(probe);
        assert!(output(table).contains("instance,gm_S"));
    }
    let data = circuit.replace("Vg g 0 0", "Vg g 0 {bias}");
    deck.write(
        "test.sp",
        &format!(
            "{data}
.data corners bias
0
1
.enddata
.dc data=corners
.meas dc peak max v(g)"
        ),
    );
    let table = deck.run("dc", &[]);
    let log = String::from_utf8_lossy(&table.stderr);
    assert!(
        log.contains("peak = 0.00000000000000000e0")
            && log.contains("peak = 1.00000000000000000e0"),
        "{log}"
    );
    output(table);

    deck.write(
        "test.sp",
        &format!("{circuit}\n.dc Vg 0 1 0.5\n.meas dc missing when v(g)=1.5"),
    );
    let failed = deck.run("dc", &[]);
    assert!(!failed.status.success() && !failed.stdout.is_empty());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("measurement missing did not resolve"));
}

#[test]
fn ac_phase_at_a_transmission_zero_is_unresolved_including_mc() {
    let circuit = "high pass
Vin in 0 dc 0 ac 1
C1 in out 1u
R1 out 0 1k
.ac lin 3 0 200";
    let deck = Deck::new(&format!(
        "{circuit}
.meas ac mid find vp(out) at=50
.meas ac endphase find vp(out) at=100
.meas ac meanphase avg vp(out) from=0 to=64
.meas ac current find ip(vin) when vm(out)=0.1 rise=1
.meas ac meancurrent avg ip(vin) from=32 to=64
.meas ac endcurrent find ip(vin) at=100"
    ));
    let ac = |threads| deck.run("ac", &["--probe", "v(out)", "--threads", threads]);
    let run = ac("1");
    let parallel = ac("20");
    assert_eq!(run.stdout, parallel.stdout);
    assert_eq!(run.stderr, parallel.stderr);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    let measured = |name: &str| {
        log.lines()
            .find_map(|l| l.strip_prefix(&format!("{name} = ")))
            .unwrap()
    };
    assert_eq!(measured("mid"), measured("endphase"));
    assert_eq!(measured("meanphase"), measured("endphase"));
    assert_eq!(measured("current"), measured("endcurrent"));
    assert_eq!(measured("meancurrent"), measured("endcurrent"));

    deck.write(
        "test.sp",
        &format!(
            "{circuit}
.meas ac zero find vp(out) at=0
.meas ac same find vp(out,out) at=50
.meas ac falseedge when vp(out)=45 rise=1
.meas ac valid find vp(out) at=50"
        ),
    );
    let run = deck.run("ac", &["--probe", "v(out)"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("measurement zero did not resolve"));
    let mc = |threads| {
        let run = deck.run(
            "mc",
            &["--analysis", "ac", "--runs", "4", "--threads", threads],
        );
        assert_eq!(run.status.code(), Some(5));
        String::from_utf8(run.stdout).unwrap()
    };
    let csv = mc("1");
    assert_eq!(csv, mc("20"));
    assert_eq!(csv.lines().count(), 5);
    for (i, row) in csv.lines().skip(1).enumerate() {
        let phase = row.strip_prefix(&format!("{i},unresolved,,,,")).unwrap();
        assert_eq!(
            phase.parse::<f64>().unwrap(),
            measured("mid").parse::<f64>().unwrap()
        );
    }
}

#[test]
fn ac_db_crossings_from_zero_magnitude_match_linear_magnitude() {
    let deck = Deck::new(
        "high pass
Vin in 0 dc 0 ac 1
C1 in out 1u
R1 out 0 1k
.ac lin 101 0 100
.meas ac f60 when vdb(out)=-60 rise=1
.meas ac f80 when vdb(out)=-80 rise=1
.meas ac mag60 when vm(out)=1m rise=1
.meas ac bandwidth trig vdb(out) val=-80 rise=1 targ vdb(out) val=-60 rise=1
.meas ac amps when idb(vin)=-120 rise=1
.meas ac magnitude find vm(out) when vdb(out)=-60
.meas ac decibels find vdb(out) when vm(out)=1m
.end",
    );
    let run = deck.run("ac", &["--probe", "v(out)"]);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    let measured = |name: &str| -> f64 {
        log.lines()
            .find_map(|line| line.strip_prefix(&format!("{name} = ")))
            .unwrap()
            .parse()
            .unwrap()
    };
    let wc = std::f64::consts::TAU * 1e-3;
    let f60 = 1e-3 * wc.hypot(1.) / wc;
    for (name, expected) in [
        ("f60", f60),
        ("f80", f60 / 10.),
        ("mag60", f60),
        ("bandwidth", 0.9 * f60),
        ("amps", f60),
        ("magnitude", 1e-3),
        ("decibels", -60.),
    ] {
        close(measured(name), expected, 1e-12);
    }
}

#[test]
fn dc_secant_keeps_the_continuous_behavioral_branch() {
    let d = Deck::new("feedback\nVin in 0 0\nR1 out 0 1\nB1 0 out I=min(1,1.25*v(in))+max(0,2*v(out)-3)\n.dc Vin 0 2 1");
    for threads in ["1", "20"] {
        assert_eq!(
            output(d.run("dc", &["--probe", "v(out)", "--threads", threads])),
            "source_value,v(out)\n0,0\n1,1\n2,1\n"
        );
    }
}

#[cfg(unix)]
#[test]
fn dc_secant_propagates_native_fatal_evaluation() {
    let d = Deck::new("fatal prediction\npre_osdi fixture.osdi\n.model load resistor\nNload in 0 load\nVin in 0 0\n.dc Vin 0 2 1");
    let mock = Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    // Only the damped prediction visits 1.99 V. A retry from 1 V would
    // reach the exact 2 V solution without triggering the fatal return.
    assert!(Command::new("cc")
        .current_dir(&d.0)
        .args(["-shared", "-fPIC", "-O2", "-DDC_PREDICTION_PROBE"])
        .arg(mock.join("mock_resistor.c"))
        .args(["-lm", "-o", "fixture.osdi"])
        .status()
        .unwrap()
        .success());
    for threads in ["1", "20"] {
        let run = d.run("dc", &["--probe", "v(in)", "--threads", threads]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(4));
        assert_eq!(run.stdout, b"source_value,v(in)\n0,0\n1,1\n");
        assert!(
            err.contains("DC solve at vin=2") && err.contains("EvalFailed"),
            "{err}"
        );
    }
    // A singular prediction may retry, but only with the original instance.
    d.write("test.sp","retry\npre_osdi fixture.osdi\n.model load resistor resistance=1\nNload in 0 load\nI1 0 in 0\n.dc I1 0 2 1");
    for threads in ["1", "20"] {
        assert_eq!(
            output(d.run("dc", &["--probe", "v(in)", "--threads", threads])),
            "source_value,v(in)\n0,0\n1,1\n2,2\n"
        );
    }
}

#[test]
fn combined_source_dc_mode_for_sens_mc_and_why() {
    let make = |source: &str| {
        Deck::new(&format!(
            "bias\nV1 in 0 {source}\nV2 aux 0 0\nR1 in out 1\nR2 out 0 1\n.sens v(out)"
        ))
    };
    let combined = make("DC 2 AC 3 SIN(0 1 1k)");
    let bias = make("2");
    let sens = output(combined.run("sens", &[]));
    assert_eq!(sens, output(bias.run("sens", &[])));
    let args = [
        "--source", "V2", "--mean", "0", "--sigma", "0", "--runs", "1", "--probe", "v(in)",
    ];
    assert_eq!(
        output(combined.run("mc", &args)),
        "run,source_value,v(in)\n0,0,2\n"
    );
    let d = Deck::new("conflict\nV1 in 0 DC 2 AC 3 SIN(0 1 1k)\nV2 in 0 0");
    let args = ["--analysis", "dc"];
    let conflict = output(d.run("why", &args));
    d.write("test.sp", "conflict\nV1 in 0 2\nV2 in 0 0");
    assert_eq!(conflict, output(d.run("why", &args)));
}

#[test]
fn current_multiplier_scales_dc_bias_but_keeps_sweep_coordinates() {
    for axis in ["1 3 1", "list 1 2 3"] {
        let d = Deck::new(&format!("bias\nI1 0 out 0 m=2\nR1 out 0 1\n.dc I1 {axis}"));
        assert_eq!(
            output(d.run("dc", &["--probe", "v(out)"])),
            "source_value,v(out)\n1,2\n2,4\n3,6\n"
        );
        assert_eq!(
            output(d.run(
                "mc",
                &["--analysis", "dc", "--probe", "v(out)", "--runs", "1"]
            )),
            "run,status,v(out)\n0,ok,6\n"
        );
    }
}

#[test]
fn current_multiplier_applies_to_each_nested_dc_axis() {
    let d = Deck::new(
        "nested bias
.subckt cell a
I1 0 a 0
.ends
X1 out cell m=2
I2 0 out 9 m=3
R1 out 0 1
.dc X1.I1 1 2 1 I2 3 4 1",
    );
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "outer_value,inner_value,v(out)\n3,1,11\n3,2,13\n4,1,14\n4,2,16\n"
    );
}

#[test]
fn current_multiplier_scales_mc_bias_but_keeps_source_draws() {
    let args = [
        "--source", "I1", "--mean", "1", "--sigma", "0", "--runs", "2", "--probe", "v(out)",
    ];
    for source in [
        "I1 0 out 0 m=2",
        ".param copies=agauss(2,0,1)\nI1 0 out 0 M={copies}",
        "I1 0 out PWL FILE=wave.txt m=2",
    ] {
        let d = Deck::new(&format!("bias\n{source}\nR1 out 0 1"));
        d.write("wave.txt", "0 3\n1 4");
        assert_eq!(
            output(d.run("mc", &args)),
            "run,source_value,v(out)\n0,1,2\n1,1,2\n"
        );
        assert_eq!(
            output(d.run("mc", &[&args[..], &["--analysis", "dc"]].concat())),
            "run,source_value,status,v(out)\n0,1,ok,2\n1,1,ok,2\n"
        );
    }
}

#[test]
fn mixed_current_multiplier_scales_native_and_file_overrides_once() {
    for source in [
        "simulator lang=spice\nI1 0 out 0 AC 3 m={copies}",
        "simulator lang=spice\nI1 0 out PWL FILE=wave.txt AC 3 m={copies}",
        "I1 (0 out) isource dc=0 mag=3 m=copies\nsimulator lang=spice",
        "I1 (0 out) isource type=pwl file=\"wave.txt\" mag=3 m=copies\nsimulator lang=spice",
    ] {
        let deck = Deck::new(&format!(
            "simulator lang=spectre
parameters copies=2
load (out 0) resistor r=1
{source}
.dc I1 1 3 1"
        ));
        deck.write("wave.txt", "0 3\n1 4");
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(out)"])),
            "source_value,v(out)\n1,2\n2,4\n3,6\n"
        );
        let ac = output(deck.run("ac", &["--probe", "v(out)", "--start", "1"]));
        assert_eq!(ac.lines().nth(1).unwrap().split(',').nth(1), Some("6"));
    }
}

#[test]
fn nested_current_multipliers_keep_native_and_file_biases_independent() {
    let deck = Deck::new(
        "simulator lang=spectre
load (out 0) resistor r=1
simulator lang=spice
I1 0 out 0 m=2
I2 0 out PWL FILE=wave.txt m=3
.dc I1 1 2 1 I2 3 4 1",
    );
    deck.write("wave.txt", "0 0\n1 1");
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "outer_value,inner_value,v(out)\n3,1,11\n3,2,13\n4,1,14\n4,2,16\n"
    );
}

#[test]
fn current_switch_distinguishes_explicit_teraohm_from_gmin_default() {
    for form in ["conductance", "branch"] {
        let deck = Deck::new(&format!(
            "switch leakage
Vsense ctrl 0 0
Vfixed a 0 1
Vdefault b 0 1
W1 a 0 Vsense fixed
W2 b 0 Vsense implicit
.model fixed csw(it=1 roff=1T)
.model implicit csw(it=1)
.options gmin=1u switch={form}"
        ));
        for (probe, expected) in [("i(vfixed)", -1e-12), ("i(vdefault)", -1e-6)] {
            let csv = output(deck.run("dc", &["--probe", probe]));
            close(
                csv.lines().nth(1).unwrap().parse().unwrap(),
                expected,
                1e-20,
            );
        }
    }
}

#[test]
fn source_steps_preserve_current_multiplier() {
    let d = Deck::new("multiplier\nI1 0 out 9 m=3\nR1 out 0 1\n.step I1 list 1 2");
    assert_eq!(
        output(d.run("dc", &["--probe", "v(out)"])),
        "i1,v(out)\n1,3\n2,6\n"
    );
}

fn sensitivity_row(csv: &str, name: &str) -> Vec<f64> {
    let key = format!("\"{name}\",");
    let mut rows = csv.lines().filter_map(|line| line.split_once(&key));
    let (_, values) = rows
        .next()
        .unwrap_or_else(|| panic!("missing {name} in {csv}"));
    assert!(rows.next().is_none(), "duplicate {name} in {csv}");
    values.split(',').map(|s| s.parse().unwrap()).collect()
}

#[test]
fn issue_2128_ac_sens_with_weakly_clamped_pad_and_series_wire() {
    let pad = "AC-coupled pad with a segmented wire and two clamp diodes
Vdd vdd 0 1.8
Vin a 0 DC 0 AC 1
C1 a w 1p
R1 w w1 0.1
R2 w1 w2 0.1
R3 w2 out 0.1
D1 0 out dx
D2 out vdd dx
C2 out 0 1p
.model dx d(is=1e-15 cjo=0.2p)
.end";
    let args = ["sens", "test.sp", "--probe", "v(out)", "--start", "10meg"];
    let unequal = pad
        .replace("R1 w w1 0.1", "R1 w w1 0.05")
        .replace("R2 w1 w2 0.1", "R2 w1 w2 0.3");
    let contacts = pad
        .replace(
            "R1 w w1 0.1\nR2 w1 w2 0.1\nR3 w2 out 0.1",
            "R1 w w1 1\nR2 w1 out 1",
        )
        .replace("cjo=0.2p", "cjo=0.2p rs=0.5");
    // With capacitance on only the lower diode, Vdd affects the AC
    // divider through the pad's DC bias. Identical capacitances would
    // cancel the two contributions from motion of the pad.
    let biased = unequal.replace(
        "D2 out vdd dx",
        "D2 out vdd upper\n.model upper d(is=1e-15)",
    );
    for src in [pad, &unequal, &contacts, &biased] {
        let deck = Deck::new(src);
        let result = String::from_utf8(super::deterministic_cli(&deck.0, &args, 0)).unwrap();
        let slope = sensitivity_row(&result, "c1")[1];
        // Re-solve DC and AC at +/- 0.1% of each parameter.
        let ac = |from: &str, to: &str| {
            deck.write("test.sp", &src.replace(from, to));
            let csv = output(deck.run("ac", &args[2..]));
            csv.lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        let fd = (ac("C1 a w 1p", "C1 a w 1.001p") - ac("C1 a w 1p", "C1 a w 0.999p")) / 2e-15;
        close(slope / fd, 1., 1e-6);
        if src == biased {
            let bias_fd =
                (ac("vdd 0 1.8", "vdd 0 1.8018") - ac("vdd 0 1.8", "vdd 0 1.7982")) / 0.0036;
            close(sensitivity_row(&result, "vdd.dc")[1] / bias_fd, 1., 0.005);
        } else {
            close(slope / 2.45986e11, 1., 1e-5);
        }
    }
}

#[test]
fn issue_2128_ac_sens_rejects_a_weak_wire_behind_a_resistive_supply() {
    // The supply's 1 S shunt shares a block with the wire, but only
    // the two 1 pS clamps hold the wire's bias against assembly error.
    let deck = Deck::new(
        "AC-coupled pad with a weak tie to a resistive supply
Vdd supply 0 1.8
Rsupply supply vdd 1
Vin a 0 DC 0 AC 1
C1 a w 1p
Rcontact w3 out 1
R3 w2 w3 1m
R2 w1 w2 3m
R1 w w1 0.5m
D1 0 out dx
D2 out vdd upper
C2 out 0 1p
.model dx d(is=1e-15 cjo=0.2p)
.model upper d(is=1e-15)
.end",
    );
    for threads in ["1", "4"] {
        let args = [
            "--probe",
            "v(out)",
            "--start",
            "10meg",
            "--threads",
            threads,
        ];
        // Establish that the forward bias and AC solve succeed. A DC
        // portfolio failure can also mention a singular matrix block.
        output(deck.run("ac", &args));
        let out = deck.run("sens", &args);
        assert_eq!(out.status.code(), Some(4), "{out:?}");
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(error.starts_with("zams: singular matrix block"), "{error}");
    }
}

#[test]
fn issue_1337_spectre_relay_sens_uses_the_cubic_contact_law() {
    use zams_solve::Complex64 as Z;
    let source = include_str!("../../../../tests/fixtures/issues/1337/relay.scs");
    for (control, fraction) in [("2", 1.), ("-1", 0.), ("0.25", 0.15625)] {
        let deck = Deck::new(&source.replace("dc=2", &format!("dc={control}")));
        let dc = output(deck.run("sens", &["--probe", "v(out)"]));
        let ac = output(deck.run("sens", &["--probe", "v(out)", "--start", "1meg"]));
        let g = fraction / 100. + (1. - fraction) / 100000.;
        let denom = Z::new(1. + 1000. * g, std::f64::consts::TAU * 1e6 * 1000. * 1e-11);
        for (axis, r, weight) in [
            ("s1.rclosed", 100., fraction),
            ("s1.ropen", 100000., 1. - fraction),
        ] {
            let d = sensitivity_row(&dc, axis);
            let a = sensitivity_row(&ac, axis);
            assert_eq!(d[0], r);
            assert_eq!(a[0], r);
            let numerator = 1000. * weight / (r * r);
            close(d[1], numerator / denom.re.powi(2), 1e-15);
            let expected = Z::new(numerator, 0.) / (denom * denom);
            close(a[1], expected.re, 1e-14);
            close(a[2], expected.im, 1e-14);
        }
    }
    let nested = source
        .replace("S1 (out", "subckt cell (out c)\nS1 (out")
        .replace("Co (out", "ends cell\nX1 (out c) cell m=2\nCo (out");
    let dc = output(Deck::new(&nested).run("sens", &["--probe", "v(out)"]));
    close(
        sensitivity_row(&dc, "x1.s1.rclosed")[1],
        2000. / 2100_f64.powi(2),
        1e-15,
    );
    assert_eq!(sensitivity_row(&dc, "x1.s1.ropen")[1], 0.);
}

#[test]
fn issue_1338_port_sens_matches_a_source_and_series_resistor() {
    let spice = include_str!("../../../../tests/fixtures/issues/1338/port.sp");
    let spectre = include_str!("../../../../tests/fixtures/issues/1338/port.scs");
    let equivalent =
        Deck::new(&spice.replace("P1 a 0 port=1 z0=50 dc=0.3", "Vp p 0 0.3\nRp p a 50"));
    for source in [spice, spectre] {
        let deck = Deck::new(source);
        for args in [
            &["--probe", "v(out)"][..],
            &["--probe", "v(out)", "--start", "1meg"],
        ] {
            let table = output(deck.run("sens", args));
            let reference = output(equivalent.run("sens", args));
            for (name, other) in [("p1.dc", "vp.dc"), ("p1.z0", "rp")] {
                let expected = sensitivity_row(&reference, other);
                let actual = sensitivity_row(&table, name);
                assert_eq!(actual.len(), expected.len());
                for (got, want) in actual.into_iter().zip(expected) {
                    close(got, want, 1e-14);
                }
            }
        }
        let top = output(deck.run("sens", &["--probe", "v(out)", "--top-k", "1"]));
        close(sensitivity_row(&top, "p1.dc")[1], 0.7476635514018691, 1e-14);
    }
}

#[test]
fn voltage_port_sensitivity_preserves_explicit_ac_magnitude_and_phase() {
    let source = include_str!("../../../../tests/fixtures/issues/1338/port.sp");
    let run = |card: &str| {
        let deck = Deck::new(&source.replace("P1 a 0 port=1 z0=50 dc=0.3", card));
        output(deck.run("sens", &["--probe", "v(out)", "--start", "1meg"]))
    };
    for ac in ["AC 0.75 30", "AC 0 30", ""] {
        let port = run(&format!("V1 a 0 DC 0.3 {ac} PORTNUM 1 Z0 50"));
        let reference = run(&format!("Vp p 0 DC 0.3 {ac}\nRp p a 50"));
        for (name, other) in [
            ("v1.dc", "vp.dc"),
            ("v1.z0", "rp"),
            ("v1.acmag", "vp.acmag"),
            ("v1.acphase", "vp.acphase"),
        ] {
            if ac.is_empty() && name.starts_with("v1.ac") {
                assert!(!port.contains(name), "{port}");
                continue;
            }
            let actual = sensitivity_row(&port, name);
            let expected = sensitivity_row(&reference, other);
            assert_eq!(actual.len(), expected.len());
            for (got, want) in actual.into_iter().zip(expected) {
                close(got, want, 1e-14);
            }
        }
    }
}

#[test]
fn issue_1338_port_axes_cover_noise_transient_and_driven_hb() {
    let source = include_str!("../../../../tests/fixtures/issues/1338/port.sp");
    let deck = Deck::new(source);
    let psd = |r| {
        let d = Deck::new(&source.replace("z0=50", &format!("z0={r}")));
        output(d.run("noise", &[]))
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    // Vary both the port's loading and its 290 K noise density.
    let expected = (psd(50.01) - psd(49.99)) / 0.02;
    for noise in [
        output(deck.run("sens", &["--analysis", "noise", "--probe", "v(out)"])),
        output(deck.run("noise", &["--sens"])),
    ] {
        close(
            sensitivity_row(&noise, "p1.z0")[1],
            expected,
            expected.abs() * 1e-6,
        );
        assert_eq!(sensitivity_row(&noise, "p1.dc")[1], 0.);
    }
    for flags in [&[][..], &["--checkpoints", "2"]] {
        let args = [&["--analysis", "tran", "--probe", "v(out)"][..], flags].concat();
        let tran = output(deck.run("sens", &args));
        close(
            sensitivity_row(&tran, "p1.dc")[1],
            0.7476635514018691,
            1e-12,
        );
        close(
            sensitivity_row(&tran, "p1.z0")[1],
            -0.0001537252161760854,
            1e-14,
        );
    }
    let hb = Deck::new(
        &source
            .replace("DC 0.2 AC 1", "SIN(0.2 0.1 1meg)")
            .replace(".end", ".hb 1meg 3\n.end"),
    );
    let table = output(hb.run("hb", &["--sens", "v(out)", "--sens-harmonics", "0"]));
    close(
        sensitivity_row(&table, "p1.dc")[3],
        0.7476635514018691,
        1e-12,
    );
    close(
        sensitivity_row(&table, "p1.z0")[3],
        -0.0001537252161760854,
        1e-14,
    );
}

#[test]
fn pwl_file_dc_sensitivity_uses_initial_level_unless_overridden() {
    let deck = Deck::new(
        "divider
V1 a 0 PWL FILE=w.txt AC 1
I1 0 b DC 1m PWL FILE=w.txt
R1 a b 1k
R2 b 0 1k
.sens v(b)
.end",
    );
    deck.write("w.txt", "0 2\n1u 2\n2u 3\n");
    let csv = output(deck.run_exact_workers("sens", &[], &["4", "8"]));
    assert_eq!(sensitivity_row(&csv, "v1.dc"), [2., 0.5]);
    assert_eq!(sensitivity_row(&csv, "i1.dc"), [0.001, 500.]);
    let direct = output(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .arg("test.sp")
            .output()
            .unwrap(),
    );
    assert!(direct.contains("v1.dc = 5.00000000e-1"), "{direct}");
}

#[test]
fn sensitivity_includes_file_phasors_and_current_controlled_switches() {
    for formulation in ["branch", "conductance"] {
        for (control, r, active) in [(1, 4., "w1.ron"), (0, 12., "w1.roff")] {
            let deck = Deck::new(&format!(
                "file driven divider
.options switch={formulation}
V1 p 0 PWL FILE=wave.txt AC 2 450
I1 0 out PWL FILE=zero.txt AC 0 -90
I2 0 out PWL FILE=zero.txt
R1 p out 4
W1 out 0 Vs contact
Vs ctrl 0 0
Ic 0 ctrl {control}
.model contact CSW(ron=4 roff=12 it=.5)"
            ));
            deck.write("wave.txt", "0 2\n1 3");
            deck.write("zero.txt", "0 0\n1 0");
            let ac = output(deck.run("sens", &["--probe", "v(out)", "--start", "1000"]));
            let dc = output(deck.run("sens", &["--probe", "v(out)"]));
            assert!(!ac.contains("\"i2.") && !ac.contains("\"v1.dc\""));
            assert!(!dc.contains(".ac"));
            let row = |csv: &str, label: &str| -> Vec<f64> {
                let key = format!("\"{label}\",");
                let values: Vec<_> = csv.lines().filter_map(|l| l.split_once(&key)).collect();
                assert_eq!(values.len(), 1, "{csv}");
                values[0].1.split(',').map(|v| v.parse().unwrap()).collect()
            };
            let gain = r / (4. + r);
            close(row(&dc, "v1.dc")[1], gain, 1e-14);
            close(row(&dc, "i2.dc")[1], 4. * gain, 1e-14);
            for (label, value, re, im) in [
                ("v1.acmag", 2., 0., gain),
                ("v1.acphase", 450., -2f64.to_radians() * gain, 0.),
                ("i1.acmag", 0., 0., -4. * gain),
                ("i1.acphase", -90., 0., 0.),
            ] {
                let a = row(&ac, label);
                assert_eq!(a[0], value);
                close(a[1], re, 1e-14);
                close(a[2], im, 1e-14);
            }
            for (name, nominal) in [("w1.ron", 4.), ("w1.roff", 12.)] {
                let d = if name == active {
                    8. / (4. + r).powi(2)
                } else {
                    0.
                };
                let a = row(&ac, name);
                assert_eq!(a[0], nominal);
                close(a[1], 0., 1e-14);
                close(a[2], d, 1e-14);
                close(row(&dc, name)[1], d, 1e-14);
            }
        }
    }
}

#[test]
fn spectre_file_sensitivity_keeps_declared_phase_at_zero_magnitude() {
    let deck = Deck::new(
        r#"simulator lang=spectre
drive (p 0) vsource type=pwl file="wave.txt" mag=0 phase=450
load (p 0) resistor r=4"#,
    );
    deck.write("wave.txt", "0 2\n1 3");
    let csv = output(deck.run("sens", &["--probe", "i(drive)", "--start", "1000"]));
    let row = csv
        .lines()
        .find(|line| line.contains("\"drive.acmag\",0,"))
        .unwrap();
    close(
        row.rsplit(',').next().unwrap().parse().unwrap(),
        -0.25,
        1e-14,
    );
    assert!(csv.contains("\"drive.acphase\",450,"));
}

#[test]
fn issue_1992_gear_samples_the_limiter_at_the_interpolated_control_voltage() {
    for source in ["B1 out 0 V=", "E2 out 0 VALUE="] {
        let deck = Deck::new(&format!(
            "limiter with an independent RC load
Vin in 0 PWL(0 -1 10n 1 20n -1)
E1 x 0 in 0 2
{source}{{0.9+0.9*tanh(50*(v(x)+0.64))}}
Rout out 0 1k
R1 in c 1k
C1 c 0 1p
.tran 1n 20n"
        ));
        for method in [&[][..], &["--method", "gear"]] {
            let args = [&["--probe", "v(out)"][..], method].concat();
            let csv = output(deck.run("sim", &args));
            assert_eq!(csv.lines().count(), 21);
            for row in csv.lines().skip(1) {
                let (time, value) = row.split_once(',').unwrap();
                let x = 2. - 0.4 * (time.parse::<f64>().unwrap() * 1e9 - 10.).abs();
                let value = value.parse::<f64>().unwrap();
                assert!((0.0..=1.8).contains(&value), "{row}");
                close(value, 0.9 + 0.9 * (50. * (x + 0.64)).tanh(), 1e-12);
            }
            output(deck.run("sim", &[&args[..], &["--wave-out", "out.zwf"]].concat()));
            let hits = output(
                Command::new(env!("CARGO_BIN_EXE_zams"))
                    .current_dir(&deck.0)
                    .args([
                        "wave", "find", "out.zwf", "--probe", "v(out)", "--cross", "-0.1",
                    ])
                    .output()
                    .unwrap(),
            );
            assert_eq!(hits.trim(), "row,time_s,direction");
        }
    }
}

#[test]
fn issue_1992_cascaded_limiters_use_resampled_controls_in_dependency_order() {
    // Put the consumer first in both deck and probe order. Its control must
    // also be resampled when it is absent from the requested columns.
    let deck = Deck::new(
        "cascaded limiters
Vin in 0 PWL(0 -1 10n 1 20n -1)
B2 out 0 V={tanh(2*v(x))}
B1 x 0 V={0.9+0.9*tanh(50*(2*v(in)+0.64))}
Rout out 0 1k
R1 in c 1k
C1 c 0 1p
.tran 1n 20n",
    );
    for method in [&[][..], &["--method", "gear"]] {
        let run = |probes| output(deck.run("sim", &[&["--probe", probes][..], method].concat()));
        let both = run("v(out),v(x)");
        let single = run("v(out)");
        assert_eq!(both.lines().count(), 21);
        assert_eq!(single.lines().count(), 21);
        for (row, one) in both.lines().zip(single.lines()).skip(1) {
            let (prefix, x) = row.rsplit_once(',').unwrap();
            assert_eq!(prefix, one);
            let out = one.split_once(',').unwrap().1.parse::<f64>().unwrap();
            close(out, (2. * x.parse::<f64>().unwrap()).tanh(), 1e-12);
        }
    }
}

#[test]
fn issue_1992_closed_loop_limiter_keeps_the_solved_output() {
    let deck = Deck::new(
        "closed-loop limiter
Vin in 0 PWL(0 2 10u 1 20u 2 30u 1)
B1 out 0 V={15*tanh(1e5*(v(in)-v(fb))/15)}
R1 out fb 9k
R2 fb 0 1k
R3 out c 1k
C1 c 0 1n
.tran 0.1u 30u",
    );
    for method in [&[][..], &["--method", "gear"]] {
        let csv = output(deck.run("sim", &[&["--probe", "v(out),v(fb)"][..], method].concat()));
        assert_eq!(csv.lines().count(), 301);
        for row in csv.lines().skip(1) {
            let mut fields = row.split(',').skip(1).map(|s| s.parse::<f64>().unwrap());
            let out = fields.next().unwrap();
            let fb = fields.next().unwrap();
            assert!((9.99..=15.01).contains(&out), "{method:?} {row}");
            // Even when the law stays on the right rail, re-evaluating it
            // at interpolated controls can violate the divider equation.
            close(out, 10. * fb, 1e-8);
        }
    }
}

#[test]
fn issue_1992_delayed_feedback_samples_the_launch_voltage() {
    let deck = Deck::new(
        "delayed feedback
Vin in 0 PWL(0 0 1n 0 3n 2)
E1 out 0 VALUE={tanh(100*v(in)+0.25*v(out))} TD=995p
.tran 20p 2.5n",
    );
    // Until the second delay elapses after 1 ns the feedback tap is zero.
    // At 2 ns the launch sees 5 mV on the input, inside the steep ramp.
    for method in [&[][..], &["--method", "gear"]] {
        let csv = output(deck.run("sim", &[&["--probe", "v(out)"][..], method].concat()));
        assert_eq!(csv.lines().count(), 126);
        for row in csv.lines().skip(1) {
            let (time, v) = row.split_once(',').unwrap();
            let input = (time.parse::<f64>().unwrap() * 1e9 - 1.995).max(0.);
            close(v.parse().unwrap(), (100. * input).tanh(), 1e-10);
        }
    }
}

#[test]
fn print_grid_preserves_behavioral_voltage_clamps() {
    let deck = Deck::new(
        "clamp\nB1 out 0 V=min(1,time/100n)\nB2 0 rev V=max(-1,-time/100n)\n\
        R1 out 0 1k\nR2 rev 0 1k\n.tran 3n 200n 0 40n\n.end",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out),v(rev)"]));
    assert_eq!(csv.lines().count(), 68);
    for row in csv.lines().skip(1) {
        let mut fields = row.split(',').map(|s| s.parse::<f64>().unwrap());
        let expected = (fields.next().unwrap() / 100e-9).min(1.);
        for value in fields {
            close(value, expected, 1e-13);
        }
    }
}

#[test]
fn mc_step_list_uses_each_trials_parameter_draw() {
    let deck = Deck::new(
        "random sweep\n.param base=agauss(1,0.1,1)\n\
        .step param supply list {base} {base+0.25}\nV1 out 0 {supply}\nV2 ref 0 {base}\nR1 out 0 1k\n.end",
    );
    let run = |threads, scalar| {
        let mut args = vec![
            "--runs",
            "4",
            "--seed",
            "27",
            "--threads",
            threads,
            "--probe",
            if scalar { "v(ref),v(out)" } else { "v(out)" },
        ];
        if scalar {
            args.extend(["--analysis", "dc"]);
        }
        output(deck.run("mc", &args))
    };
    for scalar in [false, true] {
        let csv = run("1", scalar);
        assert_eq!(csv, run("4", scalar));
        let mut draws = vec![];
        for (i, row) in csv.lines().skip(1).enumerate() {
            let fields: Vec<_> = row.split(',').collect();
            let supply = fields[0].parse::<f64>().unwrap();
            assert_eq!(fields[1], (i % 4).to_string());
            close(fields.last().unwrap().parse().unwrap(), supply, 1e-12);
            if scalar {
                assert_eq!(fields[2], "ok");
                let base = fields[3].parse::<f64>().unwrap();
                close(supply, base + (i / 4) as f64 * 0.25, 1e-12);
            }
            if i < 4 {
                draws.push(supply);
            } else {
                close(supply, draws[i - 4] + 0.25, 1e-12);
            }
        }
        assert_eq!(csv.lines().count(), 9);
        assert!(draws.windows(2).all(|pair| pair[0] != pair[1]));
    }
}

#[test]
fn delayed_carrier_print_sample_one_ulp_below_td_uses_right_limit() {
    let deck = Deck::new("burst\nV1 a 0 AM(0 1 0 1 5 5u 0 90)\nR1 a 0 1\n.tran 1u 10u");
    let csv = output(deck.run("sim", &["--probe", "v(a)"]));
    let rows: Vec<_> = csv
        .lines()
        .skip(1)
        .map(|s| s.split_once(',').unwrap())
        .collect();
    assert_eq!(rows.len(), 10);
    assert_eq!(rows[3].1.parse::<f64>().unwrap(), 0.);
    close(rows[4].0.parse().unwrap(), 5e-6, 1e-21);
    close(rows[4].1.parse().unwrap(), 1., 1e-12);
}

#[test]
fn delayed_carrier_print_samples_never_interpolate_across_td() {
    for td in [0.25, 0.250001] {
        let deck = Deck::new(&format!(
            "burst\nVfm fm 0 SFFM(0 1 5 0 1 {td} 0 90)\n\
             Iam 0 am AM(0 1 0 1 5 {td} 0 90)\nRfm fm 0 1\nRam am 0 1\n.tran .01 .3"
        ));
        let args = ["--probe", "v(fm),v(am)"];
        let csv = output(deck.run("sim", &args));
        for row in csv.lines().skip(1) {
            let mut values = row.split(',').map(|x| x.parse::<f64>().unwrap());
            let t = values.next().unwrap();
            for value in values {
                if t < td {
                    assert_eq!(value, 0., "{row}");
                } else {
                    close(value, (10. * std::f64::consts::PI * (t - td)).cos(), 2e-3);
                }
            }
        }
        if zams_cli::env_compat::bundled_ngspice(&zams_cli::env_compat::osdi_dir(None).unwrap())
            .is_file()
        {
            assert_eq!(
                output(deck.run("sim", &[args[0], args[1], "--verify-ngspice"])),
                csv
            );
        }
    }
}

#[test]
fn delayed_carriers_gate_the_offset_until_each_source_starts() {
    let deck = Deck::new(
        "offsets\nVam a 0 AM(1 0 0 1 5 .25)\nVfm b 0 SFFM(1 0 5 0 1 .125)\n\
         R1 a 0 1\nR2 b 0 1\n.tran .0625 .375",
    );
    let mut args = vec!["--probe", "v(a),v(b)"];
    if zams_cli::env_compat::bundled_ngspice(&zams_cli::env_compat::osdi_dir(None).unwrap())
        .is_file()
    {
        args.push("--verify-ngspice");
    }
    let csv = output(deck.run("sim", &args));
    let rows = csv.lines().skip(1).collect::<Vec<_>>();
    assert_eq!(rows.len(), 6);
    for row in rows {
        let mut values = row.split(',').map(|v| v.parse::<f64>().unwrap());
        let t = values.next().unwrap();
        for td in [0.25, 0.125] {
            assert_eq!(
                values.next().unwrap(),
                if t < td { 0. } else { 1. },
                "{row}"
            );
        }
    }
}

#[test]
fn delayed_carriers_integrate_with_both_limits_at_td() {
    let deck = Deck::new(
        "delayed carriers\nVfm fm 0 SFFM(0 1 5 0 1 0.25 0 90)\n\
        Iam 0 am AM(0 1 0 1 5 0.25 0 90)\nRfm fm 0 1\nRam am 0 1\n\
        .tran .01 .3\n.meas tran before_fm integ v(fm) from=0 to=.25\n\
        .meas tran before_am integ v(am) from=0 to=.25\n\
        .meas tran after_fm integ v(fm) from=.25 to=.3\n\
        .meas tran after_am integ v(am) from=.25 to=.3\n.end",
    );
    let run = deck.run("sim", &["--json"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    output(run);
    for name in ["fm", "am"] {
        let area = |side: &str| {
            let prefix = format!("{side}_{name} = ");
            log.lines()
                .find_map(|s| s.strip_prefix(&prefix))
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        assert_eq!(area("before"), 0.);
        close(area("after"), 1. / (10. * std::f64::consts::PI), 2e-6);
    }
}

#[test]
fn subcircuit_globals_only_apply_when_instantiated() {
    for extra in ["", "Ecopy unused 0 supply 0 1"] {
        for (call, current) in [("", -500e-6), ("Xbind bind", -800e-6)] {
            let deck = Deck::new(&format!(
                "global scope
Vdd supply 0 1
Vbias mid 0 0.2
.subckt divider p
R1 p mid 1k
R2 mid 0 1k
.ends
Xload supply divider
.subckt bind
.GLOBAL MID
.ends
{call}
{extra}"
            ));
            let csv = output(deck.run("dc", &["--probe", "i(vdd)"]));
            close(csv.lines().nth(1).unwrap().parse().unwrap(), current, 1e-12);
        }
    }
}

#[test]
fn duplicate_subcircuits_keep_the_first_definition_for_all_calls() {
    for extra in ["", "Ecopy unused 0 supply 0 1"] {
        for duplicate in [
            ".subckt LOAD p\nR2 p 0 2k\n.ends",
            ".include other.inc",
            ".if 1\n.include other.inc\n.endif",
            ".if 0\n.include other.inc\n.endif",
        ] {
            let deck = Deck::new(&format!(
                "duplicate definitions
Vdd supply 0 1
.subckt load p
R1 p 0 1k
.ends
Xbefore supply load
{duplicate}
Xafter supply load
{extra}"
            ));
            deck.write("other.inc", ".subckt LOAD p\nR2 p 0 2k\n.ends");
            let run = deck.run("dc", &["--probe", "i(vdd)"]);
            let err = String::from_utf8_lossy(&run.stderr);
            if duplicate.starts_with(".if 0") {
                assert!(!err.contains("duplicate .subckt"), "{err}");
            } else {
                let origin = if duplicate.starts_with(".subckt") {
                    "test.sp:7"
                } else {
                    "other.inc:1"
                };
                assert!(
                    err.contains("warning:")
                        && err.contains(&format!(
                            "{origin}: duplicate .subckt load in the same scope"
                        ))
                        && err.contains("first defined at")
                        && err.contains("test.sp:3), keeping first definition"),
                    "{err}"
                );
            }
            let csv = output(run);
            close(csv.lines().nth(1).unwrap().parse().unwrap(), -2e-3, 1e-12);
        }
    }
}

#[test]
fn sibling_includes_can_share_a_subcircuit_file() {
    let deck = Deck::new(
        "shared cell
Vdd supply 0 1
.include left.inc
.include right.inc",
    );
    let cell = ".subckt load p\nR1 p 0 1k\n.ends";
    deck.write("cell.inc", cell);
    for (left, right, origin) in [
        (cell, ".subckt LOAD p\nR2 p 0 2k\n.ends", "right.inc"),
        (".include cell.inc", ".include cell.inc", "cell.inc"),
    ] {
        deck.write("left.inc", &format!("{left}\nXleft supply load"));
        deck.write("right.inc", &format!("{right}\nXright supply load"));
        let run = deck.run("dc", &["--probe", "i(vdd)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            err.contains(&format!("{origin}:1: duplicate .subckt load")),
            "{err}"
        );
        let csv = output(run);
        close(csv.lines().nth(1).unwrap().parse().unwrap(), -2e-3, 1e-12);
    }
}

#[test]
fn subcircuit_names_can_be_reused_in_distinct_scopes_but_not_in_spectre() {
    let deck = Deck::new(
        "lexical scopes
Vdd supply 0 1
.subckt load p
R1 p 0 1k
.ends
.subckt container p
.subckt load p
R2 p 0 2k
.ends
Xinner p load
.ends
Xouter supply load
Xcontainer supply container",
    );
    let csv = output(deck.run("dc", &["--probe", "i(vdd)"]));
    close(csv.lines().nth(1).unwrap().parse().unwrap(), -1.5e-3, 1e-12);
    deck.write(
        "test.sp",
        "simulator lang=spectre
subckt load (p)
r1 (p 0) resistor r=1k
ends load
subckt load (p)
r2 (p 0) resistor r=2k
ends load
vdd (supply 0) vsource dc=1
x1 (supply) load",
    );
    let run = deck.run("dc", &["--probe", "i(vdd)"]);
    assert!(!run.status.success());
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("duplicate Spectre declaration load"),
        "{run:?}"
    );
}

#[test]
fn spectre_ground_preserves_spice_aliases_and_global_supplies() {
    let spice = Deck::new("SPICE ground\nV1 vdd GND 1\nR1 out gnd 1k\nR2 vdd out 1k");
    let reference = output(spice.run("dc", &["--probe", "v(out)"]));
    close(
        reference.lines().nth(1).unwrap().parse().unwrap(),
        0.5,
        1e-12,
    );
    let deck = Deck::new(
        "simulator lang=spectre
global 0 vdd
parameters gnd=1
gnd (vdd 0) vsource dc=max(gnd,0)
subckt load (p)
r (vdd p) resistor r=1k
ends
x out load
simulator lang=spice
R1 out GND 1k",
    );
    let named = Deck::new(
        "simulator lang=spectre
drive (vdd 0) vsource dc=max(1,0)
subckt load (gnd)
r (vdd gnd) resistor r=1k
r2 (gnd 0) resistor r=1k
ends
x out load
global 0 vdd",
    );
    for threads in ["1", "20"] {
        for circuit in [&deck, &named] {
            let csv = output(circuit.run("dc", &["--probe", "v(out)", "--threads", threads]));
            assert_eq!(csv, reference);
        }
    }
}

#[test]
fn spectre_selects_subcircuit_globals_before_lowering_spice_cards() {
    for cell in [
        "subckt bind (p)\nglobal mid\nends bind",
        "simulator lang=spice\n.subckt bind p\n.GLOBAL MID\n.ends bind\nsimulator lang=spectre",
    ] {
        for (call, current) in [("", -500e-6), ("Xbind (supply) bind", -800e-6)] {
            let deck = Deck::new(&format!(
                "simulator lang=spectre
Vdd (supply 0) vsource dc=1
Vbias (mid 0) vsource dc=0.2
subckt divider (p)
R1 (p mid) resistor r=1k
R2 (mid 0) resistor r=1k
ends divider
Xload (supply) divider
{cell}
{call}"
            ));
            let csv = output(deck.run("dc", &["--probe", "i(vdd)"]));
            close(csv.lines().nth(1).unwrap().parse().unwrap(), current, 1e-12);
        }
    }
}

#[test]
fn ignored_subcircuit_body_cannot_declare_globals_or_nested_cells() {
    let deck = Deck::new(
        "duplicate body
Vdd supply 0 1
Vbias mid 0 0.2
.subckt divider p
R1 p mid 1k
R2 mid 0 1k
.ends
Xbefore supply divider
.subckt DIVIDER p
.global mid
.if 1
.subckt nested p
R3 p 0 2k
.ends nested
.endif
Xunused p nested
.ends DIVIDER
Xafter supply divider",
    );
    let run = deck.run("dc", &["--probe", "i(vdd)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        err.contains("test.sp:9: duplicate .subckt divider"),
        "{err}"
    );
    assert!(err.contains("test.sp:4)"), "{err}");
    let csv = output(run);
    close(csv.lines().nth(1).unwrap().parse().unwrap(), -1e-3, 1e-12);
}

#[test]
fn extraction_rebinds_only_the_two_switch_terminals() {
    let d = Deck::new(
        "switch
Ictrl 0 ctrl 1m
Vctrl ctrl 0 0
Iload 0 load 1m
Wgate load 0 Vctrl gate ON
.model gate CSW(it=0.5m ih=0 ron=10 roff=1meg)
.end",
    );
    d.write(
        "switch.dspf",
        "*|NET load 0
*|P(load) // supply
*|I(tap Wgate p) // positive pin
Rwire load tap 90",
    );
    d.write(
        "switch.spef",
        "*SPEF \"IEEE 1481-1998\"
*DELIMITER :
*R_UNIT 1 OHM
*D_NET load 0
*CONN
*P load I
*I Wgate:1 B
*RES
1 load Wgate:1 90
*END",
    );
    for file in ["switch.dspf", "switch.spef"] {
        let csv = output(d.run("dc", &["--probe", "v(load)", "--parasitics", file]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 0.1, 1e-12);
    }
    d.write(
        "bad.dspf",
        "*|NET Vctrl 0\n*|I (tap Wgate 3) // control\nRwire load tap 90",
    );
    let bad = d.run("dc", &["--probe", "v(load)", "--parasitics", "bad.dspf"]);
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("unknown extraction pin wgate:3"));
}

#[test]
fn delayed_carriers_keep_both_limits_after_adjacent_pwl_breakpoint() {
    let deck = Deck::new(&format!(
        "adjacent breakpoint
Vfm fm 0 SFFM(0 1 5 0 1 .25 0 90)
Iam 0 am AM(0 1 0 1 5 .25 0 90)
Rfm fm 0 1
Ram am 0 1
Vother x 0 PWL(0 0 {} 1 .3 0)
Rx x 0 1
.tran .01 .3
.meas tran incoming_fm find v(fm) at=.25
.meas tran incoming_am find v(am) at=.25
.end",
        0.25_f64.next_down()
    ));
    let run = deck.run("sim", &["--probe", "v(fm),v(am)"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    let csv = output(run);
    for name in ["incoming_fm", "incoming_am"] {
        let value = log
            .lines()
            .find_map(|l| l.strip_prefix(&format!("{name} = ")))
            .unwrap();
        assert_eq!(value.parse::<f64>().unwrap(), 0., "{log}");
    }
    let row = csv
        .lines()
        .skip(1)
        .find(|l| l.split(',').next().unwrap().parse::<f64>().unwrap() == 0.25)
        .unwrap();
    for v in row.split(',').skip(1) {
        close(v.parse().unwrap(), 1., 1e-12);
    }
}

#[test]
fn hierarchical_parasitics_bind_only_the_selected_call_and_leaf() {
    let d = Deck::new(
        "nested loads
Vdrive metal 0 1
Xfirst metal wrapper
Xother metal wrapper
.subckt wrapper a
Xload a cell
.ends
.subckt cell b
Rinside b 0 1k
.ends
.end",
    );
    d.write(
        "pins.spef",
        "*SPEF \"IEEE 1481-1998\"
*DIVIDER /
*DELIMITER :
*R_UNIT 1 KOHM
*NAME_MAP
*1 Xfirst/Xload/Rinside
*D_NET metal 0
*CONN
*P metal I
*I *1:p I
*RES
1 metal *1:p 1
*END",
    );
    d.write(
        "pins.dspf",
        "*|NET metal 0
*|I (Xfirst.Xload:b Xfirst.Xload b I 0 0 0)
Rwire metal Xfirst.Xload:b 1k",
    );
    for path in ["pins.spef", "pins.dspf"] {
        let csv = output(d.run("dc", &["--probe", "i(vdrive)", "--parasitics", path]));
        // Only the first 1 kOhm load sees the 1 kOhm series wire.
        close(csv.lines().nth(1).unwrap().parse().unwrap(), -0.0015, 1e-12);
    }
    // Both ends of a wire may be bound, even across a forwarded port.
    d.write(
        "both.dspf",
        "*|NET metal 0
*|I (outer_tap Xfirst a I 0 0 0)
*|I (inner_tap Xfirst.Xload.Rinside p I 0 0 0)
Rwire1 metal outer_tap 1k
Rwire2 outer_tap inner_tap 1k",
    );
    let csv = output(d.run("dc", &["--probe", "i(vdrive)", "--parasitics", "both.dspf"]));
    close(
        csv.lines().nth(1).unwrap().parse().unwrap(),
        -0.001 - 1. / 3000.,
        1e-12,
    );
    // A tap that happens to match the local port name still has to belong
    // to the net connected to that port.
    d.write(
        "bad.dspf",
        "*|NET other 0\n*|I (b Xfirst.Xload.Rinside p I 0 0 0)\nRwire metal b 1k",
    );
    let run = d.run("dc", &["--probe", "i(vdrive)", "--parasitics", "bad.dspf"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("deck connects metal"));
}

#[test]
fn hierarchical_parasitics_avoid_internal_node_and_port_collisions() {
    let d = Deck::new("");
    d.write(
        "wire.dspf",
        "*|NET in 0\n*|I (tap X1.X2.Rload p I 0 0 0)\nRwire in tap 2k",
    );
    for (formal, global) in [
        ("b", ""),
        ("__zams_pex_pin_0", ""),
        ("b", ".global __zams_pex_pin_0_"),
    ] {
        d.write(
            "test.sp",
            &format!(
                "private tap names
V1 in 0 1
X1 in wrapper
.subckt wrapper a
X2 a load
R1 a __ZAMS_PEX_PIN_0 1k
R2 __ZAMS_PEX_PIN_0 0 1k
.ends
.subckt load {formal}
Rload {formal} 0 1k
.ends
{global}
.end"
            ),
        );
        let csv = output(d.run("dc", &["--probe", "i(v1)", "--parasitics", "wire.dspf"]));
        // The 2 kOhm divider is independent of the 3 kOhm extracted branch.
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            -1. / 2000. - 1. / 3000.,
            1e-12,
        );
    }
}

#[test]
fn hierarchical_parasitics_keep_internal_net_owners_connected() {
    let d = Deck::new(
        "local net\nV1 in 0 1\nX1 in load\n.subckt load a\nR1 a mid 1k\nR2 mid 0 1k\n.ends\n.end",
    );
    for owner in ["X1.mid", "X1/mid"] {
        d.write(
            "wire.dspf",
            &format!("*|NET {owner} 0\n*|I (tap X1.R2 p I 0 0 0)\nRwire {owner} tap 1k"),
        );
        let csv = output(d.run("dc", &["--probe", "i(v1)", "--parasitics", "wire.dspf"]));
        close(
            csv.lines().nth(1).unwrap().parse().unwrap(),
            -1. / 3000.,
            1e-12,
        );
        d.write("lumped.spef", &format!("*SPEF \"IEEE 1481-1998\"\n*C_UNIT 1 PF\n*D_NET {owner} 1\n*CONN\n*I X1.R2:p I\n*CAP\n1 X1.R2:p 1\n*END"));
        let csv = output(d.run("dc", &["--probe", "i(v1)", "--parasitics", "lumped.spef"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), -0.0005, 1e-12);
    }
}

#[test]
fn hierarchical_pin_accepts_a_later_global_declaration() {
    let d = Deck::new("global supply\nV1 rail 0 1\nX1 0 load\n.subckt load ret\nR1 rail ret 1k\n.ends\n.global rail\n.end");
    d.write(
        "wire.dspf",
        "*|NET rail 0\n*|I (tap X1.R1 p I 0 0 0)\nRwire rail tap 1k",
    );
    let csv = output(d.run("dc", &["--probe", "i(v1)", "--parasitics", "wire.dspf"]));
    close(csv.lines().nth(1).unwrap().parse().unwrap(), -0.0005, 1e-12);
}

#[cfg(unix)]
#[test]
fn check_bin_rejects_unresolved_steps_and_fixed_geometry_within_tolerance() {
    let d = Deck::new("");
    compile_mock_mos(&d.0.join("mos.osdi"));
    let probe = |axis, length, step, dims| {
        d.write(
            "test.sp",
            &format!("probe\npre_osdi mos.osdi\n.model bin mos4\nM1 d g 0 0 bin {dims}\n.end"),
        );
        d.run(
            "check-bin",
            &[
                "--axis",
                axis,
                "--length",
                length,
                "--width",
                "2u",
                "--step",
                step,
                "--instance",
                "m1",
                "--bias",
                "d=.2,di=.2,g=1",
            ],
        )
    };
    for axis in ["l", "w"] {
        // These probes are distinct, but both fall within the geometry tolerance.
        assert!(output(probe(axis, "1u", "1e-21", "l={l} w={w}")).contains("passed=true"));
        let fixed = probe(axis, "1u", "1e-21", "l=1u w=2u");
        assert!(!fixed.status.success() && fixed.stdout.is_empty());
        assert!(String::from_utf8_lossy(&fixed.stderr).contains("instance m1 geometry"));
    }
    // At 1.0 only the upper perturbation rounds back to the boundary.
    for (axis, length, step) in [("l", "1", "1e-16"), ("w", "1u", "1e-23")] {
        let run = probe(axis, length, step, "l={l} w={w}");
        assert!(!run.status.success() && run.stdout.is_empty());
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(err.contains("--step") && err.contains("too small"), "{err}");
    }
}

#[cfg(unix)]
#[test]
fn check_bin_converts_metre_probes_to_drawn_geometry_before_bin_selection() {
    let d = Deck::new("");
    compile_mock_mos(&d.0.join("mos.osdi"));
    for scale in [".options scale=1u", ".param unit=1u\n.option scale={unit}"] {
        for shift in [0, 1] {
            d.write(
                "test.sp",
                &format!(
                    "scaled bins
pre_osdi mos.osdi
{scale}
.model bin.1 mos4 lmin=0.1u lmax=0.2u wmin=1u wmax=3u delvto=0
.model bin.2 mos4 lmin=0.2u lmax=0.3u wmin=1u wmax=3u delvto={shift}
M1 d g 0 0 bin l={{l}} w={{w}}"
                ),
            );
            let run = d.run(
                "check-bin",
                &[
                    "--axis",
                    "l",
                    "--length",
                    "200n",
                    "--width",
                    "2u",
                    "--step",
                    "1p",
                    "--instance",
                    "m1",
                    "--bias",
                    "d=.2,di=.2,g=1",
                ],
            );
            if shift == 0 {
                assert!(output(run).contains("passed=true"));
            } else {
                let err = String::from_utf8_lossy(&run.stderr);
                assert!(!run.status.success() && err.contains("gm"), "{err}");
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn check_bin_checks_elaborated_instance_geometry_on_both_axes() {
    let d = Deck::new("");
    compile_mock_mos(&d.0.join("mos.osdi"));
    for axis in ["l", "w"] {
        let args = [
            "--axis",
            axis,
            "--length",
            "1u",
            "--width",
            "2u",
            "--step",
            "1p",
            "--instance",
            "m1",
            "--bias",
            "d=.2,di=.2,g=1",
        ];
        let run = |dims| {
            d.write(
                "test.sp",
                &format!("probe\npre_osdi mos.osdi\n.model bin mos4\nM1 d g 0 0 bin {dims}\n.end"),
            );
            d.run("check-bin", &args)
        };
        assert!(output(run("l={l} w={w}")).contains("passed=true"));
        let bad = run("l=1u w=2u");
        assert!(!bad.status.success() && bad.stdout.is_empty());
        assert!(String::from_utf8_lossy(&bad.stderr).contains("instance m1 geometry"));
    }
}

#[test]
fn mc_op_refuses_dc_sweep_measurements_before_grading_yield() {
    let deck = Deck::new("");
    let body = "sampled resistance
.param r=gauss(1k,0.01,1)
I1 0 b DC 1m
R1 b 0 {r}";
    let measures = ".meas dc vmax MAX v(b)\n.meas dc at0 FIND v(b) AT=0";
    let limit = ["--spec", "vmax < 1.5", "--min-yield", "99"];
    let run = |threads, args: &[&str]| {
        let base = ["--runs", "20", "--seed", "1", "--threads", threads];
        deck.run("mc", &[base.as_slice(), args].concat())
    };
    for axis in ["0 2m 1m", "list 0 1m 2m"] {
        deck.write("test.sp", &format!("{body}\n.dc I1 {axis}\n{measures}"));
        for threads in ["1", "4"] {
            for args in [&[][..], &limit, &["--analysis", "op"]] {
                let result = run(threads, args);
                assert_eq!(result.status.code(), Some(3), "{result:?}");
                assert!(result.stdout.is_empty());
                assert!(String::from_utf8_lossy(&result.stderr).contains("--analysis dc"));
            }
            let result = run(threads, &[&["--analysis", "dc"][..], &limit].concat());
            assert_eq!(result.status.code(), Some(1), "{result:?}");
        }
        let dc = |threads| output(run(threads, &["--analysis", "dc"]));
        let table = dc("1");
        assert_eq!(table, dc("4"));
        assert_eq!(table.lines().count(), 21);
        for row in table.lines().skip(1) {
            let fields: Vec<_> = row.split(',').collect();
            assert_eq!(fields[1], "ok");
            assert!(fields[2].parse::<f64>().unwrap() > 1.5);
            assert_eq!(fields[3], "0");
        }
    }
    // Both unswept measurements and probe-only OP on a sweep deck remain valid.
    deck.write("test.sp", &format!("{body}\n{measures}"));
    assert!(output(run("1", &[])).contains(",ok,"));
    deck.write("test.sp", &format!("{body}\n.dc I1 0 2m 1m"));
    assert!(output(run("1", &["--probe", "v(b)"])).starts_with("run,v(b)\n"));
}

#[test]
fn mc_op_rejects_swept_measurement_first_activated_by_a_draw() {
    let deck = Deck::new(
        "conditional measurement
.param draw=agauss(0,1,1)
V1 b 0 1
R1 b 0 1k
.dc V1 0 2 1
.if draw > 0
.meas dc vmax MAX v(b)
.endif",
    );
    let run = |threads, runs| {
        deck.run(
            "mc",
            &[
                "--analysis",
                "op",
                "--probe",
                "v(b)",
                "--runs",
                runs,
                "--seed",
                "1",
                "--threads",
                threads,
            ],
        )
    };
    // The nominal deck and run zero have no measurement. A later worker
    // must reject the entire request without publishing the earlier rows.
    assert_eq!(output(run("1", "1")), "run,v(b)\n0,1\n");
    for threads in ["1", "4"] {
        let result = run(threads, "4");
        assert_eq!(result.status.code(), Some(3), "{result:?}");
        assert!(result.stdout.is_empty());
        assert!(String::from_utf8_lossy(&result.stderr).contains("--analysis dc"));
    }
}

#[test]
fn dc_list_measurements_match_across_languages_threads_and_mc() {
    // v(out) = x/2. Integrate over absolute distance, counting each pass
    // through a bias and giving the repeated endpoint zero weight. The
    // turning sweep has length 36, area 36 and squared area 216.
    for (axis, expected_rows, mean, rms, uniform) in [
        (
            "LIST -6 0 6 12",
            "-6,-3\n0,0\n6,3\n12,6\n",
            1.5_f64,
            3.,
            true,
        ),
        (
            "LIST 0 6 -6 0 12 12",
            "0,0\n6,3\n-6,-3\n0,0\n12,6\n12,6\n",
            1.,
            6_f64.sqrt(),
            false,
        ),
    ] {
        let mut reference = None;
        for header in ["divider", "simulator lang=spice"] {
            let src = format!(
                "{header}
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.DC V1 {axis}
.meas dc mean AVG v(out)
.meas dc effective RMS v(out)
.meas dc low MIN v(out)
.meas dc high MAX v(out)"
            );
            let deck = Deck::new(&src);
            for threads in ["1", "4"] {
                let run = deck.run("dc", &["--probe", "v(out)", "--threads", threads]);
                let log = String::from_utf8(run.stderr.clone()).unwrap();
                let csv = output(run);
                assert_eq!(csv, format!("source_value,v(out)\n{expected_rows}"));
                let measurements: Vec<_> = log
                    .lines()
                    .map(|line| {
                        let (name, value) = line.split_once(" = ").unwrap();
                        (name, value.parse::<f64>().unwrap().to_bits())
                    })
                    .collect();
                assert_eq!(
                    measurements,
                    [
                        ("mean", mean.to_bits()),
                        ("effective", rms.to_bits()),
                        ("low", (-3_f64).to_bits()),
                        ("high", 6_f64.to_bits()),
                    ]
                );
                let mc = output(deck.run(
                    "mc",
                    &[
                        "--analysis",
                        "dc",
                        "--runs",
                        "3",
                        "--probe",
                        "v(out)",
                        "--threads",
                        threads,
                    ],
                ));
                let mut rows = mc.lines();
                assert_eq!(
                    rows.next(),
                    Some("run,status,v(out),mean,effective,low,high")
                );
                for trial in 0..3 {
                    assert_eq!(
                        rows.next().unwrap(),
                        format!("{trial},ok,6,{mean},{rms},-3,6")
                    );
                }
                assert!(rows.next().is_none());
                let result = (csv, log, mc);
                assert_eq!(reference.get_or_insert_with(|| result.clone()), &result);
            }
            if uniform {
                // The stepped path must give the identical uniform trace.
                deck.write("test.sp", &src.replace(axis, "-6 12 6"));
                let run = deck.run("dc", &["--probe", "v(out)"]);
                let (csv, log, _) = reference.as_ref().unwrap();
                assert_eq!(&run.stderr, log.as_bytes());
                assert_eq!(&output(run), csv);
            }
        }
    }
}

#[test]
fn alter_rebinds_guarded_parameters_list_and_measurements_per_case() {
    let mut reference = None;
    for header in ["cases", "* leading comment\nsimulator lang = spice"] {
        let deck = Deck::new(&format!(
            "{header}
.param mode=0
.if mode==0
.param gain=2
.elseif mode==1
.param gain=4
.else
.param gain=8
.endif
.param bias=1
V1 in 0 0
B1 out 0 V={{gain*v(in)+bias}}
.dc V1 list 0 {{bias}} 0
.meas dc mid avg v(out) from=0 to={{bias}}
.alter conditional override
.param mode=1 bias=2
.if mode==1
.param gain=5
.else
.include inactive.inc
.endif
.alter direct override
.param mode=2 gain=3
.alter base again"
        ));
        for threads in ["1", "4"] {
            let run = deck.run("dc", &["--probe", "v(out)", "--threads", threads]);
            let log = String::from_utf8(run.stderr.clone()).unwrap();
            let csv = output(run);
            assert_eq!(csv, "alter,source_value,v(out)\n0,0,1\n0,1,3\n0,0,1\n1,0,2\n1,2,12\n1,0,2\n2,0,1\n2,1,4\n2,0,1\n3,0,1\n3,1,3\n3,0,1\n");
            let values: Vec<_> = log
                .lines()
                .filter_map(|line| line.strip_prefix("mid = "))
                .map(|v| v.parse::<f64>().unwrap().to_bits())
                .collect();
            assert_eq!(values, [2., 7., 2.5, 2.].map(f64::to_bits));
            assert_eq!(reference.get_or_insert_with(|| log.clone()), &log);
        }
    }
}

#[test]
fn invalid_dc_list_and_alter_guards_report_physical_lines_without_partial_csv() {
    for header in ["invalid", "simulator lang=spice"] {
        for (cards, expected) in [
            (".dc V1 list", ":3: expected at least one .dc list value"),
            (
                ".dc V1 list 0 1 {missing}",
                ":3: undefined parameter missing",
            ),
            (".dc V1 list 0 {1/0}", ":3: non-finite value"),
            (
                ".dc V1 list 0 1\n.meas dc bad avg v(out) from=1 to=0",
                ":4: invalid measurement interval",
            ),
            (
                ".dc V1 list 0 1\n.dc V1 list 1 2",
                ":4: multiple .dc analysis cards",
            ),
            (
                ".alter bad\n.if missing\n.param x=1\n.endif",
                ":4: undefined parameter missing",
            ),
        ] {
            let deck = Deck::new(&format!("{header}\nV1 out 0 1\n{cards}"));
            let run = deck.run("dc", &["--probe", "v(out)"]);
            let log = String::from_utf8_lossy(&run.stderr);
            assert!(!run.status.success() && run.stdout.is_empty(), "{log}");
            assert!(
                log.contains(&format!("test.sp{expected}")) && !log.contains("panicked"),
                "{log}"
            );
        }
    }
}

#[test]
fn hierarchical_spef_bus_reduction_preserves_ports_and_loaded_response() {
    // One selected load and an untouched sibling share the launch net.
    // The other bit is clamped, so its mirrored coupling adds exactly 10 fF.
    let d = Deck::new(
        "routed bit
Vlaunch dq[3] 0 PULSE(1 0 50p 2p 2p 200p 500p)
Vquiet dq[2] 0 0
Xbank dq[3] sample tile
Xspare dq[3] witness tile
.subckt tile entry monitor
Xlane entry monitor load
.ends
.subckt load din<3> sense
Rterm din<3> 0 1k
Eread sense 0 din<3> 0 1
.ends
.tran 0.5p 200p
.end",
    );
    let extraction = r#"*SPEF "IEEE 1481-1998"
*DIVIDER |
*DELIMITER :
*BUS_DELIMITER [ ]
*R_UNIT 1 KOHM
*C_UNIT 1 FF
*NAME_MAP
*1 DQ
*2 Xbank
*3 Xlane
*4 DIN
*5 AVDD
*6 VRET
*7 DQ\[2\]
*PORTS
*1\[3\] I
*7 I
*DEFINE
*2 "tile"
*2|*3 "load"
*POWER_NETS
*5 AVDD_AUX
*GROUND_NETS
*6
*D_NET *1[3] 50
*CONN
*P *1[3] I
*I *2|*3:*4<3> I
*CAP
1 Xbank|Xlane:DIN<3> 40
2 *2|*3:*4<3> *7 10
*RES
1 *1[3] *1[3]:17 0.3:0.4:0.5
2 *1[3]:17 *2|*3:DIN<3> 0.6
*END
*D_NET *7 10
*CONN
*P *7 I
*CAP
1 *7 Xbank|Xlane:DIN<3> 10
*END"#;
    d.write("route.spef", extraction);
    for threads in ["1", "20"] {
        let report = output(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&d.0)
                .args([
                    "pdk",
                    "rc",
                    "--netlist",
                    "route.spef",
                    "--reduce",
                    &format!("route{threads}.dspf"),
                    "--fmax",
                    "1G",
                    "--rtol",
                    "1e-8",
                    "--threads",
                    threads,
                ])
                .output()
                .unwrap(),
        );
        assert!(
            report.contains("eliminated=1 resistors=1 capacitors=2"),
            "{report}"
        );
        assert_eq!(report.matches("relative_delta_y=").count(), 4);
    }
    let reduced = fs::read_to_string(d.0.join("route1.dspf")).unwrap();
    assert_eq!(
        reduced,
        fs::read_to_string(d.0.join("route20.dspf")).unwrap()
    );
    assert_eq!(
        reduced
            .lines()
            .take_while(|l| l.starts_with(['.', '+']))
            .collect::<Vec<_>>(),
        [".subckt extracted", "+ dq[3] dq[2] xbank|xlane:din<3>"]
    );
    assert!(reduced.contains("*|I (xbank|xlane:din<3> xbank|xlane din<3> B 0 0 0)"));
    for name in ["route.spef", "route20.dspf"] {
        for (probe, expected) in [
            ("v(sample)", 0.5),
            ("v(witness)", 1.),
            ("i(vlaunch)", -0.0015),
        ] {
            let dc = output(d.run("dc", &["--parasitics", name, "--probe", probe]));
            close(dc.lines().nth(1).unwrap().parse().unwrap(), expected, 1e-12);
        }
        let trace = output(d.run(
            "sim",
            &["--parasitics", name, "--probe", "v(sample),v(witness)"],
        ));
        // Rth = 500 ohm, tau = 25 ps. Integrate the response over the
        // 2 ps falling ramp instead of comparing to an ideal step.
        let mut checked = 0;
        for row in trace.lines().skip(1) {
            let mut fields = row.split(',').map(|s| s.parse::<f64>().unwrap());
            let ps = fields.next().unwrap() * 1e12;
            if ps >= 52. {
                let expected =
                    0.5 * (-(ps - 52.) / 25.).exp() * (1. - (-2f64 / 25.).exp()) * 25. / 2.;
                close(fields.next().unwrap(), expected, 5e-4);
                close(fields.next().unwrap(), 0., 1e-9);
                checked += 1;
            }
        }
        assert!(checked > 100, "{name}: {checked}");
    }
}

#[test]
fn flat_spef_port_escapes_literal_dots() {
    let d = Deck::new("flat tap\nV1 tap.v 0 1\nRload load 0 1k\n.end");
    d.write(
        "tap.spef",
        "*R_UNIT 1 KOHM
*D_NET tap.v 0
*CONN
*P tap.v I
*P load O
*RES
1 tap.v load 1
*END",
    );
    reduce_extraction(&d, "tap.spef", "tap.dspf", "1");
    for path in ["tap.spef", "tap.dspf"] {
        let dc = output(d.run("dc", &["--parasitics", path, "--probe", "v(load)"]));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-10);
    }
}

#[test]
fn hierarchical_spef_private_owner_survives_exact_reduction() {
    let d = Deck::new(
        "internal tap
Vsrc in 0 1
X1 in cell
.subckt cell entry
Rfeed entry tap 1k
.ends
Rload load 0 1k",
    );
    d.write(
        "tap.spef",
        "*DIVIDER |
*R_UNIT 1 KOHM
*D_NET X1|tap 0
*CONN
*P load O
*RES
1 X1|tap load 3
*END",
    );
    let report = output(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args([
                "pdk",
                "rc",
                "--netlist",
                "tap.spef",
                "--reduce",
                "tap.dspf",
                "--rtol",
                "0",
            ])
            .output()
            .unwrap(),
    );
    assert!(report.contains("resistors=1"), "{report}");
    let reduced = fs::read_to_string(d.0.join("tap.dspf")).unwrap();
    assert_eq!(reduced.lines().nth(1), Some("+ load"));
    for path in ["tap.spef", "tap.dspf"] {
        let dc = output(d.run("dc", &["--parasitics", path, "--probe", "v(load)"]));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), 0.2, 1e-10);
    }
}

#[test]
fn hierarchical_spef_port_uses_divider_without_instance_pins() {
    for (header, tap, port) in [
        ("*DIVIDER |", "tap", "X1|tap"),
        ("", "tap", "X1/tap"),
        ("*DIVIDER |", "tap.v", "X1|tap.v"),
        ("*DIVIDER .", "tap%v", "X1.tap%v"),
    ] {
        let d = Deck::new(&format!(
            "internal tap
Vsrc in 0 1
X1 in cell
.subckt cell entry
Rfeed entry {tap} 1k
.ends
Rload load 0 1k
.end",
        ));
        d.write(
            "tap.spef",
            &format!(
                "{header}
*R_UNIT 1 KOHM
*D_NET {port} 0
*CONN
*P {port} I
*P load O
*RES
1 {port} load 3
*END",
            ),
        );
        reduce_extraction(&d, "tap.spef", "tap.dspf", "1");
        for path in ["tap.spef", "tap.dspf"] {
            let dc = output(d.run("dc", &["--parasitics", path, "--probe", "v(load)"]));
            close(dc.lines().nth(1).unwrap().parse().unwrap(), 0.2, 1e-10);
        }
    }
}

#[test]
fn hierarchical_spef_instance_and_owner_escape_each_component() {
    let d = Deck::new(
        "internal tap
Vsrc in 0 1
X1.a in cell
.subckt cell entry
Rfeed entry tap.v 1k
R.load tap.v 0 1k
.ends
.end",
    );
    d.write(
        "tap.spef",
        "*DIVIDER |
*R_UNIT 1 KOHM
*D_NET X1.a|tap.v 0
*CONN
*I X1.a|R.load:p I
*RES
1 X1.a|tap.v X1.a|R.load:p 3
*END",
    );
    let dc = output(d.run("dc", &["--parasitics", "tap.spef", "--probe", "i(vsrc)"]));
    close(
        dc.lines().nth(1).unwrap().parse().unwrap(),
        -1. / 5000.,
        1e-12,
    );
}

#[test]
fn hierarchical_spef_port_rejects_a_colliding_qualified_node() {
    let d = Deck::new("collision\nV1 load 0 1");
    d.write(
        "tap.spef",
        "*DIVIDER |
*R_UNIT 1 KOHM
*D_NET X1|tap.v 0
*CONN
*P X1|tap.v I
*RES
1 X1|tap.v load 3
2 x1.tap%2ev 0 1
*END",
    );
    let run = d.run("dc", &["--parasitics", "tap.spef", "--probe", "v(load)"]);
    assert!(!run.status.success());
    let error = String::from_utf8_lossy(&run.stderr);
    assert!(
        error.contains("ambiguous extraction nodes x1|tap.v and x1.tap%2ev"),
        "{error}"
    );
}

#[test]
fn hierarchical_spef_internal_bus_keeps_its_owner_after_rc_elimination() {
    let d = Deck::new(
        "local redistribution layer
Vsrc launch 0 PULSE(1 0 20p 10p 10p 100p 300p)
Xdie launch out die
.subckt die a y
Rfeed a bus<0> 100
Xrx bus<0> y receiver
.ends
.subckt receiver input result
Rload input 0 900
Eread result 0 input 0 1
.ends
.tran 1p 200p
.end",
    );
    // The 0.1 fF bridge keeps the first-order mutual term passive when
    // eliminating the 0.4 fF midpoint of the two equal metal segments.
    let spef = r#"*SPEF "IEEE 1481-1998"
*DIVIDER :
*DELIMITER .
*BUS_DELIMITER <>
*R_UNIT 1 OHM
*C_UNIT 1 FF
*NAME_MAP
*1 Xdie
*2 BUS
*3 Xrx
*DEFINE *1 "die"
*POWER_NETS vcc
*GROUND_NETS vreturn
*D_NET *1:*2<0> 50.5
*CONN
*P *1:*2\<0\> I
*I *1:*3.input I
*CAP
1 segment 0.4
2 *1:*3.input 50
3 *1:*2<0> *1:*3.input 0.1
*RES
1 *1:*2<0> segment 500
2 segment *1:*3.input 500
*END"#;
    d.write("bus.spef", spef);
    let reduced = reduce_extraction(&d, "bus.spef", "bus.dspf", "20");
    assert_eq!(reduced.lines().nth(1), Some("+ xdie:bus<0> xdie:xrx.input"));
    assert!(!reduced.contains("segment"));
    let simulate = |path| {
        let dc = output(d.run("dc", &["--parasitics", path, "--probe", "v(out)"]));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), 0.45, 1e-10);
        let trace = output(d.run("sim", &["--parasitics", path, "--probe", "v(out)"]));
        trace
            .lines()
            .skip(1)
            .map(|line| {
                let (t, v) = line.split_once(',').unwrap();
                (t.parse::<f64>().unwrap(), v.parse::<f64>().unwrap())
            })
            .collect::<Vec<_>>()
    };
    let original = simulate("bus.spef");
    let smaller = simulate("bus.dspf");
    assert!(original.iter().any(|&(_, v)| v < 0.01));
    // A private metal net can meet a deck element without being an I/O.
    // Keep the attachment point but do not invent a public formal for it.
    d.write("local.spef", &spef.replace("*P *1:*2\\<0\\> I\n", ""));
    let local = reduce_extraction(&d, "local.spef", "local.dspf", "1");
    assert_eq!(local.lines().nth(1), Some("+ xdie:xrx.input"));
    for trace in [smaller, simulate("local.spef"), simulate("local.dspf")] {
        assert_eq!(original.len(), trace.len());
        for (&(t, v), (other, w)) in original.iter().zip(trace) {
            assert_eq!(t, other);
            close(v, w, 5e-4);
        }
    }
}

#[test]
fn hierarchical_spef_parenthesized_bits_survive_grouped_subcircuit_calls() {
    let d = Deck::new(
        "two local routes
Vlaunch in 0 1
Xdie in die
.subckt die entry
Rfeed entry bus[0](4) 100
Rnext entry bus[0](5) 100
Xrx (bus[0](4), bus[0](5)) receiver
.ends
.subckt receiver (din[0](4), din[0](5))
R4 din[0](4) 0 400
R5 din[0](5) 0 900
.ends
.end",
    );
    d.write(
        "bits.spef",
        r#"*SPEF "IEEE 1481-1998"
*DIVIDER /
*DELIMITER :
*BUS_DELIMITER ( )
*R_UNIT 1 OHM
*NAME_MAP
*1 Xdie
*2 Xrx
*3 DIN[0]
*D_NET *1/bus[0](5) 0
*CONN
*P Xdie/bus[0](5) I
*I *1/*2:*3\(5\) I
*RES
1 *1/bus[0](5) *1/*2:din[0](5) 1000
*END"#,
    );
    let reduced = reduce_extraction(&d, "bits.spef", "bits.dspf", "1");
    assert_eq!(
        reduced.lines().nth(1),
        Some("+ xdie/bus[0](5) xdie/xrx:din[0](5)")
    );
    for path in ["bits.spef", "bits.dspf"] {
        let dc = output(d.run("dc", &["--parasitics", path, "--probe", "i(vlaunch)"]));
        // Only bit 5 sees the extra 1 kΩ. Swapping the two loads changes the sum.
        close(dc.lines().nth(1).unwrap().parse().unwrap(), -0.0025, 1e-12);
    }
}

#[test]
fn hierarchical_spef_pin_delimiter_inside_mapped_terminal_is_literal() {
    let d = Deck::new(
        "mapped terminal
Vsrc in 0 1
Xbank in wrapper
.subckt wrapper a
Xlane a leaf
.ends
.subckt leaf din.v
Rload din.v 0 1k
.ends",
    );
    for pin in ["*1|*2.*3", r"Xbank|Xlane.din\.v", "*4", "*1|*5"] {
        d.write(
            "wire.spef",
            &format!(
                "*DIVIDER |
*DELIMITER .
*R_UNIT 1 KOHM
*NAME_MAP
*1 Xbank
*2 Xlane
*3 din.v
*4 Xbank|Xlane.din\\.v
*5 Xlane.din\\.v
*D_NET in 0
*CONN
*P in I
*I {pin} I
*RES
1 in Xbank|Xlane.din.v 1
*END"
            ),
        );
        let reduced = reduce_extraction(&d, "wire.spef", "wire.dspf", "1");
        assert!(
            reduced.contains("*|I (xbank|xlane.din.v xbank|xlane din.v "),
            "{reduced}"
        );
        for path in ["wire.spef", "wire.dspf"] {
            let dc = output(d.run("dc", &["--parasitics", path, "--probe", "i(vsrc)"]));
            close(dc.lines().nth(1).unwrap().parse().unwrap(), -0.0005, 1e-12);
        }
    }
}

#[test]
fn hierarchical_spef_rejects_broken_names_before_export() {
    let d = Deck::new("");
    for (record, diagnostic) in [
        ("*1 shadow", "duplicate SPEF name *1"),
        ("*BUS_DELIMITER [ ] )", "invalid SPEF bus delimiter"),
        ("*DIVIDER //", "missing SPEF divider"),
        ("*CONN", "*CONN outside *D_NET"),
        (
            "*D_NET bus 0\n*CONN\n*I *1/*42:A I",
            "undefined SPEF name *42",
        ),
        (
            "*D_NET bus 0\n*CONN\n*I *1/Xleaf: I",
            "expected SPEF instance:pin",
        ),
        (
            "*D_NET bus 0\n*CONN\n*I *1:port/Xleaf I",
            "expected SPEF instance:pin",
        ),
        (
            "*D_NET bus 0\n*CONN\n*I *1/Xleaf\\:port I",
            "expected SPEF instance:pin",
        ),
        ("*D_NET bus 0\n*RES\n*POWER_NETS vdd", "missing *END"),
    ] {
        d.write("test.sp", &format!("*SPEF\t\"IEEE 1481-1998\"\n*R_UNIT 1 OHM\n*NAME_MAP\n*1 Xtop\n{record}\n*D_NET bus 0\n*CONN\n*P bus I\n*RES\n1 bus 0 100\n*END"));
        let result = d.run("rc", &["--reduce", "bad.dspf"]);
        let err = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && err.contains(diagnostic),
            "{record}: {err}"
        );
        assert!(!d.0.join("bad.dspf").exists());
    }
}

#[test]
fn soa_resolves_dots_in_instances_terminals_and_branches() {
    let d = Deck::new("SOA\n.lib monitors.lib tt\nX.1 0 cell\n.tran 1p 30p\n.end");
    d.write(
        "monitors.lib",
        ".lib tt
.subckt cell ref
V.drive q.n ref 1
R1 q.n ref 1k
.soa v(q.n) 1
.soa i(v.drive) 0.5m
.ends
.endl tt",
    );
    let run = |v, i| {
        d.run(
            "soa",
            &[
                "--probe", v, "--limit", "1", "--probe", i, "--limit", "0.5m",
            ],
        )
    };
    for (v, i) in [
        ("v(x.1.q.n,0)", "i(x.1.v.drive)"),
        ("v(x%2e1.q%2en)", "i(x%2e1.v%2edrive)"),
    ] {
        let text = output(run(v, i));
        assert!(
            text.contains(r#""value":1,"peak_abs":1,"limit":1,"violated":false"#),
            "{text}"
        );
        assert!(
            text.contains(r#""value":-0.001,"peak_abs":0.001,"limit":0.0005,"violated":true"#),
            "{text}"
        );
    }
    let cards = output(d.run("soa", &[]));
    assert!(
        cards.contains(r#""value":-0.001,"peak_abs":0.001,"limit":0.0005,"violated":true"#),
        "{cards}"
    );
    let unknown = run("v(x.1.q.n)", "i(x.1.missing)");
    assert!(!unknown.status.success() && unknown.stdout.is_empty());
    assert!(String::from_utf8_lossy(&unknown.stderr).contains("unknown probe"));
}

#[test]
fn reversing_dc_measurements_follow_the_selected_leg_and_source_alias() {
    for circuit in [
        "reversing\nVdrive x 0 0\nRload x 0 2",
        "simulator lang=spectre\ndrive (x 0) vsource dc=0 mag=1\nload (x 0) resistor r=2\nsimulator lang=spice",
    ] {
        let drive = if circuit.starts_with("simulator") { "Drive" } else { "Vdrive" };
        let d = Deck::new(&format!("{circuit}
.dc {drive} list 0 2 2 1 0 1
.meas dc first find I({drive}) at=1
.meas dc slope deriv I({drive}) at=2
.meas dc returned find v(x) when I({drive})=-750m rise=1
.meas dc rate deriv I({drive}) when v(x)=1 fall=1
.meas dc last when I({drive})=-250m cross=last
.meas dc area integ I({drive}) from=0.5 to=1.5
.meas dc mean avg I({drive}) from=0.5 to=1.5
.meas dc rms rms I({drive}) from=0.5 to=1.5"));
        let run = |threads| d.run("dc", &["--threads", threads, "--probe", "v(x)"]);
        let serial = run("1");
        let parallel = run("20");
        assert_eq!(serial.stderr, parallel.stderr);
        let log = String::from_utf8_lossy(&serial.stderr).into_owned();
        assert_eq!(output(serial), output(parallel));
        // Integrate -x/2 over two full traversals and one half traversal.
        for (key, expected) in [
            ("first", -0.5), ("slope", -0.5), ("returned", 1.5), ("rate", -0.5),
            ("last", 0.5), ("area", -1.1875), ("mean", -0.475),
            ("rms", (59_f64 / 240.).sqrt()),
        ] {
            let value = log.lines().find_map(|s| s.strip_prefix(&format!("{key} = "))).unwrap();
            close(value.parse().unwrap(), expected, 1e-12);
        }
    }
}

fn analysis_at_threads(deck: &Deck, cmd: &str, args: &[&str], threads: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&deck.0)
        .env("RAYON_NUM_THREADS", threads)
        .args(analysis_command::args(cmd))
        .args(["test.sp", "--threads", threads])
        .args(args)
        .output()
        .unwrap()
}

// Compare round-trippable CSV values and measurement logs byte for byte.
fn deterministic_analysis(deck: &Deck, cmd: &str, args: &[&str]) -> (String, String) {
    let run = |threads| {
        let result = analysis_at_threads(deck, cmd, args, threads);
        assert!(result.status.success(), "{result:?}");
        (
            String::from_utf8(result.stdout).unwrap(),
            String::from_utf8(result.stderr).unwrap(),
        )
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    serial
}

#[test]
fn single_analysis_rejects_the_second_active_card_1375() {
    let devices = "V1 a 0 0 AC 1
V2 b 0 0
R1 a out {agauss(1k,10,1)}
R2 b fb 2k
Vp out fb 0";
    let circuit = format!("two sweeps\n{devices}");
    let deck = Deck::new(&circuit);
    let reject = |cmd, args: &[&str], location: &str, message: &str| {
        let run = deck.run(cmd, args);
        assert_eq!(run.status.code(), Some(3), "{cmd} {args:?}: {run:?}");
        assert!(run.stdout.is_empty(), "{run:?}");
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(err.contains(location) && err.contains(message), "{err}");
        assert!(err.contains("Use zams DECK or zams -b DECK"), "{err}");
    };
    for (kind, first, second) in [
        ("dc", ".dc V1 0 1 .5", ".DC V2 0 1 .5"),
        ("ac", ".ac lin 3 1meg 3meg", ".AC lin 3 10meg 30meg"),
        ("tran", ".tran 1u 4u", ".TRAN 1u 2u"),
        ("stb", ".stb Vp dec 5 1 1meg", ".STB Vp dec 5 1 10"),
    ] {
        let message = format!("multiple .{kind} analysis cards");
        let cmd = if kind == "tran" { "sim" } else { kind };
        let probe = if kind == "stb" {
            &[][..]
        } else {
            &["--probe", "v(out)"]
        };
        for (header, guard, end) in [
            ("two sweeps", "", ""),
            (MIXED_CONTROL_HEADER, "", ""),
            (
                MIXED_CONTROL_HEADER,
                ".step param en list 0 1\n.if en\n",
                ".endif\n",
            ),
        ] {
            let prefix = format!("{header}\n{devices}\n{first}\n{guard}");
            let location = format!("test.sp:{}:", prefix.lines().count() + 1);
            deck.write("test.sp", &format!("{prefix}{second}\n{end}.end"));
            reject(cmd, probe, &location, &message);
            reject(
                "mc",
                &[
                    "--analysis",
                    kind,
                    "--runs",
                    "4",
                    "--probe",
                    if kind == "stb" { "magnitude" } else { "v(out)" },
                ],
                &location,
                &message,
            );
            if guard.is_empty() {
                assert_eq!(batch_report(&deck, &[])["runs"].array().len(), 2);
            }
        }
    }

    let spec = [
        "--analysis",
        "dc",
        "--runs",
        "20",
        "--seed",
        "123",
        "--spec",
        "x < 0.5",
        "--report",
        "summary",
    ];
    deck.write(
        "test.sp",
        &format!(
            "{circuit}\n.dc V1 0 1 .5\n.if 1\n.include second.inc\n.endif\n.meas dc x max v(out)"
        ),
    );
    for second in [
        ".dc V2 0 1 .5",
        ".dc temp 27 37 10",
        ".dc R1 1k 2k 1k",
        ".dc V2 list 0 1",
    ] {
        deck.write("second.inc", second);
        reject(
            "dc",
            &["--probe", "v(out)"],
            "second.inc:1:",
            "multiple .dc",
        );
        reject("mc", &spec, "second.inc:1:", "multiple .dc");
        assert_eq!(
            batch_report(&deck, &[])["runs"].array().len(),
            2,
            "{second}"
        );
    }
    deck.write("second.inc", "* only the first sweep");
    let (csv, _) = deterministic_analysis(&deck, "mc", &spec);
    assert!(csv.trim_end().ends_with(",0,0"), "{csv}");

    deck.write(
        "test.sp",
        &format!("{circuit}\n.dc data=d\n.dc data=d\n.data d bias\n1\n.enddata\n.param bias=0"),
    );
    reject("dc", &["--probe", "v(out)"], "test.sp:8:", "multiple .dc");
    assert_eq!(batch_report(&deck, &[])["runs"].array().len(), 2);

    let commands = format!("{circuit}\n.control\nac lin 3 1meg 3meg\nac lin 3 10meg 30meg\n.endc");
    deck.write("test.sp", &commands);
    for cmd in ["ac", "acmatch"] {
        reject(
            cmd,
            &["--probe", "v(out)"],
            "test.sp:9:",
            "multiple .control ac sweeps",
        );
    }
    reject("xf", &["--probe", "v(out)"], "test.sp:9:", "multiple .ac");
    deck.write("test.sp", &format!("{commands}\n.xf V(out) lin 1 1k 1k"));
    assert!(output(deck.run("xf", &[])).contains("1000,"));
}

#[test]
fn single_analysis_counts_native_and_spice_ac_in_source_order() {
    let native = "simulator lang=spectre\nac1 ac start=1k stop=2k lin=2";
    let spice = "simulator lang=spice\n.ac lin 2 3k 4k";
    for (first, second) in [(native, spice), (spice, native)] {
        let deck = Deck::new(&format!(
            "{MIXED_CONTROL_HEADER}\nV1 out 0 DC 1 AC 1\n{first}\n{second}"
        ));
        let run = deck.run("ac", &["--probe", "v(out)"]);
        assert_eq!(run.status.code(), Some(3), "{run:?}");
        let error = String::from_utf8_lossy(&run.stderr);
        assert!(
            error.contains("test.sp:8: multiple .ac analysis cards"),
            "{error}"
        );
        assert!(error.contains("Use zams DECK or zams -b DECK"), "{error}");
        assert_eq!(batch_report(&deck, &[])["runs"].array().len(), 2);
    }
}

#[test]
fn single_analysis_rejects_duplicate_native_transients_with_or_without_spice() {
    for suffix in ["", "\nsimulator lang=spice\n.include load.inc"] {
        let deck = Deck::new(&format!(
            "simulator lang=spectre
drive (out 0) vsource dc=1
first tran stop=2u step=1u
second tran stop=4u step=1u{suffix}"
        ));
        deck.write("load.inc", "R1 out 0 1k");
        let run = deck.run("sim", &["--probe", "v(out)"]);
        assert_eq!(run.status.code(), Some(3), "{run:?}");
        assert!(
            String::from_utf8_lossy(&run.stderr)
                .contains("test.sp:4: multiple .tran analysis cards"),
            "{run:?}"
        );
        assert_eq!(batch_report(&deck, &[])["runs"].array().len(), 2);
    }
}

#[test]
fn single_analysis_checks_only_the_selected_sweep_per_case() {
    // Mixed decks use native Spectre alterations, so exercise each SPICE
    // guard arm directly there and keep the SPICE .alter replacement too.
    for (header, enabled, alter, rows) in [
        ("conditional", 1, "\n.alter longer\n.dc V1 0 2 1", 6),
        (MIXED_CONTROL_HEADER, 1, "", 3),
        (MIXED_CONTROL_HEADER, 0, "", 7),
    ] {
        let deck = Deck::new(&format!(
            "{header}
V1 out 0 0
.param enabled={enabled}
.if enabled
.dc V1 0 1 1
.else
.dc V1 0 5 1
.endif
.ac lin 3 1 10
.ac lin 3 10 100{alter}"
        ));
        let (csv, _) = deterministic_analysis(&deck, "dc", &["--probe", "v(out)"]);
        assert_eq!(csv.lines().count(), rows, "{csv}");
    }
}

// A SPICE language header alone can still take the plain SPICE reader.
const MIXED_CONTROL_HEADER: &str =
    "simulator lang=spectre\nanchor (ref 0) resistor r=1k\nsimulator lang=spice";
const THERMAL_DIVIDER: &str = "V1 in 0 DC 1 AC 1
R1 in out 1k tc1=10m
R2 out 0 1k
.temp 27";

fn deterministic_batch(deck: &Deck) -> String {
    let run = |threads| {
        let result = run_spice(deck, &["--json", "--threads", threads]);
        assert!(result.status.success(), "{result:?}");
        assert!(result.stderr.is_empty(), "{result:?}");
        String::from_utf8(result.stdout).unwrap()
    };
    let serial = run("1");
    assert_eq!(serial, crate::result::serial_provenance(&run("4")));
    serial
}

#[test]
fn control_batch_shared_commands_keep_guarded_analysis_points() {
    let deck = Deck::new("");
    for (values, order) in [("0 1", [0., 1.]), ("1 0", [1., 0.])] {
        let run = |otherwise: &str, program: &str| {
            deck.write(
                "test.sp",
                &format!(
                    "plain
V1 out 0 DC 1 AC 1
.step param en list {values}
.if en
.ac lin 2 3k 4k
{otherwise}
.endif
.control
{program}
.endc"
                ),
            );
            let report = json::parse(&deterministic_batch(&deck));
            report["runs"]
                .array()
                .iter()
                .map(|r| {
                    assert_eq!(r["analysis"].string(), "ac");
                    let rows = r["table"]["rows"].array();
                    assert_eq!(rows.len(), 2);
                    (
                        r["coordinates"]["en"].number(),
                        rows[0].at(0),
                        rows[1].at(0),
                    )
                })
                .collect::<Vec<_>>()
        };
        let otherwise = ".else\n.ac lin 2 1k 2k";
        let declared = order.map(|en| (en, 1000. + 2000. * en, 2000. + 2000. * en));
        let explicit = order.map(|en| (en, 5000., 6000.));
        assert_eq!(run(otherwise, "run"), declared);
        assert_eq!(run("", "run"), [(1., 3000., 4000.)]);
        assert_eq!(run(otherwise, "ac lin 2 5k 6k"), explicit);
        assert_eq!(
            run(otherwise, "run\nac lin 2 5k 6k"),
            [declared, explicit].concat()
        );
    }
}

#[test]
fn control_inactive_block_allows_unconditional_reset() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        for axis in ["", ".param x=0\n.step param x list 1 2"] {
            let base = format!("{header}\n{THERMAL_DIVIDER}\n.param en=0\n{axis}");
            let program = ".control\noption temp=77\ntran 1u 2u\nreset\ntran 1u 2u\n.endc";
            let deck = Deck::new(&format!("{base}\n{program}"));
            let run = || deterministic_analysis(&deck, "sim", &["--probe", "v(out)"]);
            let expected = run();
            deck.write(
                "test.sp",
                &format!("{base}\n.if en\n.control\nquit\n.endc\n.endif\n{program}"),
            );
            assert_eq!(run(), expected);
        }
    }
}

#[test]
fn control_inactive_blocks_leave_deck_sweeps_intact() {
    let deck = Deck::new("");
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let base = format!("{header}\nV1 in 0 DC 1 AC 1\nR1 in out 1k\nR2 fb 0 1k\nVp out fb 0");
        for (cmd, cards, command) in [
            ("ac", ".ac lin 2 1k 2k", "ac lin 2 3k 4k"),
            ("dc", ".dc V1 0 1 1", "dc V1 2 3 1"),
            ("stb", ".stb Vp lin 2 1k 2k", "stb Vp lin 2 3k 4k"),
            ("xf", ".xf V(out) lin 2 1k 2k", "xf V(out) lin 2 3k 4k"),
            (
                "xf",
                ".xf V(out) lin 2 1k 2k\n.ac lin 2 5k 6k",
                "xf V(out) lin 2 3k 4k",
            ),
            ("sim", ".tran 1u 2u", "tran 1u 3u"),
        ] {
            let args = if matches!(cmd, "stb" | "xf") {
                &[][..]
            } else {
                &["--probe", "v(out)"]
            };
            let run = |src: &str| {
                deck.write("test.sp", src);
                (
                    deterministic_analysis(&deck, cmd, args),
                    deterministic_batch(&deck),
                )
            };
            for (defs, guard) in [("", "0"), (".param en=0", "en")] {
                let src = format!("{base}\n{defs}\n{cards}");
                let block = format!("{src}\n.if {guard}\n.control\n{command}\n.endc\n.endif");
                assert_eq!(run(&block), run(&src), "{block}");
            }

            // Compare each coordinate with the same grid and only its
            // selected cards. With no script, batch runs both XF and AC.
            for values in ["0 1", "1 0"] {
                let src = format!("{base}\n.param en=0\n.step param en list {values}");
                let block = format!("{src}\n{cards}\n.if en\n.control\n{command}\n.endc\n.endif");
                let ((csv, log), batch) = run(&block);
                let at = |csv: &str, batch: &str, en: f64| {
                    let rows: Vec<_> = csv
                        .lines()
                        .skip(1)
                        .filter(|l| l.split(',').next().unwrap().parse::<f64>().unwrap() == en)
                        .map(str::to_owned)
                        .collect();
                    let report = json::parse(batch);
                    let runs: Vec<_> = report["runs"]
                        .array()
                        .iter()
                        .filter(|r| r["coordinates"]["en"].number() == en)
                        .map(|r| format!("{:?} {:?}", r["analysis"], r["table"]))
                        .collect();
                    assert!(
                        !rows.is_empty() && !runs.is_empty(),
                        "{block}: {csv} {batch}"
                    );
                    (rows, runs)
                };
                for (en, selected) in [(0., cards.to_owned()), (1., format!(".{command}"))] {
                    let ((expected, expected_log), report) = run(&format!("{src}\n{selected}"));
                    assert_eq!(csv.lines().next(), expected.lines().next());
                    assert_eq!(log, expected_log, "{block}");
                    assert_eq!(at(&csv, &batch, en), at(&expected, &report, en), "{block}");
                }
            }
        }
    }
}

#[test]
fn control_inactive_quit_does_not_stop_a_later_unconditional_block() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let base = format!("{header}\nV1 out 0 DC 1 AC 1\n.param en=0");
        let later = ".control\nac lin 2 1k 2k\n.endc";
        let deck = Deck::new(&format!("{base}\n{later}"));
        let run = || {
            (
                deterministic_analysis(&deck, "ac", &["--probe", "v(out)"]),
                deterministic_batch(&deck),
            )
        };
        let expected = run();
        deck.write(
            "test.sp",
            &format!("{base}\n.if en\n.control\nquit\n.endc\n.endif\n{later}"),
        );
        assert_eq!(run(), expected);
        let before = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args(["--json", "test.sp", "--threads", "1"])
            .output()
            .unwrap();
        assert_eq!(output(before), expected.1);
    }
}

#[test]
fn control_mixed_fixed_guard_selects_exports_before_opening_files() {
    for en in [0, 1] {
        for batch in [false, true] {
            let run = |threads| {
                let deck = Deck::new(&format!(
                    "{MIXED_CONTROL_HEADER}\nV1 out 0 1\n.param en={en}\n.tran 1u 2u
.save v(out)
.if en
.control
run
wrdata extra.dat v(out)
.endc
.endif"
                ));
                output(if batch {
                    run_spice(&deck, &["--threads", threads])
                } else {
                    analysis_at_threads(&deck, "sim", &[], threads)
                });
                let data = deck.0.join("extra.dat");
                assert_eq!(data.exists(), en == 1);
                data.exists().then(|| fs::read(data).unwrap())
            };
            assert_eq!(run("1"), run("4"));
        }
    }
}

#[test]
fn control_reset_rejects_measurements_on_the_wrong_side_of_reset_1392() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        for (kind, drive, command, probe) in [
            ("dc", "1", "dc V1 0 1 1", "v(out)"),
            ("ac", "1 ac 1", "ac lin 2 1 2", "vm(out)"),
        ] {
            for (measure, guard) in [
                ("meas", ""),
                (
                    "measure",
                    ".step param en list 0 1\n.if en\nR3 ref2 0 1k\n.endif\n",
                ),
            ] {
                let deck = Deck::new(&format!(
                    "{header}
V1 in 0 {drive}
R1 in out 1k tc1=10m
R2 out 0 1k
.temp 27
.op
{guard}.control
option temp=77
run
{measure} {kind} hot find {probe} at=1
reset
{command}
meas {kind} nom find {probe} at=1
.endc"
                ));
                for threads in ["1", "4"] {
                    let result = analysis_at_threads(&deck, kind, &["--probe", "v(out)"], threads);
                    assert_eq!(result.status.code(), Some(3), "{header} {kind}: {result:?}");
                    assert!(result.stdout.is_empty());
                    let err = String::from_utf8_lossy(&result.stderr);
                    assert!(
                        err.contains("measurement") && err.contains("across reset"),
                        "{err}"
                    );
                    assert!(!err.contains("hot = "), "{err}");
                }
            }
        }
    }
}

fn reject_guarded_control(deck: &Deck, sim_args: &[&str], expected: &str) {
    let run = |threads| {
        [
            analysis_at_threads(deck, "sim", sim_args, threads),
            run_spice(deck, &["--threads", threads]),
        ]
        .map(|result| {
            assert_eq!(result.status.code(), Some(3), "{result:?}");
            assert!(result.stdout.is_empty(), "{result:?}");
            let err = String::from_utf8(result.stderr).unwrap();
            assert!(err.contains(expected), "{err}");
            assert_eq!(err.matches("test.sp:").count(), 1, "{err}");
            assert!(!deck.0.join("base.dat").exists() && !deck.0.join("extra.dat").exists());
            err
        })
    };
    assert_eq!(run("1"), run("4"));
}

#[test]
fn control_guarded_plain_run_cannot_shift_another_blocks_export() {
    let extra = ".if en\n.control\ntran 1u 3u\n.endc\n.endif";
    for write in ["wrdata", "write"] {
        let base = format!(".control\ntran 1u 2u\n{write} base.dat v(out)\n.endc");
        for values in ["0 1", "1 0"] {
            for (first, second, opening) in [(extra, base.as_str(), 5), (base.as_str(), extra, 9)] {
                let deck = Deck::new(&format!(
                    "plain\nV1 out 0 1\n.step param en list {values}\n{first}\n{second}"
                ));
                reject_guarded_control(
                    &deck,
                    &[],
                    &format!("test.sp:{opening}: guarded .control output"),
                );
            }
        }
    }
}

#[test]
fn control_guarded_plain_export_checks_sites_even_when_run_counts_match() {
    let deck = Deck::new(
        "plain
V1 out 0 1
.step param en list 1 0
.if en
.control
tran 1u 3u
.endc
.else
.control
tran 1u 4u
.endc
.endif
.control
tran 1u 2u
wrdata base.dat v(out)
.endc",
    );
    reject_guarded_control(&deck, &[], "test.sp:5: guarded .control output");
}

#[test]
fn control_guarded_plain_export_keeps_both_points_for_a_constant_schedule() {
    let run = |threads| {
        let deck = Deck::new(
            "plain
V1 out 0 {en}
.step param en list 1 2
.if en
.control
tran 1u 3u
.endc
.endif
.control
tran 1u 2u
wrdata base.dat v(out)
.endc",
        );
        let result = analysis_at_threads(&deck, "sim", &[], threads);
        assert!(result.status.success(), "{result:?}");
        fs::read_to_string(deck.0.join("base.dat")).unwrap()
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    let values: Vec<f64> = serial
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(
        values,
        [0., 1., 1e-6, 1., 2e-6, 1., 0., 2., 1e-6, 2., 2e-6, 2.]
    );
}

#[test]
fn control_guarded_mixed_exports_fail_before_opening_either_file() {
    for write in ["wrdata", "write"] {
        let deck = Deck::new(&format!(
            "{MIXED_CONTROL_HEADER}
V1 out 0 1
.step param en list 0 1
.if en
.control
tran 1u 3u
{write} extra.dat v(out)
.endc
.endif
.control
tran 1u 2u
{write} base.dat v(out)
.endc"
        ));
        reject_guarded_control(&deck, &[], "test.sp:7: guarded .control output");
    }
}

#[test]
fn control_guarded_mixed_exports_locate_the_block_after_an_unconditional_write() {
    for write in ["wrdata extra.dat v(out)", ""] {
        let deck = Deck::new(&format!(
            "{MIXED_CONTROL_HEADER}
V1 out 0 1
.step param en list 0 1
.control
tran 1u 2u
wrdata base.dat v(out)
.endc
.if en
.control
tran 1u 3u
{write}
.endc
.endif"
        ));
        reject_guarded_control(&deck, &[], "test.sp:11: guarded .control output");
    }
}

#[test]
fn control_guarded_mixed_include_rejects_writes_before_opening_either_file() {
    // A step selects the file per point. A fixed parameter selects it
    // during sampling layout expansion instead.
    for enable in [".step param en list 0 1", ".param en=1"] {
        let deck = Deck::new(&format!(
            "{MIXED_CONTROL_HEADER}
V1 out 0 1
{enable}
.if en
.include extra.inc
.endif
.control
tran 1u 2u
wrdata base.dat v(out)
.endc"
        ));
        deck.write(
            "extra.inc",
            ".control\ntran 1u 3u\nwrdata extra.dat v(out)\n.endc",
        );
        reject_guarded_control(
            &deck,
            &[],
            "extra.inc:1: .control in a guard-selected include",
        );
    }
}

#[test]
fn control_guarded_mixed_include_rejects_reset_before_running_hot() {
    for enable in [".step param en list 1 2", ".param en=1"] {
        let deck = Deck::new(&format!(
            "{MIXED_CONTROL_HEADER}
V1 in 0 1
R1 in out 1k tc1=10m
R2 out 0 1k
{enable}
.if en
.include extra.inc
.endif"
        ));
        deck.write(
            "extra.inc",
            ".control\noption temp=77\nop\nreset\ntran 1u 2u\n.endc",
        );
        reject_guarded_control(
            &deck,
            &["--probe", "v(out)"],
            "extra.inc:1: .control in a guard-selected include",
        );
    }
}

#[test]
fn control_commands_replace_native_analyses_1375() {
    let deck = Deck::new("");
    for (cmd, native, command) in [
        ("sim", "t1 tran stop=9u step=1u", "tran 1u 2u"),
        ("ac", "a1 ac start=10 stop=20 lin=2", "ac lin 2 1 2"),
        (
            "dc",
            "d1 dc dev=V1 param=dc start=0 stop=9 step=1",
            "dc V1 0 1 1",
        ),
    ] {
        let run = |before: &str, program: &str| {
            deck.write("test.sp", &format!("{MIXED_CONTROL_HEADER}\n{THERMAL_DIVIDER}\nsimulator lang=spectre\n{before}\nsimulator lang=spice\n.control\n{program}\n.endc"));
            deterministic_analysis(&deck, cmd, &["--probe", "v(out)"]).0
        };
        assert_eq!(run(native, command), run("", command));
        if cmd == "sim" {
            let csv = run(native, &format!("run\n{command}"));
            assert_eq!(csv.lines().count(), 1 + 9 + 2, "{csv}");
        }
    }
}

#[test]
fn single_analysis_op_ignores_duplicate_dc_cards_with_data_1375() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!(
            "{header}
V1 out 0 1
R1 out 0 1k
.dc V1 0 1 1
.dc V1 1 2 1
.data d bias
1
.enddata"
        ));
        let csv = output(deck.run("op", &[]));
        assert!(csv.contains("v(out)") && csv.contains("-0.001"), "{csv}");
        assert_eq!(batch_report(&deck, &[])["runs"].array().len(), 2);
    }
}

#[test]
fn control_batch_rebinds_temperature_and_step_guards_after_reset_1392() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        for (kind, analysis, expr) in [
            ("tran", "tran 1u 2u", "v(out) at=1u"),
            ("dc", "dc V1 0 1 1", "v(out) at=1"),
            ("ac", "ac lin 2 1 2", "vm(out) at=1"),
        ] {
            for guard in [
                "",
                ".step param en list 0 1\n.if temper > 50 && en\nR3 out 0 1k\n.endif\n",
                ".func hot(x) {temper > x}\n.step param en list 0 1\n.if hot(50) && en\nR3 out 0 1k\n.endif\n",
            ] {
                let deck = Deck::new(&format!(
                    "{header}
{THERMAL_DIVIDER}
{guard}.{analysis}
.control
option temp=77
run
meas {kind} hot find {expr}
reset
run
meas {kind} nom find {expr}
.endc"
                ));
                let expected = if guard.is_empty() {
                    vec![0.4, 0.5]
                } else {
                    vec![0.4, 0.25, 0.5, 0.5]
                };
                let values = |threads| {
                    let report = batch_report(&deck, &["--threads", threads]);
                    let runs = report["runs"].array();
                    assert_eq!(runs.len(), expected.len(), "{header} {kind} {guard}");
                    runs.iter()
                        .enumerate()
                        .map(|(i, run)| {
                            let name = if i < runs.len() / 2 { "hot" } else { "nom" };
                            run["measurements"][name].number()
                        })
                        .collect::<Vec<_>>()
                };
                assert_eq!(values("1"), expected, "{header} {kind} {guard}");
                assert_eq!(values("4"), expected);
            }
        }
    }
}

#[test]
fn control_reset_follows_temperature_functions_in_guards_and_steps() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        reject_temperature_reset(
            header,
            ".step param corner list 1 2\n.if corner\n.include load.inc\n.endif\n.if hot(50)\nR2 out 0 1k\n.endif",
            ".func hot(x) {temper > x}",
        );
        for declarations in [".func hot(x) {temper > x}", ".include load.inc"] {
            for guard in ["hot(50)", "enabled"] {
                reject_temperature_reset(
                    header,
                    &format!("{declarations}\n.param enabled=hot(50)\n.step param corner list 1 2\n.if {guard}\nR2 out 0 1k\n.endif"),
                    ".func hot(x) {temper > x}",
                );
            }
        }
        reject_temperature_reset(
            header,
            ".func reading(x) {temper+x}\n.step param corner list {reading(1)} 2",
            "",
        );
    }
}

#[test]
fn control_reset_mixed_ac_binds_device_and_analysis_guards_at_each_step() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let circuit = format!(
            "{header}
V1 in 0 DC 1 AC 1
R1 in out 1k tc1=10m
.step param en list 0 1
.if en
R2 out 0 1k
.endif"
        );
        let deck = Deck::new("");
        deck.write("on.inc", ".ac lin 2 3k 4k");
        deck.write("off.inc", ".ac lin 2 1k 2k");
        for (analysis, frequencies) in [
            (".ac lin 2 1k 2k", [1000., 2000., 1000., 2000.]),
            (
                ".if en\n.ac lin 2 3k 4k\n.else\n.ac lin 2 1k 2k\n.endif",
                [1000., 2000., 3000., 4000.],
            ),
            (
                ".if en\n.include on.inc\n.else\n.include off.inc\n.endif",
                [1000., 2000., 3000., 4000.],
            ),
        ] {
            deck.write(
                "test.sp",
                &format!("{circuit}\n{analysis}\n.control\noption temp=77\nrun\nreset\n.endc"),
            );
            let (csv, _) = deterministic_analysis(&deck, "ac", &["--probe", "v(out)"]);
            let rows: Vec<_> = csv
                .lines()
                .skip(1)
                .map(|row| {
                    let mut fields = row.split(',').map(|s| s.parse::<f64>().unwrap());
                    (
                        fields.next().unwrap(),
                        fields.next().unwrap(),
                        fields.next().unwrap(),
                    )
                })
                .collect();
            assert_eq!(rows.len(), 4, "{csv}");
            for (i, (en, frequency, real)) in rows.into_iter().enumerate() {
                assert_eq!(en, (i / 2) as f64, "{csv}");
                assert_eq!(frequency, frequencies[i], "{csv}");
                close(real, if en == 0. { 1. } else { 0.4 }, 1e-14);
            }
        }
    }
}

fn check_step_voltages(circuit: &str, expected: &[f64]) {
    check_step_with_include(circuit, None, expected);
}

fn check_step_with_include(circuit: &str, include: Option<&str>, expected: &[f64]) {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!("{header}\n{circuit}\n.control\ntran 1u 2u\n.endc"));
        if let Some(text) = include {
            deck.write("level.inc", text);
        }
        let (csv, _) = deterministic_analysis(&deck, "sim", &["--probe", "v(out)"]);
        let values: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|row| row.rsplit_once(',').unwrap().1.parse().unwrap())
            .collect();
        assert_eq!(values, expected, "{header} {circuit}: {csv}");
    }
}

#[test]
fn control_mixed_subcircuit_calls_functions_from_eager_and_selected_includes() {
    for include in [".include level.inc", ".if en\n.include level.inc\n.endif"] {
        check_step_with_include(
            &format!(
                ".param en=0
.step param en list 1 2
{include}
.subckt cell out bias=0
V1 out 0 {{twice(bias)}}
.ends
X1 out cell bias={{en}}"
            ),
            Some(".func twice(x) {2*x}"),
            &[2., 2., 4., 4.],
        );
    }
}

#[test]
fn control_mixed_selected_subcircuit_inherits_an_earlier_library_function() {
    let deck = Deck::new(&format!(
        "{MIXED_CONTROL_HEADER}
.step param en list 1 2
.include functions.inc
.if en
.include cell.inc
.endif
X1 out cell
.tran 1u 2u"
    ));
    deck.write("functions.inc", ".func twice(x) {2*x}");
    deck.write("cell.inc", ".subckt cell out\nV1 out 0 {twice(2)}\n.ends");
    let (csv, _) = deterministic_analysis(&deck, "sim", &["--probe", "v(out)"]);
    let values: Vec<f64> = csv
        .lines()
        .skip(1)
        .map(|row| row.rsplit_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(values, [4., 4., 4., 4.]);
}

#[test]
fn control_mixed_included_functions_resolve_helpers_in_the_declaring_scope() {
    check_step_with_include(
        ".param en=0\n.step param en list 1 2\n.include level.inc\nX1 out cell bias={en}",
        Some(
            ".func scale(x) {2*x}
.func wrap(x) {scale(x)}
.subckt cell out bias=0
V1 out 0 {wrap(scale(bias))}
.func scale(x) {x+3}
.ends",
        ),
        &[8., 8., 10., 10.],
    );
}

#[test]
fn control_mixed_included_functions_select_default_and_middle_elseif() {
    for (definitions, expected) in [
        (".func f(x) {x}\n.if en\n.func f(x) {2*x}\n.endif", [3., 3., 6., 6., 6., 6.]),
        (".if en == 0\n.func f(x) {x}\n.elseif en == 1\n.func f(x) {2*x}\n.else\n.func f(x) {3*x}\n.endif", [3., 3., 6., 6., 9., 9.]),
    ] {
        check_step_with_include(
            ".step param en list 0 1 2\n.include level.inc\nV1 out 0 {f(3)}",
            Some(definitions),
            &expected,
        );
        for en in [0, 1] {
            check_step_with_include(
                &format!(".param en={en}\n.include level.inc\nV1 out 0 {{f(3)}}"),
                Some(definitions),
                &expected[2 * en..2 * en + 2],
            );
        }
    }
}

#[test]
fn control_mixed_step_uses_guarded_included_functions_in_later_predicates() {
    check_step_with_include(
        ".step param en list 0 1
.include level.inc
.if f(1)
V1 out 0 4
.else
V1 out 0 2
.endif",
        Some(".if en\n.func f(x) {x}\n.else\n.func f(x) {0*x}\n.endif"),
        &[2., 2., 4., 4.],
    );
}

#[test]
fn control_mixed_step_exposes_selected_parameters_to_later_guards() {
    check_step_voltages(
        "V1 in 0 1
R1 in out 1k
.step param corner list 0 1
.if corner
.param load=1
.else
.param load=0
.endif
.if load
R2 out 0 1k
.endif",
        &[1., 1., 0.5, 0.5],
    );
}

#[test]
fn control_mixed_step_selected_parameter_overrides_unconditional_default() {
    check_step_voltages(
        "V1 in 0 1
R1 in out 1k
.param load=0
.step param corner list 0 1
.if corner
.param load=1
.endif
.if load
R2 out 0 1k
.endif",
        &[1., 1., 0.5, 0.5],
    );
}

#[test]
fn control_mixed_step_uses_guard_selected_parameter_as_range_bound() {
    check_step_voltages(
        "V1 out 0 {bias}
.param enabled=1
.if enabled
.param limit=2
.else
.param limit=5
.endif
.step param bias 1 {limit} 1",
        &[1., 1., 2., 2.],
    );
}

#[test]
fn control_mixed_step_binds_guard_selected_alias_at_each_list_prefix() {
    check_step_voltages(
        "V1 out 0 {bias}
.param level=2
.step param corner list 0 1
.if corner
.param level=5
.endif
.step param bias list {level}",
        &[2., 2., 5., 5.],
    );
}

#[test]
fn control_step_selects_included_parameters_at_each_list_prefix() {
    for included in [
        ".param level=5",
        ".params level=5",
        ".if corner\n.params level=5\n.endif",
    ] {
        check_step_with_include(
            "V1 out 0 {bias}
.param level=2
.step param corner list 0 1
.if corner
.include level.inc
.endif
.step param bias list {level}",
            Some(included),
            &[2., 2., 5., 5.],
        );
    }
}

#[test]
fn control_step_rejects_a_list_alias_that_an_unbound_include_can_replace() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!(
            "{header}
V1 out 0 {{bias}}
.param level=2
.step param bias list {{level}}
.step param corner list 0 1
.if corner
.include level.inc
.endif
.control
tran 1u 2u
.endc"
        ));
        deck.write("level.inc", ".param level=5");
        let run = deck.run("sim", &["--probe", "v(out)"]);
        assert_eq!(run.status.code(), Some(3), "{header}: {run:?}");
        assert!(run.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&run.stderr).contains("level"),
            "{run:?}"
        );
    }
}

#[test]
fn control_run_counts_only_the_active_deck_analysis() {
    let deck = Deck::new("");
    let probe = ["--probe", "v(out)"];
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let base = format!("{header}\n{THERMAL_DIVIDER}");
        let control = ".control\noption temp=77\nrun\nreset";
        for card in [".op", ".op\n.if 0\n.tran 1u 9u\n.endif"] {
            deck.write(
                "test.sp",
                &format!("{base}\n{card}\n{control}\ntran 1u 2u\n.endc"),
            );
            let (csv, _) = deterministic_analysis(&deck, "sim", &probe);
            deck.write("test.sp", &format!("{base}\n.tran 1u 2u"));
            assert_eq!(csv, output(deck.run("sim", &probe)), "{header} {card}");
        }

        for (cards, dedicated) in [
            (".xf V(out) lin 1 1k 1k", true),
            (".op\n.if 0\n.xf V(out) lin 1 1k 1k\n.endif", false),
            (".op\n.if 1\n.xf V(out) lin 1 1k 1k\n.endif", true),
            (
                ".op\n.param usexf=0\n.if usexf\n.xf V(out) lin 1 1k 1k\n.endif",
                false,
            ),
        ] {
            deck.write(
                "test.sp",
                &format!("{base}\n{cards}\n{control}\nac lin 3 3k 4k\n.endc"),
            );
            let (csv, _) = deterministic_analysis(&deck, "xf", &probe);
            let row = csv.lines().nth(1).unwrap().split(',').collect::<Vec<_>>();
            let (frequency, gain) = if dedicated {
                ("1000", 0.4)
            } else {
                ("3000", 0.5)
            };
            assert_eq!(row[0], frequency, "{csv}");
            close(row[3].parse().unwrap(), gain, 1e-14);

            deck.write(
                "test.sp",
                &format!("{base}\n{cards}\n.ac lin 3 2k 3k\n.ac lin 3 3k 4k"),
            );
            let run = deck.run("xf", &probe);
            if !dedicated {
                assert_eq!(run.status.code(), Some(3), "{run:?}");
                assert!(
                    String::from_utf8_lossy(&run.stderr).contains("multiple .ac"),
                    "{run:?}"
                );
            } else {
                assert!(output(run).contains("1000,"));
            }
        }
        // Without run, only the explicit command executes, in either order.
        for (cmd, card, command) in [
            ("ac", ".ac lin 3 1k 2k", "ac lin 3 3k 4k"),
            ("sim", ".tran 1u 9u", "tran 1u 2u"),
            ("dc", ".dc V1 0 2 1", "dc V1 0 1 .5"),
            ("stb", ".stb Vp lin 3 1k 2k", "stb Vp lin 3 3k 4k"),
        ] {
            let args = if cmd == "stb" { &[][..] } else { &probe };
            let src = if cmd == "stb" {
                format!("{header}\nV1 in 0 1\nR1 in out 1k\nR2 fb 0 1k\nVp out fb 0")
            } else {
                base.clone()
            };
            deck.write("test.sp", &format!("{src}\n.{command}"));
            let expected = output(deck.run(cmd, args));
            if cmd == "ac" {
                let frequencies: Vec<_> = expected
                    .lines()
                    .skip(1)
                    .map(|row| row.split(',').next().unwrap())
                    .collect();
                assert_eq!(frequencies, ["3000", "3500", "4000"]);
            }
            let block = format!(".control\n{command}\n.endc");
            for body in [format!("{card}\n{block}"), format!("{block}\n{card}")] {
                deck.write("test.sp", &format!("{src}\n{body}"));
                let (csv, _) = deterministic_analysis(&deck, cmd, args);
                assert_eq!(csv, expected, "{header} {body}");
            }
        }
    }
}

#[test]
fn control_reset_rejects_conflicting_op_settings_before_writing() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let deck = Deck::new("");
        for (cmd, card, program) in [
            ("op", "", "op\nreset\nop"),
            ("op", ".op", "run\nreset\nop"),
            ("dc", "", "op\nwrdata op.dat v(out)\nreset\ndc V1 0 1 1"),
            ("dc", "", "dc V1 0 1 1\nreset\nop\nwrite op.raw v(out)"),
            ("dc", ".op", "run\nwrdata op.dat v(out)\nreset\ndc V1 0 1 1"),
            (
                "ac",
                ".tran 1u 2u",
                "run\nwrdata op.dat v(out)\nreset\nac lin 3 1k 3k",
            ),
        ] {
            deck.write(
                "test.sp",
                &format!("{header}\n{THERMAL_DIVIDER}\n{card}\n.control\noption temp=77\n{program}\n.endc"),
            );
            let run = deck.run(cmd, &[]);
            assert_eq!(run.status.code(), Some(3), "{header} {program}: {run:?}");
            let err = String::from_utf8_lossy(&run.stderr);
            assert!(err.contains("separate plots"), "{err}");
            if cmd != "op" {
                let source = if program.starts_with("run") {
                    "run"
                } else {
                    "op"
                };
                assert!(
                    err.contains(&format!("{source} export")) && err.contains("reset"),
                    "{err}"
                );
            }
            assert!(run.stdout.is_empty());
            assert!(!deck.0.join("op.dat").exists());
            assert!(!deck.0.join("op.raw").exists());
        }
    }
}

// wrdata includes the initial point in addition to the print grid.
fn check_divider_output(deck: &Deck, file: &str, value: f64, runs: usize) -> String {
    let path = deck.0.join(file);
    let written = fs::read_to_string(&path).unwrap();
    fs::remove_file(path).unwrap();
    let samples: Vec<f64> = written
        .split_whitespace()
        .map(|x| x.parse().unwrap())
        .collect();
    assert_eq!(
        samples,
        [0., value, 1e-6, value, 2e-6, value].repeat(runs),
        "{file}"
    );
    written
}

#[test]
fn control_wrdata_keeps_each_deck_run_on_its_own_side_of_reset() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!(
            "{header}
{THERMAL_DIVIDER}
.tran 1u 2u
.control
option temp=77
run
wrdata hot.dat v(out)
reset
run
wrdata nom.dat v(out)
.endc"
        ));
        let run = |threads| {
            output(analysis_at_threads(&deck, "sim", &[], threads));
            [
                check_divider_output(&deck, "hot.dat", 0.4, 1),
                check_divider_output(&deck, "nom.dat", 0.5, 1),
            ]
        };
        assert_eq!(run("1"), run("4"));
    }
}

#[test]
fn control_run_needs_a_deck_window_even_with_clock_flags() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!(
            "{header}\n{THERMAL_DIVIDER}\n.op\n.control\nrun\nwrdata absent.dat v(out)\n.endc"
        ));
        for flag in ["--clock-period", "--fixed-clock"] {
            let run = deck.run("sim", &[flag, "1u", "--probe", "v(out)"]);
            assert_eq!(run.status.code(), Some(3), "{header} {flag}: {run:?}");
            assert!(
                String::from_utf8_lossy(&run.stderr).contains(".tran"),
                "{run:?}"
            );
            assert!(!deck.0.join("absent.dat").exists());
        }
    }
}

#[test]
fn control_wrdata_uses_the_first_actual_transient_after_an_op_run() {
    for header in ["output after reset", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!(
            "{header}
{THERMAL_DIVIDER}
.op
.if 0
.tran 1u 9u
.endif
.control
option temp=77
run
wrdata skipped.dat v(out)
reset
tran 1u 2u
wrdata values.dat v(out)
.endc"
        ));
        for args in [&[][..], &["--clock-period", "1u"]] {
            output(deck.run("sim", args));
            assert!(!deck.0.join("skipped.dat").exists());
            check_divider_output(&deck, "values.dat", 0.5, 1);
        }
    }
}

#[test]
fn control_skipped_run_does_not_measure_a_later_transient() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        for grid in ["", ".step param en list 0 1\n.if en\nR3 ref2 0 1k\n.endif"] {
            let deck = Deck::new(&format!(
                "{header}
{THERMAL_DIVIDER}
{grid}
.op
.if 0
.tran 1u 9u
.endif
.control
option temp=77
run
meas tran hot find v(out) at=1u
reset
tran 1u 2u
measure tran nom find v(out) at=1u
.endc"
            ));
            let (_, log) = deterministic_analysis(&deck, "sim", &["--probe", "v(out)"]);
            assert!(!log.contains("hot = "), "{header} {grid}: {log}");
            assert!(log.contains("nom = 5.00000000000000000e-1"), "{log}");
        }
    }
}

#[test]
fn control_reset_with_a_data_table_for_a_different_analysis() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!(
            "{header}
V1 in 0 DC 1 AC 1
R1 in out 1k tc1=10m
.param load=1
.if load
R2 out 0 1k
.endif
.data corners load
1
.enddata
.tran 1u 2u sweep data=corners
.ac lin 2 1k 2k
.control
option temp=77
op
reset
run
.endc"
        ));
        let (csv, _) = deterministic_analysis(&deck, "ac", &["--probe", "v(out)"]);
        let values: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|r| r.split(',').nth(1).unwrap().parse().unwrap())
            .collect();
        assert_eq!(values, [0.5, 0.5], "{header}: {csv}");
    }
}

#[test]
fn control_wrdata_with_an_unused_data_table_keeps_the_deck_transient() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!(
            "{header}
{THERMAL_DIVIDER}
.param load=1
.if load
R3 ref2 0 1k
.endif
.data corners load
1
.enddata
.tran 1u 2u
.control
option temp=77
op
reset
run
wrdata values.dat v(out)
.endc"
        ));
        let run = |threads| {
            output(analysis_at_threads(&deck, "sim", &[], threads));
            check_divider_output(&deck, "values.dat", 0.5, 1)
        };
        assert_eq!(run("1"), run("4"));
    }
}

#[test]
fn control_explicit_tran_binds_device_guards_at_each_sweep_point() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        for (axis, guard, suffix) in [
            (".step param enabled list 0 1", "enabled", ""),
            (".temp 27 77", "temper > 50", ""),
            (
                ".data corners enabled\n0\n1\n.enddata",
                "enabled",
                " sweep data=corners",
            ),
        ] {
            let deck = Deck::new(&format!(
                "{header}
V1 in 0 1
R1 in out 1k
{axis}
.if {guard}
R2 out 0 1k
.endif
.control
tran 1u 2u{suffix}
.endc"
            ));
            let (csv, _) = deterministic_analysis(&deck, "sim", &["--probe", "v(out)"]);
            let values: Vec<f64> = csv
                .lines()
                .skip(1)
                .map(|row| row.rsplit_once(',').unwrap().1.parse().unwrap())
                .collect();
            assert_eq!(values, [1., 1., 0.5, 0.5], "{header} {axis}: {csv}");

            // The same axis can enable a deck window at the second point.
            // The run and explicit tran must both keep that coordinate.
            deck.write(
                "test.sp",
                &format!(
                    "{header}
V1 out 0 1
{axis}
.if {guard}
.tran 1u 3u
.endif
.control
run
reset
tran 1u 2u{suffix}
.endc"
                ),
            );
            let (csv, _) = deterministic_analysis(&deck, "sim", &["--probe", "v(out)"]);
            let times: Vec<f64> = csv
                .lines()
                .skip(1)
                .map(|row| row.rsplit(',').nth(1).unwrap().parse().unwrap())
                .collect();
            assert_eq!(
                times,
                [1e-6, 2e-6, 1e-6, 2e-6, 3e-6, 1e-6, 2e-6],
                "{header} {axis}: {csv}"
            );
        }
    }
}

#[test]
fn control_transient_resolves_the_deck_window_at_each_step() {
    for header in ["selected window", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!(
            "{header}
{THERMAL_DIVIDER}
.step param enabled list 0 1
.op
.if enabled
.tran 1u 2u
.endif
.control
option temp=77
run
wrdata hot.dat v(out)
reset
tran 1u 2u
wrdata nom.dat v(out)
.endc"
        ));
        let (csv, _) = deterministic_analysis(&deck, "sim", &["--probe", "v(out)"]);
        let samples: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|row| row.rsplit_once(',').unwrap().1.parse().unwrap())
            .collect();
        // Plot zero is the explicit command at enabled=0 and the deck run at
        // enabled=1. Only the latter point has a second transient.
        assert_eq!(samples, [0.5, 0.5, 0.4, 0.4, 0.5, 0.5], "{csv}");

        assert!(!deck.0.join("hot.dat").exists());
        assert!(!deck.0.join("nom.dat").exists());
        let run = |threads| {
            output(analysis_at_threads(&deck, "sim", &[], threads));
            [
                check_divider_output(&deck, "hot.dat", 0.4, 1),
                check_divider_output(&deck, "nom.dat", 0.5, 2),
            ]
        };
        assert_eq!(run("1"), run("4"));
    }
}

#[test]
fn control_repeated_runs_need_separate_curves_only_if_settings_change() {
    let deck = Deck::new("");
    let base = "V1 in 0 DC 1 AC 1\nR1 in out 1k\nR2 fb 0 1k\nVp out fb 0";
    let probe = &["--probe", "v(out)"][..];
    for (cmd, card, args) in [
        ("dc", ".dc V1 0 1 1", probe),
        ("ac", ".ac lin 3 1k 3k", probe),
        ("xf", ".ac lin 3 1k 3k", probe),
        ("xf", ".xf V(out) lin 3 1k 3k", &[]),
        ("stb", ".stb Vp lin 3 1k 3k", &[]),
        ("op", ".op", &[]),
    ] {
        for header in ["plain", MIXED_CONTROL_HEADER] {
            let src = format!("{header}\n{base}\n{card}");
            let run = |program: &str| {
                deck.write("test.sp", &format!("{src}\n.control\n{program}\n.endc"));
                deck.run(cmd, args)
            };
            let nominal = output(run("run"));
            for program in ["run\nreset\nrun", "option temp=77\nreset\nrun\nrun"] {
                assert_eq!(output(run(program)), nominal);
            }
            assert_eq!(
                output(run("option temp=77\nrun\nrun\nreset")),
                output(run("option temp=77\nrun")),
            );
            let changed = run("option temp=77\nrun\nreset\nrun");
            assert_eq!(changed.status.code(), Some(3), "{cmd} {card}: {changed:?}");
            assert!(
                String::from_utf8_lossy(&changed.stderr).contains("separate plots"),
                "{changed:?}"
            );
        }
    }
}

#[test]
fn control_quit_rejects_later_steps_cards_and_outputs_at_the_quit_site() {
    let deck = Deck::new("");
    for header in ["plain", MIXED_CONTROL_HEADER] {
        for later in [
            "run",
            "reset",
            "reset\nrun\nprint v(out)",
            "print v(out)",
            "save v(out)",
            "ac lin 3 1k 3k",
        ] {
            deck.write("test.sp", &format!("{header}\nV1 out 0 1\n.op\n.control\nop\nquit\n.endc\n.control\n{later}\n.endc"));
            let run = deck.run("op", &[]);
            assert_eq!(run.status.code(), Some(3), "{run:?}");
            let line = header.lines().count() + 5;
            assert!(
                String::from_utf8_lossy(&run.stderr).contains(&format!(
                    "test.sp:{line}: .control commands in another block after quit"
                )),
                "{run:?}"
            );
        }
    }
}

#[test]
fn control_reset_rejects_conditional_and_alternate_option_schedules() {
    let deck = Deck::new("");
    let commands = ".control\noption temp=77\nreset\ntran 1n 2n\n.endc";
    for src in [
        format!("guard\nV1 out 0 1\n.if 1\n{commands}\n.endif"),
        format!("{MIXED_CONTROL_HEADER}\nV1 out 0 1\n.param en=1\n.if en\n{commands}\n.endif"),
        format!("{MIXED_CONTROL_HEADER}\nV1 out 0 1\n.if temper < 50\n.control\nquit\n.endc\n.endif\n{commands}"),
        format!("{MIXED_CONTROL_HEADER}\nV1 out 0 1\n.step param en list 0 1\n.if en\n{commands}\n.endif"),
        format!("{MIXED_CONTROL_HEADER}\nV1 in 0 {{corner}}\nR1 in out 1k\n.step param corner list 1 2\n.if temper > 50\nR2 out 0 1k\n.endif\n.control\noption temp=77\ntran 1u 2u\nreset\ntran 1u 2u\n.endc"),
        format!("alternate\nV1 out 0 1\n{commands}\n.alter next\nV1 out 0 2"),
        format!("simulator lang=spectre\nparameters x=1\nif (x) {{ drive (out 0) vsource dc=7 }}\nelse {{ drive (out 0) vsource dc=2 }}\nsimulator lang=spice\n{commands}"),
        format!("simulator lang=spectre\nparameters x=1\ndrive (out 0) vsource dc=x\nchange alter param=x value=2\nsimulator lang=spice\n{commands}"),
    ] {
        deck.write("test.sp", &src);
        let run = deck.run("sim", &["--probe", "v(out)"]);
        assert_eq!(run.status.code(), Some(3), "{src}: {run:?}");
        assert!(String::from_utf8_lossy(&run.stderr).contains("reset after option in a conditional or alternate schedule requires zams DECK"), "{src}: {run:?}");
    }
}

#[test]
fn control_reset_rejects_temperature_guards_through_parameters() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        for params in [
            ".param hot={temper > 50}",
            ".param hot={t > 50}\n.param t=temper",
        ] {
            reject_temperature_reset(
                header,
                &format!(".step param corner list 1 2\n{params}\n.if hot\nR2 out 0 1k\n.endif"),
                "",
            );
        }
    }
}

fn reject_temperature_reset(header: &str, body: &str, included: &str) {
    let deck = Deck::new(&format!(
        "{header}
V1 in 0 {{corner}}
R1 in out 1k
{body}
.control
option temp=77
tran 1u 2u
reset
tran 1u 2u
.endc"
    ));
    deck.write("load.inc", included);
    let run = deck.run("sim", &["--probe", "v(out)"]);
    assert_eq!(
        run.status.code(),
        Some(3),
        "{header} {body} {included}: {run:?}"
    );
    assert!(run.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&run.stderr).contains(
            "reset after option in a conditional or alternate schedule requires zams DECK"
        ),
        "{header} {body} {included}: {run:?}"
    );
}

#[test]
fn control_reset_checks_guards_and_aliases_inside_selected_includes() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        reject_temperature_reset(
            header,
            ".param corner=1\n.if corner\n.include load.inc\n.endif",
            ".if temper > 50\nR2 out 0 1k\n.endif",
        );
        let body = ".step param corner list 1 2\n.if corner\n.include load.inc\n.endif";
        reject_temperature_reset(header, body, ".if temper > 50\nR2 out 0 1k\n.endif");
        reject_temperature_reset(
            header,
            &format!("{body}\n.if hot\nR2 out 0 1k\n.endif"),
            ".params hot={reading > 50} reading=temper",
        );
    }
}

#[test]
fn control_reset_checks_step_operands_and_native_temperature_aliases() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        reject_temperature_reset(
            header,
            ".param level=1
.step param en list 0 1
.if en
.include load.inc
.endif
.step param corner list {level}",
            ".param level=temper",
        );
        for step in [
            ".step param corner list {temper} 2",
            ".param reading=temp\n.step param corner 1 {reading} 1",
        ] {
            reject_temperature_reset(header, step, "");
        }
    }
    let header = "simulator lang=spectre\nanchor (ref 0) resistor r=1k\nparameters hot=temp>50\nsimulator lang=spice";
    reject_temperature_reset(
        header,
        ".step param corner list 1 2\n.if hot\nR2 out 0 1k\n.endif",
        "",
    );
    reject_temperature_reset(header, ".step param corner list {hot} 2", "");
}

#[test]
fn control_reset_rejects_a_temperature_override_on_a_temperature_list() {
    for header in ["plain", MIXED_CONTROL_HEADER] {
        let deck = Deck::new(&format!(
            "{header}
{THERMAL_DIVIDER} 77
.control
option temp=50
tran 1u 2u
reset
tran 1u 2u
.endc"
        ));
        let run = deck.run("sim", &["--probe", "v(out)"]);
        assert_eq!(run.status.code(), Some(3), "{header}: {run:?}");
        assert!(run.stdout.is_empty());
        let error = String::from_utf8_lossy(&run.stderr);
        assert!(
            error.contains("option temp with a .temp list requires zams DECK"),
            "{error}"
        );
    }
}

#[test]
fn control_reset_restores_gmin_and_reltol_on_sensitive_circuits() {
    let deck = Deck::new("");
    for (circuit, nominal, changed) in [
        // Reverse-biased junction leakage competes with the divider conductance.
        (
            "V1 in 0 1\nR1 in out 1g\nR2 out 0 1g\nD1 0 out diode\n.model diode d(is=1e-18)",
            "gmin=1p",
            "gmin=1n",
        ),
        // The adaptive RC integration steps depend on the relative tolerance.
        (
            "V1 in 0 PWL(0 0 1n 1)\nR1 in out 1k\nC1 out 0 1n",
            "reltol=1e-7",
            "reltol=1m",
        ),
    ] {
        for header in ["plain", MIXED_CONTROL_HEADER] {
            let measure = |program: &str| {
                deck.write(
                    "test.sp",
                    &format!("{header}\n{circuit}\n.options {nominal}\n.control\n{program}\n.endc"),
                );
                let (_, log) = deterministic_analysis(&deck, "sim", &["--probe", "v(out)"]);
                log.lines()
                    .filter_map(|line| line.strip_prefix("sample = ").map(str::to_owned))
                    .collect::<Vec<_>>()
            };
            let plot = "tran 1u 2u\nmeas tran sample find v(out) at=1u";
            let reference = measure(plot);
            let overridden = measure(&format!("option {changed}\n{plot}"));
            assert_eq!(reference.len(), 1);
            assert_eq!(overridden.len(), 1);
            assert_ne!(reference, overridden, "{header} {changed}");
            assert_eq!(
                measure(&format!("option {changed}\n{plot}\nreset\n{plot}")),
                [overridden, reference].concat(),
                "{header} {changed}",
            );
        }
    }
}

#[test]
fn control_reset_restores_the_deck_at_one_and_four_threads_1392() {
    let circuit = format!("reset\n{THERMAL_DIVIDER}");
    let deck = Deck::new(&circuit);
    let check = |cmd: &str, src: &str| {
        deck.write("test.sp", src);
        deterministic_analysis(&deck, cmd, &["--probe", "v(out)"]).1
    };
    for (setting, hot) in [("temp=77", 0.4), ("rshunt=1k", 1. / 3.)] {
        let src = format!(
            "{circuit}
.control
option {setting}
tran 1u 2u
meas tran hot find v(out) at=1u
reset
tran 1u 3u
meas tran nom find v(out) at=1u
.endc"
        );
        let log = check("sim", &src);
        assert!(log.contains(&format!("hot = {hot:.17e}")), "{log}");
        assert!(log.contains("nom = 5.00000000000000000e-1"), "{log}");
        let log = check("sim", &src.replace("\nreset\n", "\nquit\n"));
        assert!(log.contains("hot = ") && !log.contains("nom = "), "{log}");
        for (cmd, sweep, expr) in [
            ("dc", "dc V1 0 1 1", "v(out) at=1"),
            ("ac", "ac lin 3 500 1500", "vm(out) at=1k"),
        ] {
            for (card, first) in [("", "op"), (".op", "run")] {
                let src = format!(
                    "{circuit}
{card}
.control
option {setting}
{first}
.endc
.control
ReSeT
{sweep}
meas {cmd} nom find {expr}
.endc"
                );
                let log = check(cmd, &src);
                assert!(log.contains("nom = 5.00000000000000000e-1"), "{log}");
            }
            deck.write(
                "test.sp",
                &format!("{circuit}\n.{sweep}\n.control\noption {setting}\nrun\nreset\nrun\n.endc"),
            );
            let result = deck.run(cmd, &["--probe", "v(out)"]);
            assert_eq!(result.status.code(), Some(3), "{result:?}");
            assert!(String::from_utf8_lossy(&result.stderr).contains("separate plots"));
        }
    }
    let log = check(
        "sim",
        &format!(
            "{circuit}
.options rshunt=2k
.tran 1u 2u
.control
options temp=77 rshunt=1k gmin=1e-10 reltol=1m
run
meas tran hot find v(out) at=1u
reset
run
meas tran nom find v(out) at=1u
.endc"
        ),
    );
    assert!(log.contains("hot = 2.50000000000000000e-1"), "{log}");
    assert!(log.contains(&format!("nom = {:.17e}", 0.4)), "{log}");
}

#[test]
fn control_transients_share_their_alter_epoch() {
    let deck = Deck::new(
        "two plots per epoch
V1 x 0 1
.control
tran 100p 1n
tran 100p 2n
.endc
.alter change drive
V1 x 0 2
.end",
    );
    let json = output(deck.run("sim", &["--probe", "v(x)", "--json"]));
    let doc = json::parse(&json);
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 4, "{json}");
    for (i, run) in runs.iter().enumerate() {
        assert_eq!(run["tstop"].number(), [1e-9, 2e-9][i % 2]);
        assert_eq!(run["coordinates"]["alter"].number(), (i / 2) as f64);
    }
}

#[test]
fn control_blocks_bind_each_transient_and_its_own_measurements() {
    for circuit in [
        "two plots\nVdrive x 0 PWL(0 0 4n 4)\nRload x 0 2",
        "simulator lang=spectre\nload (x 0) resistor r=2\nsimulator lang=spice\nVdrive x 0 PWL(0 0 4n 4)",
    ] {
        for between in ["", ".endc\n.control"] {
            let d = Deck::new(&format!("{circuit}
.control
tran 100p 2n
meas tran sample find v(x)
+ at=1n
meas tran rate deriv v(x) when v(x)=1
{between}
tran 100p 4n
measure tran sample find v(x) when v(x)=3
meas tran rate deriv v(x) at=3n
meas tran area integ v(x)
meas tran mean avg v(x)
meas tran rms rms v(x)
.endc
.end"));
            let run = |threads| d.run("sim", &["--threads", threads, "--json"]);
            let a = run("1");
            let b = run("20");
            let log = String::from_utf8_lossy(&a.stderr).into_owned();
            assert_eq!(a.stderr, b.stderr);
            assert_eq!(output(a), serial_provenance(&output(b)));
            for (key, expected) in [
                ("sample", &[1., 3.][..]), ("rate", &[1e9, 1e9]), ("area", &[8e-9]),
                ("mean", &[2.]), ("rms", &[(16_f64 / 3.).sqrt()]),
            ] {
                let values: Vec<f64> = log.lines().filter_map(|s| s.strip_prefix(&format!("{key} = ")))
                    .map(|s| s.parse().unwrap()).collect();
                assert_eq!(values.len(), expected.len(), "{log}");
                for (&v, &want) in values.iter().zip(expected) {
                    close(v, want, want.abs() * 1e-9);
                }
            }
        }
    }
}

#[test]
fn scaled_counts_and_large_seeds_match_decimal_mc_bit_for_bit() {
    let d = Deck::new("mc scales\nV1 x 0 1\nR1 x 0 1k");
    let run = |threads, runs, seed, mean, sigma| {
        d.run(
            "mc",
            &[
                "--analysis",
                "dc",
                "--probe",
                "v(x)",
                "--source",
                "v1",
                "--threads",
                threads,
                "--runs",
                runs,
                "--seed",
                seed,
                "--mean",
                mean,
                "--sigma",
                sigma,
            ],
        )
    };
    let baseline = output(run("1", "32", "9007199254740993", "1", "0.001"));
    assert_eq!(baseline.lines().count(), 33);
    assert_eq!(
        baseline,
        output(run("20", "32", "9007199254740993", "1", "0.001"))
    );
    assert_eq!(
        baseline,
        output(run(
            ".02k",
            "32e-3K",
            "9007199254740.993k",
            "1000M",
            "1000u"
        ))
    );
    assert_ne!(
        baseline,
        output(run("1", "32", "9007199254740992", "1", "0.001"))
    );
    for bad in [
        "0.1m",
        "1e-999",
        "1.0010000000000000001k",
        "18446744073709551.616k",
    ] {
        let out = run("1", "2", bad, "1", "1m");
        assert!(!out.status.success() && out.stdout.is_empty(), "{bad}");
    }
}

#[test]
fn spectre_dc_list_binds_dot_measurements_to_the_current_corner() {
    let d = Deck::new(
        "simulator lang=spectre
parameters limit=2
drive (x 0) vsource dc=0 mag=1
load (x 0) resistor r=2
.DC Drive LIST 0 {limit} 0
.MeAsUrE dc back FIND I(Drive) WHEN v(x)={limit/2} fall=1
.meas dc slope DERIV I(Drive) AT={limit}
.meas dc area INTEG I(Drive)",
    );
    let run = d.run("dc", &["--probe", "v(x)"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    assert_eq!(output(run), "source_value,v(x)\n0,0\n2,2\n0,0\n");
    for (name, expected) in [("back", -0.5), ("slope", -0.5), ("area", -2.)] {
        assert!(log.contains(&format!("{name} = {expected:.17e}")), "{log}");
    }
}

#[test]
fn hierarchical_parasitics_reserve_late_sibling_globals_on_every_hop() {
    let d = Deck::new(
        "two nested taps
V1 in 0 1
Xtop in wrapper
Xlater in other
.subckt wrapper a
Xleaf a load
.ends
.subckt load b
Rload b 0 1k
.ends
.subckt other a
.global __ZAMS_PEX_PIN_0 __zams_pex_pin_1 __zams_pex_pin_1_
R1 a __zams_pex_pin_0 1k
R2 __zams_pex_pin_0 __zams_pex_pin_1 1k
R3 __zams_pex_pin_1 0 1k
.ends
.end",
    );
    d.write(
        "nested.spef",
        r#"*SPEF "IEEE 1481-1998"
*DIVIDER |
*DELIMITER :
*R_UNIT 1 KOHM
*NAME_MAP
*1 Xtop
*2 Xleaf
*3 Rload
*4 vdd
*5 vss
*DEFINE
*1 "wrapper"
*1|*2 "load"
*POWER_NETS
*4
*GROUND_NETS
*5
*D_NET in 0
*CONN
*I *1|*2:b I
*I *1|*2|*3:p I
*P in I
*RES
1 in *1|*2:b 1
2 *1|*2:b *1|*2|*3:p 2
*END"#,
    );
    d.write(
        "nested.dspf",
        "*|DIVIDER |
*|NET in 0
*|I (t1 Xtop|Xleaf b I 0 0 0)
*|I (t2 Xtop|Xleaf|Rload p I 0 0 0)
Rfirst in t1 1k
Rsecond t1 t2 2k",
    );
    let run = |path, threads| {
        output(d.run(
            "dc",
            &[
                "--probe",
                "i(v1)",
                "--parasitics",
                path,
                "--threads",
                threads,
            ],
        ))
    };
    let reference = run("nested.spef", "1");
    // The extracted 4 kOhm branch and the sibling's 3 kOhm branch stay separate.
    close(
        reference.lines().nth(1).unwrap().parse().unwrap(),
        -1. / 4000. - 1. / 3000.,
        1e-12,
    );
    for path in ["nested.spef", "nested.dspf"] {
        for threads in ["1", "20"] {
            assert_eq!(run(path, threads), reference);
        }
    }
}

#[cfg(unix)]
#[test]
fn hierarchical_parasitics_mos_pairs_do_not_extend_the_terminal_list() {
    let d = Deck::new("");
    compile_mock_mos(&d.0.join("mos.osdi"));
    let deck = "nested MOS
pre_osdi mos.osdi
.model nm mos4
Vdd rail 0 1.5
Vg gate 0 1
Xtop rail gate load
.subckt load d g
Xleaf (d, g) cell
.ends
.subckt cell d g
.param unit=1u
M1 (d, g, 0, 0) nm w=10u l=1u rd=0
.ends
.end";
    let wire = "*|NET rail 0\n*|I (tap Xtop.Xleaf.M1 d I 0 0 0)\nRwire rail tap 1k";
    d.write("mos.dspf", wire);
    let run = |threads| {
        d.run(
            "dc",
            &[
                "--probe",
                "i(vdd)",
                "--parasitics",
                "mos.dspf",
                "--threads",
                threads,
            ],
        )
    };
    d.write("test.sp", deck);
    let reference = output(run("1"));
    let current: f64 = reference.lines().nth(1).unwrap().parse().unwrap();
    assert!((-0.0015..-0.001).contains(&current));
    // A model called W is also a legal parameter name.
    let collision = deck.replace("nm", "w").replace("w=10u", "w 10u");
    for card in [
        collision.clone(),
        collision.replace("(d, g, 0, 0)", "d g 0 0"),
    ] {
        d.write("test.sp", &card);
        assert_eq!(output(run("20")), reference);
    }
    for pairs in [
        "w 10u l 1u rd 0",
        "w 10u l=unit rd=0",
        "w=10u l unit rd=0",
        "w 5u + 5u l unit rd 0",
    ] {
        d.write("test.sp", &deck.replace("w=10u l=1u rd=0", pairs));
        for threads in ["1", "20"] {
            assert_eq!(output(run(threads)), reference);
        }
        d.write("mos.dspf", &wire.replace("M1 d", "M1 5"));
        let bad = run("20");
        assert!(!bad.status.success() && bad.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&bad.stderr).contains("unknown extraction pin xtop.xleaf.m1:5")
        );
        d.write("mos.dspf", wire);
    }
}

#[test]
fn dotted_source_and_node_bind_per_library_instance_and_alter_case() {
    let deck = Deck::new(
        "nested sweep
.lib 'cells.lib' typ
X.1 0 wrap
X.2 0 wrap
.dc X.1.X.3.V.S list 0 1 2
.meas dc lowest min i(x.1.x.3.v.s)
.alter swap source
.dc x%2e2.x%2e3.v%2es list 3 2 1",
    );
    deck.write(
        "cells.lib",
        ".lib unused
.include missing.inc
.endl unused
.lib typ
.subckt cell ref
V.s a.b ref 4
R1 a.b ref 1k
.ends
.subckt wrap ref
X.3 ref cell
.ends
.endl typ",
    );
    for threads in ["1", "20"] {
        let run = deck.run("dc", &["--threads", threads, "--probe", "I(X.1.X.3.V.S)"]);
        let log = String::from_utf8_lossy(&run.stderr);
        assert_eq!(log.matches("lowest = ").count(), 2, "{log}");
        assert_eq!(output(run),
            "alter,source_value,i(x.1.x.3.v.s)\n0,0,0\n0,1,-0.001\n0,2,-0.002\n1,3,-0.004\n1,2,-0.004\n1,1,-0.004\n");
        assert_eq!(
            output(deck.run("dc", &["--threads", threads, "--probe", "v(x.2.x.3.a.b)"])),
            "alter,source_value,v(x.2.x.3.a.b)\n0,0,4\n0,1,4\n0,2,4\n1,3,3\n1,2,2\n1,1,1\n"
        );
    }
}

#[test]
fn spectre_dotted_current_and_voltage_keep_separate_namespaces() {
    let deck = Deck::new(
        "simulator lang=spectre
subckt cell (ref)
drive.s (drive.s ref) vsource type=sine ampl=1 freq=1k mag=1
load (drive.s ref) resistor r=1k
ends cell
stage.1 (0) cell
simulator lang=spice
.tran 10u 1m
.four 1k V(stage.1.drive.s) I(stage.1.drive.s)
.dc STAGE.1.DRIVE.S list 0 1 2",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "i(stage%2e1.drive%2es)"])),
        "source_value,i(stage%2e1.drive%2es)\n0,0\n1,-0.001\n2,-0.002\n"
    );
    assert_eq!(
        output(deck.run(
            "dc",
            &[
                "--probe",
                "V(STAGE.1.DRIVE.S)",
                "--source",
                "stage.1.drive.s",
                "--start",
                "1",
                "--stop",
                "2",
                "--step",
                "1"
            ]
        )),
        "source_value,v(stage.1.drive.s)\n1,1\n2,2\n"
    );
    for cmd in ["four", "fft"] {
        let csv = output(deck.run(cmd, &["--harmonics", "1"]));
        assert!(!csv.contains("v__"), "{csv}");
        for (kind, amplitude) in [("v", 1.), ("i", 0.001)] {
            let label = format!("\"{kind}(stage%2e1.drive%2es)\",1000,1,1000,");
            let value = csv
                .lines()
                .find_map(|line| line.strip_prefix(&label))
                .unwrap();
            close(
                value.split(',').next().unwrap().parse().unwrap(),
                amplitude,
                1e-6,
            );
        }
    }
}

#[test]
fn ambiguous_literal_paths_require_escaped_components() {
    let deck = Deck::new(
        "collision
.subckt cell p
Vs a p 1
R1 a p 1k
.ends
X1 0 cell
X.1 0 cell
Vtop x.1.a 0 2",
    );
    let bad = deck.run("dc", &["--probe", "v(x.1.a)"]);
    assert!(!bad.status.success() && bad.stdout.is_empty());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("ambiguous SPICE name"));
    for (name, value) in [("x%2e1.a", 1), ("x%2e1%2ea", 2)] {
        let probe = format!("v({name})");
        assert_eq!(
            output(deck.run("dc", &["--probe", &probe])),
            format!("{probe}\n{value}\n")
        );
    }
}

#[test]
fn relative_four_cards_resolve_dotted_descendants_in_each_library_case() {
    let deck = Deck::new(
        "nested Fourier
.lib cells.lib typ
X.1 0 wrap
.tran 10u 1m
.alter next
X.1 0 wrap scale=2",
    );
    deck.write(
        "cells.lib",
        ".lib typ
.subckt cell p gain=1
V.s a.b p sin(0 {gain} 1k)
R1 a.b p 1k
.ends
.subckt wrap p scale=1
X.2 p cell gain={scale}
.four 1k V(X.2.A.B,p) i(x.2.v.s)
.ends
.endl typ",
    );
    let run = |threads| output(deck.run("sim", &["--json", "--threads", threads]));
    assert_eq!(run("1"), serial_provenance(&run("20")));
    let csv = output(deck.run("four", &["--harmonics", "1"]));
    for (alter, gain) in [(0, 1.), (1, 2.)] {
        for (probe, expected) in [
            ("v(x%2e1.x%2e2.a%2eb,0)", gain),
            ("i(x%2e1.x%2e2.v%2es)", gain / 1000.),
        ] {
            let prefix = format!("{alter},\"{probe}\",1000,1,1000,");
            let row = csv
                .lines()
                .find_map(|s| s.strip_prefix(&prefix))
                .unwrap_or_else(|| panic!("{csv}"));
            close(
                row.split(',').next().unwrap().parse().unwrap(),
                expected,
                1e-6,
            );
        }
    }
}

#[test]
fn ic_release_precedes_the_first_print_and_measurement_interval() {
    // The floating capacitor holds 1 V across its terminals. The first
    // accepted step is 100 ps, well after the first print sample.
    let circuit = "clamp release
Ra a 0 1m
Rb b 0 1meg
C1 a b 1p
.ic v(a)=1
.tran 10n 40n 20p
.meas tran initial find v(b) at=0
.meas tran early find v(b) at=20p";
    let d = Deck::new(circuit);
    let run = d.run("sim", &["--probe", "v(b)"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    assert_eq!(run.status.code(), Some(5), "{log}");
    assert!(log.contains("measurement initial did not resolve"), "{log}");
    let csv = String::from_utf8(run.stdout).unwrap();
    let (t, v) = csv.lines().nth(1).unwrap().split_once(',').unwrap();
    close(t.parse().unwrap(), 20e-12, 1e-25);
    let total = 1e6 + 1e-3;
    let expected = -1e6 / total * f64::exp(-20e-12 / (total * 1e-12));
    close(v.parse().unwrap(), expected, 1e-8);
    let early = log
        .lines()
        .find_map(|s| s.strip_prefix("early = "))
        .unwrap();
    close(early.parse().unwrap(), expected, 1e-8);

    // The initial clamp is measurable when the output includes time zero.
    let full = Deck::new(&circuit.replace("40n 20p", "40n 0"));
    let run = full.run("sim", &["--probe", "v(b)"]);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    for (name, value) in [("initial", 0.), ("early", expected)] {
        let measured = log
            .lines()
            .find_map(|s| s.strip_prefix(&format!("{name} = ")))
            .unwrap();
        close(measured.parse().unwrap(), value, 1e-8);
    }

    // Omitting TSTART also retains the clamped initial bias.
    let initial = Deck::new(&circuit.replace("40n 20p", "40n"));
    let run = initial.run("sim", &["--probe", "v(b)"]);
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    let measured = log
        .lines()
        .find_map(|s| s.strip_prefix("initial = "))
        .unwrap();
    close(measured.parse().unwrap(), 0., 1e-8);
}

#[cfg(unix)]
#[test]
fn bsim4_wnflag_selects_sky130_bins_by_finger_and_preserves_device_geometry() {
    let d = Deck::new("");
    // Expose the mock's series resistance as NF so a lost or scaled finger
    // count changes the measured current. W already controls its channel.
    let mocks = Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    let source = fs::read_to_string(mocks.join("mock_mos4.c")).unwrap();
    d.write(
        "bsim.c",
        &source
            .replace("\"mos4\"", "\"bsim4_ecl\"")
            .replace("\"rd\"", "\"nf\"")
            .replace("\"stateful_mode\"", "\"type\""),
    );
    assert!(Command::new("cc")
        .current_dir(&d.0)
        .args(["-shared", "-fPIC", "-I"])
        .arg(mocks)
        .args(["bsim.c", "-lm", "-o", "bsim.osdi"])
        .status()
        .unwrap()
        .success());

    // SKY130 nfet_01v8 at L=150 nm. LEVEL follows the indexed bounds.
    d.write(
        "bins.inc",
        ".model nch.8 nmos lmin=150n lmax=180n wmin=7u wmax=100u level=54 delvto=.05
.model nch.26 nmos lmin=150n lmax=180n wmin=3u wmax=5u level=54 delvto=.1
.model nch.62 nmos lmin=150n lmax=180n wmin=1u wmax=1.26u level=54 delvto=.15
.model nch.71 nmos lmin=150n lmax=180n wmin=.84u wmax=1u level=54 delvto=.2",
    );
    let run = |four: &str, ten: &str, options: &str, threads: &str| {
        d.write(
            "test.sp",
            &format!(
                "multifinger
pre_osdi bsim.osdi
.include bins.inc
.step param bias list .8 .9 1 1.1
Vg g 0 {{bias}}
V4 d4 0 .2
V10 d10 0 .2
M4 d4 g 0 0 {four} l=.15 width=4 nf={{2+2}}
M10 d10 g 0 0 {ten} l=.15 w=9 nf=10
.options scale=1u {options}"
            ),
        );
        ["i(v4)", "i(v10)"]
            .map(|probe| output(d.run("dc", &["--probe", probe, "--threads", threads])))
    };
    let fingers = run("nch.62", "nch.71", "", "1");
    let total = run("nch.26", "nch.8", "", "1");
    assert_ne!(fingers[0], total[0]);
    assert_ne!(fingers[1], total[1]);
    for threads in ["1", "20"] {
        assert_eq!(run("nch", "nch", "", threads), fingers);
        assert_eq!(run("nch", "nch", "WNFLAG=0", threads), total);
        assert_eq!(
            run("nch wnflag={1+0}", "nch WNFLAG=1", "wnflag=0", threads),
            fingers
        );
        assert_eq!(
            run("nch wnflag=0", "nch wnflag=0", "wnflag={2-1}", threads),
            total
        );
    }
}

#[test]
fn wnflag_only_accepts_zero_or_one_even_without_a_bin_lookup() {
    for line in [
        ".options wnflag=2",
        ".option wnflag={1/2}",
        "M1 d g 0 0 n wnflag=-1",
    ] {
        let d = Deck::new(&format!(
            "invalid wnflag\n{line}\n.model n nmos level=54\nVd d 0 .2"
        ));
        let run = d.run("dc", &["--probe", "i(vd)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success()
                && err.contains("test.sp:2:")
                && err.contains("wnflag")
                && err.contains("0 or 1"),
            "{err}"
        );
    }
}

#[test]
fn level3_reverse_knee_matches_ngspice_and_scales_with_area() {
    for area in [1., 2.] {
        let deck = Deck::new(&format!(
            "reverse knee
V1 x 0 -0.5
D1 x 0 j area={area}
.model j d(level=3 js=1u ikr=4u)
.end"
        ));
        let csv = output(deck.run("dc", &["--probe", "i(v1)"]));
        let current = csv.lines().nth(1).unwrap().parse::<f64>().unwrap();
        // ngspice-47, TEMP=TNOM=27 C, 0.5 V reverse bias.
        close(current, area * 6.665638e-7, 1e-12);
    }
}

#[test]
fn level3_diode_rejects_active_fields_but_accepts_neutral_sky130_defaults() {
    let d = Deck::new("");
    let run = |params: &str, threads: &str| {
        d.write(
            "test.sp",
            &format!(
                "well diode
.param zero=0
.model well d(level=3 js=1p cj=2p tt=1n {params})
V1 a 0 .1
D1 a 0 well area=2 pj=3
.step temp list 27 50 75"
            ),
        );
        d.run("dc", &["--probe", "i(v1)", "--threads", threads])
    };
    let plain = run("", "1");
    let sweep_log = plain.stderr.clone();
    let baseline = output(plain);
    let neutral = "ikr='0/1e-12' tm1=0 tm2=0 ttt1=0 ttt2=0 trise=0
+ jt=0 jtsw=0 jtun=0 jtunsw=0 ntun=30 xtitun=3 keg=1 shrink=1 scalm=1u
+ wm=0 lm=0 wp=0 lp=0 xm={zero} xp=0 xoi=10000 xom=10000";
    for threads in ["1", "20"] {
        let result = run(neutral, threads);
        assert_eq!(result.stderr, sweep_log);
        assert_eq!(output(result), baseline);
        assert_eq!(output(run("wm=2u lm=0 lp=1u wp=0", threads)), baseline);
    }
    assert_eq!(output(run("IKR={1m+zero}", "1")), baseline);
    for params in ["jtun=1p", "jtunsw=1p"] {
        let active = output(run(params, "1"));
        assert_ne!(active, baseline, "{params}");
        assert_eq!(output(run(params, "20")), active);
    }
    for (key, params) in [
        ("ikr", "IKR={-1m+zero}"),
        ("tm1", "tm1=-1m"),
        ("tm2", "tm2=1u"),
        ("ttt1", "ttt1=1m"),
        ("ttt2", "ttt2=-1u"),
        ("trise", "trise=5"),
        ("jt", "jt=1p"),
        ("jtsw", "jtsw=1p"),
        ("wm", "lm=1u wm=2u xom=10000"),
        ("lp", "wp=2u lp=1u xoi=10000"),
        ("xm", "wm=0 lm=0 xm=10n"),
        ("xp", "xp=-10n wp=0 lp=0"),
    ] {
        let result = run(params, "1");
        let err = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success()
                && err.contains("test.sp:3:")
                && err.contains("unsupported Level-3 diode")
                && err.contains(&format!("{key}=")),
            "{params}: {err}"
        );
    }
}

#[cfg(unix)]
#[test]
fn scaled_mos_bins_include_the_last_edge_in_each_geometry_slice() {
    let d = Deck::new("");
    compile_mock_mos(&d.0.join("mos.osdi"));
    let src = "uneven bins
pre_osdi mos.osdi
.options scale=1u
Vd d 0 .2
Vg g 0 1
.model nch.1 mos4 lmin=0 lmax=1u wmin=0 wmax=2u delvto=0
.model nch.2 mos4 lmin=0 lmax=3u wmin=2u wmax=4u delvto=.1
M1 d g 0 0 nch rd=0 l=1 w=1
.dc Vg 1 1 1";
    let current = |text: &str| {
        d.write("test.sp", text);
        output(d.run("dc", &["--probe", "i(vd)"]))
    };
    let descending = src.replace("lmax=1u", "lmax=4u");
    let transposed = src
        .replace("lmax=1u wmin=0 wmax=2u", "lmax=2u wmin=0 wmax=1u")
        .replace(
            "lmin=0 lmax=3u wmin=2u wmax=4u",
            "lmin=2u lmax=4u wmin=0 wmax=3u",
        );
    for (family, dims, bin) in [
        (src, "l=1 w=1", "nch.1"),
        (src, "l=1 w=2", "nch.2"),
        (&descending, "l=3 w=2", "nch.2"),
        (&transposed, "l=1 w=1", "nch.1"),
    ] {
        let deck = family.replace("l=1 w=1", dims);
        assert_eq!(
            current(&deck),
            current(&deck.replace("nch rd", &format!("{bin} rd")))
        );
    }
    d.write("test.sp", &src.replace("l=1 w=1", "l=1.01 w=1"));
    let run = d.run("dc", &["--probe", "i(vd)"]);
    assert!(!run.status.success() && String::from_utf8_lossy(&run.stderr).contains("bin gap"));
}

#[test]
fn spectre_mos_bin_includes_lmax_before_a_gap() {
    let deck = Deck::new("");
    let src = "simulator lang=spectre
model nx mos1 {
1: type=n lmin=0.1u lmax=0.2u wmin=0.5u wmax=5u vto=0.3 kp=100u
2: type=n lmin=1u lmax=10u wmin=0.5u wmax=5u vto=0.5 kp=100u
}
Vd (d 0) vsource dc=1
Vg (g 0) vsource dc=0.8
M1 (d g 0 0) nx w=1u l=0.2u";
    deck.write("hole.scs", src);
    let csv = deterministic_dc(&deck, "hole.scs", "i(vd)");
    close(
        csv.lines().nth(1).unwrap().parse().unwrap(),
        -62.5e-6,
        2e-12,
    );
    deck.write("hole.scs", &src.replace("l=0.2u", "l=0.3u"));
    let gap = deck.run_netlist("hole.scs", "dc", &["--probe", "i(vd)"]);
    assert_eq!(gap.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&gap.stderr).contains("bin gap"));
}

#[test]
fn spectre_multiplication_on_a_continuation_keeps_the_next_card_separate() {
    let deck = Deck::new(
        r#"simulator lang=spectre
* standalone comment
parameters base=2
drive (x 0) vsource dc=base \
    * 3
load (x 0) resistor r=1k
op dc"#,
    );
    assert_eq!(output(deck.run("dc", &["--probe", "v(x)"])), "v(x)\n6\n");
}

fn first_ac_magnitude(deck: &Deck, probe: &str) -> f64 {
    let csv = output(deck.run("ac", &["--probe", probe]));
    let row = csv.lines().nth(1).unwrap();
    row.split(',').nth(3).unwrap().parse().unwrap()
}

#[test]
fn conditional_extrema_ac_gain_matches_dc_slope_at_zero() {
    for condition in [">=", ">"] {
        let deck = Deck::new(&format!(
            "smooth piecewise source
Vin in 0 0 AC 1
B1 0 out I=1m*(v(in){condition}0 ? max(0,v(in)) : min(0,v(in)))
R1 out 0 1k
.dc Vin -1 1 1
.ac lin 1 1k 1k"
        ));
        let probe = ["--probe", "v(out)"];
        let dc = output(deck.run("dc", &probe));
        assert_eq!(dc, "source_value,v(out)\n-1,-1\n0,0\n1,1\n");
        let ac = output(deck.run("ac", &probe));
        let gain = ac.lines().nth(1).unwrap().split(',').nth(1).unwrap();
        close(gain.parse().unwrap(), 1., 1e-12);
    }
}

#[test]
fn spectre_pwl_accepts_commas_and_spaced_expressions_with_and_without_mag() {
    let base = "simulator lang=spectre
parameters t=1n h=1
drive (x 0) vsource type=pwl wave=[0,0, t, (h + 1), 2 * t, -1]
load (x 0) resistor r=1k
run tran step=0.5n stop=2n
small ac start=1k stop=1k lin=1";
    for mag in ["", " mag=3"] {
        let d = Deck::new(&base.replace("-1]", &format!("-1]{mag}")));
        let probe = ["--probe", "v(x)"];
        let csv = output(d.run("sim", &probe));
        assert_eq!(csv.lines().count(), 5);
        for (line, expected) in csv.lines().skip(1).zip([1., 2., 0.5, -1.]) {
            close(
                line.split_once(',').unwrap().1.parse().unwrap(),
                expected,
                1e-12,
            );
        }
        if !mag.is_empty() {
            close(first_ac_magnitude(&d, "v(x)"), 3., 1e-12);
        }
    }
}

#[test]
fn mixed_spice_scale_matches_physical_mos1_dimensions_in_common_gate_gain() {
    let src = "simulator lang=spice
.options scale=1u
simulator lang=spectre
Vin (s 0) vsource dc=0 mag=1
Vg (g 0) vsource dc=1
Vdd (vdd 0) vsource dc=5
Rd (vdd d) resistor r=9.91k
model dev mos1 type=n vto=0.5 kp=200u lambda=0
M1 (d g s 0) dev w=10 l=1
run ac lin=2 start=7.5M stop=7.5M";
    let reference = src
        .replace(".options scale=1u", "")
        .replace("w=10 l=1", "w=10u l=1u");
    let gain = |text| first_ac_magnitude(&Deck::new(text), "v(d)");
    let actual = gain(src);
    close(actual, 9.91, 1e-5);
    close(actual, gain(&reference), 1e-12);
}

#[test]
fn tranmatch_inductive_startup_with_small_device_and_crystal_charges() {
    // Signed half-differences of sim terminal voltages at R +/- one sigma.
    // Allow 0.2% for the finite perturbation and different transient meshes.
    for (netlist, probe, expected) in [
        (
            "driver with bond wire to a 50 ohm termination and a diode level detector
.param r=agauss(50,1,1)
.model dm d(is=1e-14 cjo=0.2p rs=10)
v1 in 0 pulse(0 1.5 0.5n 0.2n 0.2n 5n 20n)
rs in pad {r}
cpad pad 0 1p
lb pad t 1n
rt t 0 50
d1 pad x dm
rx x 0 20k
.tran 5p 0.65n
.end",
            "v(pad)",
            -5.63009e-3_f64,
        ),
        (
            "quartz crystal between two resistors
.param r=agauss(1k,10,1)
v1 in 0 pulse(0 1 10n 1n 1n 1u 2u)
rs in a {r}
c0 a b 5p
lm a m 1m
cm m n 10f
rm n b 50
rl b 0 50
.tran 0.1n 20n
.end",
            "v(b)",
            59.3666e-6_f64,
        ),
        (
            "two BSIM4 inverters with a bond wire
.param r=agauss(50,1,1)
.model n nmos level=14 vth0=0.4 tnom=27
.model p pmos level=14 vth0=-0.4 tnom=27
vdd vdd 0 1.2
v1 in 0 pulse(0 1.2 0.5n 0.1n 0.1n 3n 6n)
m1 a in 0 0 n w=2u l=0.1u
m2 a in vdd vdd p w=4u l=0.1u
m3 b a 0 0 n w=20u l=0.1u
m4 b a vdd vdd p w=40u l=0.1u
lb b t 1n
rl t 0 {r}
cl t 0 1p
.tran 5p 1n
.end",
            "v(t)",
            5.97520e-3_f64,
        ),
        (
            "ECL stage with an emitter follower and a bond wire in the ground return
.param r=agauss(500,5,1)
.model q npn(is=1e-16 bf=100 cje=50f cjc=30f tf=5p rb=50 re=2 rc=20)
vee ee 0 -5
vb vbb 0 -1.3
v1 in 0 pulse(-1.7 -0.9 0.5n 0.1n 0.1n 3n 6n)
lg 0 g 1n
r1 g c1 300
r2 g c2 {r}
q1 c1 in e q
q2 c2 vbb e q
re e ee 1k
q3 g c2 o q
ro o ee 2k
co o 0 0.5p
.tran 5p 1n
.end",
            "v(o)",
            -1.62128e-3_f64,
        ),
    ] {
        let deck = Deck::new(netlist);
        let run =
            |workers| output(deck.run("tranmatch", &["--probe", probe, "--threads", workers]));
        let csv = run("1");
        assert_eq!(csv, run("4"));
        assert_eq!(csv, run("8"));
        let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
        let tol = expected.abs() * 0.002;
        close(row[3].parse().unwrap(), expected.abs(), tol);
        close(row[4].parse().unwrap(), expected, tol);
    }
}

#[test]
fn tranmatch_linear_ladder_resolves_crossings_between_print_times() {
    let deck = Deck::new(
        "package ladder
.param rx=agauss(20,.4,1)
V1 in 0 pulse(0 1 1n .1n .1n 100n 200n)
R1 in o {rx}
L1 o p 3n
C1 p 0 10p
L2 p q 3n
C2 q 0 10p
L3 q r 3n
C3 r 0 10p
R3 r 0 50
.option method=trbdf2
.tran .5n 14n
.end",
    );
    let run = |n| {
        output(deck.run(
            "tranmatch",
            &[
                "--probe",
                "v(p)",
                "--threshold",
                "0.7",
                "--occurrence",
                "3",
                "--threads",
                n,
            ],
        ))
    };
    let csv = run("1");
    assert_eq!(csv, run("4"));
    assert_eq!(csv, run("8"));
    let fields: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    // With a 2 ps step the crossings at 19.6, 20 and 20.4 ohms are
    // 2.98487, 2.99387 and 3.00311 ns. Half the outer span gives sigma.
    close(fields[1].parse().unwrap(), 2.99387e-9, 2e-12);
    close(fields[3].parse().unwrap(), 9.12e-12, 0.1e-12);

    let corner = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&deck.0)
        .args([
            "study",
            "corner",
            "--netlist",
            "test.sp",
            "--analysis",
            "tran",
            "--probe",
            "v(r)",
            "--threshold",
            "0.5",
            "--extract",
            "wcd",
            "--spec",
            "v(r) > 1.77n",
            "--threads",
            "1",
        ])
        .output()
        .unwrap();
    assert_eq!(corner.status.code(), Some(1), "{corner:?}");
    let doc = json::parse(std::str::from_utf8(&corner.stdout).unwrap());
    let result = &doc["results"].array()[0];
    assert_eq!(result["status"].string(), "FAIL");
    close(result["value"].number(), 1.6979e-9, 1e-12);
    assert_eq!(result["beta"].number(), 0.);
}

#[test]
fn issue_1514_bsim4_sram_releases_clamped_storage_nodes() {
    let deck = Deck::new("two 6T cells on one pair of bit lines, word line off
.model nch nmos level=54 vth0=0.42 dsub=0.1 lpe0=0 xj=0.1u nsd=2e20 pclm=0.6 pscbe2=1e-7 pdits=0.08 pditsd=0.23
+ cgbo=2.56e-11 cgdl=2.6e-10 cgsl=2.6e-10 ckappas=0.03 voffcv=0.02 jswgs=1e-10 cjs=1m cjsws=1e-10
.model pch pmos level=54 vth0=-0.42 dsub=0.1 lpe0=0 xj=0.1u nsd=2e20 pclm=0.6 pscbe2=1e-7 pdits=0.08 pditsd=0.23
+ cgbo=2.56e-11 cgdl=2.6e-10 cgsl=2.6e-10 ckappas=0.03 voffcv=0.02 jswgs=1e-10 cjs=1m cjsws=1e-10
Vdd vdd 0 1.8
Ml0 q0 b0 0 0 nch w=0.78u l=0.18u as=0.4p pd=2.6u ps=2.6u
Mr0 b0 q0 0 0 nch w=0.78u l=0.18u as=0.4p pd=2.6u ps=2.6u
Mu0 q0 b0 vdd vdd pch w=0.38u l=0.18u as=0.15p pd=1.6u ps=1.6u
Mv0 b0 q0 vdd vdd pch w=0.38u l=0.18u as=0.15p pd=1.6u ps=1.6u
Mx0 bl wl q0 0 nch w=0.43u l=0.18u as=0.2p pd=1.8u ps=1.8u
My0 blb wl b0 0 nch w=0.43u l=0.18u as=0.2p pd=1.8u ps=1.8u
Ml1 q1 b1 0 0 nch w=0.78u l=0.18u as=0.4p pd=2.6u ps=2.6u
Mr1 b1 q1 0 0 nch w=0.78u l=0.18u as=0.4p pd=2.6u ps=2.6u
Mu1 q1 b1 vdd vdd pch w=0.38u l=0.18u as=0.15p pd=1.6u ps=1.6u
Mv1 b1 q1 vdd vdd pch w=0.38u l=0.18u as=0.15p pd=1.6u ps=1.6u
Mx1 bl wl q1 0 nch w=0.43u l=0.18u as=0.2p pd=1.8u ps=1.8u
My1 blb wl b1 0 nch w=0.43u l=0.18u as=0.2p pd=1.8u ps=1.8u
.ic v(q1)=1.8 v(b1)=0
Vwl wl 0 0
Rbl bl vdd 10k
Rblb blb vdd 10k
.tran 10p 1n
.end");
    let csv = output(deck.run_exact("sim", &["--probe", "v(q1)"]));
    let (end, high) = csv.lines().last().unwrap().split_once(',').unwrap();
    close(end.parse().unwrap(), 1e-9, 1e-22);
    close(high.parse().unwrap(), 1.8, 1e-4);
}

#[test]
fn issue_1514_common_gate_switches_preserve_sampled_voltage() {
    let deck = Deck::new(
        "bottom-plate sampling switch pair
.model nch nmos level=54 vth0=.5
V1 p1 0 pulse(0 1.8 5n 1n 1n 48n 100n)
Vin in 0 1.0
Vcm cm 0 0.9
Mw1 in p1 a 0 nch w=2u l=0.18u
Mw2 b p1 cm 0 nch w=2u l=0.18u
Cs a b 0.5p
.tran 0.1n 100n 0 0.05n
.meas tran va find v(a) at=54n
.meas tran vb find v(b) at=54n
.end",
    );
    for method in ["be", "trbdf2"] {
        let out = deck.run_exact("sim", &["--method", method]);
        let measures = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{method}: {measures}");
        for (name, value) in [("va", 1.), ("vb", 0.9)] {
            let v = measures
                .lines()
                .find_map(|s| s.strip_prefix(&format!("{name} = ")))
                .unwrap();
            close(v.parse().unwrap(), value, 1e-6);
        }
    }
}

#[test]
fn tranmatch_linear_terminal_voltage_uses_adaptive_steps() {
    let deck = Deck::new(
        "series RLC
V1 in 0 pulse(0 1 1n .1n .1n 100n 200n)
R1 in o {agauss(2,.04,1)}
L1 o p 10n
C1 p 0 10p
.option method=trbdf2
.tran .5n 6n
.end",
    );
    let csv = output(deck.run_exact("tranmatch", &["--probe", "v(p)"]));
    let fields: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    // Reference from the same circuit with a maximum step of 2 ps.
    close(fields[1].parse().unwrap(), 1.605, 0.002);
    close(fields[3].parse().unwrap(), 0.00603, 0.00005);
}

#[test]
fn issue_1511_forced_choke_keeps_adaptive_voltage_and_sigma() {
    for load in [
        "V9 z 0 1\nR9 z y 1k\nD9 y 0 dm\n.model dm d is=1e-14",
        "E9 y 0 a 0 1\nR9 y 0 1k",
    ] {
        let deck = Deck::new(&format!(
            "Forced choke at two full periods
Iin 0 a SIN(0 1m 100meg)
L1 a 0 {{agauss(1u,10n,1)}}
{load}
.option method=trbdf2
.tran 0.5n 20n
.end"
        ));
        let csv = output(deck.run_exact("tranmatch", &["--probe", "v(a)"]));
        let fields: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
        let peak = 1e-6 * std::f64::consts::TAU * 100e6 * 1e-3;
        close(fields[1].parse().unwrap(), peak, 1e-4);
        close(fields[3].parse().unwrap(), 0.01 * peak, 1e-6);
    }
}

#[test]
fn tranmatch_forced_inductor_lands_on_decimal_stop() {
    for (step, stop) in [
        ("100p", "1u"),
        ("200p", "1u"),
        ("1n", "5u"),
        ("100p", "1.00005u"),
    ] {
        let deck = Deck::new(&format!(
            "Bias choke
Ibias 0 feed SIN(10m 1m 1meg)
L1 feed ret {{agauss(100u,1u,1)}}
R1 ret 0 2
.option method=trbdf2
.tran {step} {stop}
.end"
        ));
        let csv = output(deck.run(
            "tranmatch",
            &[
                "--probe",
                "v(feed)",
                "--threshold",
                "0.3",
                "--direction",
                "falling",
            ],
        ));
        let fields: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
        // V = 2 I + L dI/dt. At V = 0.3, dt/dL = -(dI/dt)/(dV/dt).
        close(fields[1].parse().unwrap(), 176.9962e-9, 1e-12);
        close(fields[3].parse().unwrap(), 0.78719e-9, 1e-12);
    }
}

#[test]
fn tranmatch_buffered_inductor_has_no_startup_crossing() {
    for step in ["1n", "100p"] {
        let deck = Deck::new(&format!(
            "Buffered current-driven inductor
Ibias 0 feed SIN(10m 1m 1meg)
L1 feed ret {{agauss(100u,1u,1)}}
R1 ret 0 2
Ebuf buf 0 feed 0 1
Rsense buf out 10
Csense out 0 1p
.option method=trbdf2
.tran {step} 1u
.end"
        ));
        // The driving voltage stays below 0.648 V even at peak L di/dt.
        let rising = |level| {
            deck.run(
                "tranmatch",
                &[
                    "--probe",
                    "v(out)",
                    "--threshold",
                    level,
                    "--direction",
                    "rising",
                ],
            )
        };
        let run = rising("1");
        assert!(!run.status.success() && run.stdout.is_empty(), "{run:?}");
        assert!(
            String::from_utf8_lossy(&run.stderr).contains("crossing not found"),
            "{run:?}"
        );
        // Over the first few ps the drive is nearly a step of 0.2*pi V
        // above 20 mV. Half-height occurs at RC ln(2), with dt/draw = -RC/100.
        let row = output(rising("0.3341592653589793"));
        let fields: Vec<_> = row.lines().nth(1).unwrap().split(',').collect();
        close(
            fields[1].parse().unwrap(),
            10e-12 * std::f64::consts::LN_2,
            1e-15,
        );
        close(fields[4].parse().unwrap(), -1e-13, 1e-16);
    }
}

fn trap_wave(deck: &Deck, probe: &str, threads: &str) -> (String, Vec<u8>) {
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&deck.0)
        .env("RAYON_NUM_THREADS", threads)
        .args([
            "sim",
            "test.sp",
            "--probe",
            probe,
            "--threads",
            threads,
            "--wave-grid",
            "accepted",
            "--wave-out",
            "run.zwf",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    let log = String::from_utf8(out.stderr).unwrap();
    (log, fs::read(deck.0.join("run.zwf")).unwrap())
}

#[test]
fn issue_2105_trap_resolves_abrupt_ideal_supply_currents() {
    let gated = "1 mS load, on while v(clk) > 0.5
Vdd vdd 0 1.8
Vclk clk 0 PULSE(0 1 1n 1n 1n 4n 10n)
B1 vdd 0 I=v(clk)>0.5 ? 1m*v(vdd) : 0
.tran 0.1n 20n
.meas tran q integ i(Vdd) from=0 to=20n
.end";
    let inverters = "two MOS1 inverters without capacitance
.model n nmos level=1 vto=0.5 kp=100u
.model p pmos level=1 vto=-0.5 kp=50u
Vdd vdd 0 3.3
V1 a 0 PULSE(0 3.3 1u 1n 1n 1u 3u)
MN1 b a 0 0 n w=1u l=1u
MP1 b a vdd vdd p w=2u l=1u
MN2 c b 0 0 n w=1u l=1u
MP2 c b vdd vdd p w=2u l=1u
.tran 10n 3u
.meas tran m find v(c) at=1.5u
.end";
    let ramp = "diode load on a supply ramp, and an unrelated NMOS stage
Vdd vdd 0 pwl(0 0 1n 3.3)
D1 vdd x dd
Rx x 0 10k
M1 d vdd 0 0 nm w=2u l=1u
Rd vdd d 10k
Cd d 0 1p
.model dd d(is=1e-14)
.model nm nmos(level=1 vto=0.6 kp=100u tox=10n)
.tran 1n 200n uic
.meas tran vx find v(x) at=150n
.end";
    // Two 5 ns pulses at -1.8 mA. The inverter settles at Vdd and the
    // ramp leaves the diode supplying a 10 kOhm load at its DC bias.
    for (src, probe, name, expected, tol) in [
        (gated, "i(vdd)", "q", -1.8e-11, 1e-17),
        (inverters, "v(c),i(vdd)", "m", 3.3, 1e-6),
        (ramp, "v(x),i(vdd)", "vx", 2.67895, 1e-5),
    ] {
        let deck = Deck::new(src);
        let run = |threads: &str| {
            let (log, wave) = trap_wave(&deck, probe, threads);
            let value = log
                .lines()
                .find_map(|s| s.strip_prefix(&format!("{name} = ")))
                .unwrap()
                .parse::<f64>()
                .unwrap();
            (value.to_bits(), wave)
        };
        let serial = run("1");
        assert_eq!(serial, run("4"));
        close(f64::from_bits(serial.0), expected, tol);
    }
}

#[test]
fn issue_2105_trap_isolates_both_edges_of_an_unloaded_comparator_inverter() {
    for scale in [1, 1000, 10_000_000] {
        let deck = Deck::new(&format!(
            "Comparator driving a capacitance-free MOS1 inverter
.model n nmos level=1 vto=0.5 kp=100u
.model p pmos level=1 vto=-0.5 kp=50u
Vdd vdd 0 3.3
Vin a 0 PULSE(0 3.3 1u 1n 1n 1u 3u)
B1 b 0 V=v(a)>1.65 ? 3.3 : 0
MN c b 0 0 n w={scale}u l=1u
MP c b vdd vdd p w={}u l=1u
.tran 10n 3u
.end",
            2 * scale
        ));
        let run = |threads| trap_wave(&deck, "v(c),i(vdd)", threads).1;
        let serial = run("1");
        assert!(serial == run("4"));
        let mut wave = zams_cli::zwf::Reader::open(std::io::Cursor::new(serial)).unwrap();
        let rows = wave.run_rows(0).unwrap();
        let times = wave.samples(0, rows.clone()).unwrap();
        let volts = wave.samples(1, rows).unwrap();
        let mut edges = 0;
        for (t, v) in times.windows(2).zip(volts.windows(2)) {
            if (v[1] - v[0]).abs() > 3. {
                let h = t[1] - t[0];
                if scale == 10_000_000 {
                    // The charge budget requires less than one ulp here.
                    // The 1e-21 s minimum step rounds to five at the first edge.
                    assert!(h <= 5. * (t[1] - t[1].next_down()), "{scale} {h}");
                } else {
                    // Both rail currents are near zero, but the chord draws
                    // 66 uA per unit width. Bound its area over a 10 ns step,
                    // including the Trap controller's acceptance margin.
                    assert!(
                        h * 66e-6 * f64::from(scale) <= 1.25 * 1e-12 * 10e-9,
                        "{scale} {h}"
                    );
                }
                edges += 1;
            }
        }
        assert_eq!(edges, 2);
    }
}

#[test]
fn buck_trap_turn_on_integrates_switch_charge_once() {
    let deck = Deck::new(
        "Buck converter
Vin in 0 12
Vgate gate 0 pulse(0 1 1u 10n 10n 2u 5u)
S1 in sw gate 0 contact
.model contact sw(ron=0.01 roff=1g vt=0.5)
Csw sw 0 100p
L1 sw out 10u
C1 out 0 10u
Rload out 0 10
.options method=trap
.tran 10n 1.006u
.meas tran q integ i(vin) from=1u to=1.006u
.meas tran before integ i(vin) from=1u to=1.005u
.meas tran spike min i(vin)
.end",
    );
    let run = deck.run(
        "sim",
        &[
            "--probe",
            "i(vin)",
            "--save-at",
            "1.005u",
            "--save-state",
            "edge",
        ],
    );
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{log}");
    let read = |name| {
        let prefix = format!("{name} = ");
        log.lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    // The 1 ps RC settles in the first ns. The inductor draws only
    // V*t^2/(2L) = 0.6 pC in that interval, on top of Csw*Vin.
    close(read("spike"), -1200., 1e-3);
    close(read("before"), 0., 1e-16);
    close(read("q"), -1.2006e-9, 1e-12);
    let resumed = deck.run("sim", &["--probe", "i(vin)", "--restart", "edge"]);
    assert!(resumed.status.success(), "{resumed:?}");
    let charge = log.lines().find(|line| line.starts_with("q = ")).unwrap();
    assert!(String::from_utf8_lossy(&resumed.stderr)
        .lines()
        .any(|line| line == charge));
}

#[test]
fn spef_bad_records_cannot_leave_a_partial_reduction() {
    let d = Deck::new("");
    for (record, expected) in [
        ("*DEFINE *8 \"wrapper\"", "undefined SPEF name *8"),
        (
            "*DEFINE *1 \"broken cell",
            "unterminated quoted SPEF metadata",
        ),
        ("*GROUND_NETS\n*1|*9", "undefined SPEF name *9"),
        ("*POWER_NETS *77", "undefined SPEF name *77"),
        ("*DIVIDER | /", "invalid SPEF divider"),
        ("*C_UNIT 1e999 FF", "invalid SPEF unit scale"),
        ("*D_NET dq NaN", "invalid parasitic RC value"),
        (
            "*D_NET dq 0\n*CONN\n*I *1||Xleaf:A I",
            "expected SPEF instance:pin",
        ),
        (
            "*D_NET dq 0\n*CONN\n*I *1:A Z",
            "expected SPEF pin direction",
        ),
        (
            "*D_NET dq 0\n*CONN\n*I *1:A I\n*I XIO:a B",
            "duplicate SPEF instance pin",
        ),
        ("*D_NET dq 0\n*I *1:A I", "outside SPEF *CONN"),
        ("*D_NET dq 0\n*RES\n1 dq tap 1garbage", "invalid SPEF value"),
        (
            "*D_NET dq 0\n*RES\n1 dq tap 1:2:inf",
            "invalid parasitic RC value",
        ),
        (
            "*D_NET dq 0\n*RES\n1 dq tap 1e-320",
            "invalid parasitic RC value",
        ),
        (
            "*D_NET dq 0\n*RES\n1 dq tap 2\n*INDUC",
            "unsupported SPEF record *INDUC",
        ),
        (
            "*D_NET dq 0\n*RES\n1 dq tap 2\n*END junk",
            "unexpected fields",
        ),
        ("*D_NET dq 0\n*RES\n1 dq tap 2", "missing *END"),
    ] {
        let src = format!("*SPEF \"IEEE 1481-1998\"\n*DIVIDER |\n*R_UNIT 1 OHM\n*NAME_MAP\n*1 XIO\n*PORTS\ndq B\n*D_NET other 0\n*RES\n1 other dq 30\n*END\n{record}");
        d.write("test.sp", &src);
        let result = d.run("rc", &["--reduce", "bad.dspf"]);
        let log = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success()
                && result.stdout.is_empty()
                && log.contains(expected)
                && log.contains(&format!("test.sp:{}:", src.lines().count()))
                && !log.contains("panicked"),
            "{record}: {log}"
        );
        assert!(!d.0.join("bad.dspf").exists());
    }
}

#[test]
fn tier3_library_labels_preserve_the_full_code_sweep_at_both_thread_counts() {
    let d = Deck::new("codes\n.lib corners.lib MOS_TT\nVcode code 0 0\n.dc Vcode 0 255 1\n.end");
    d.write(
        "corners.lib",
        ".lib slow\n.inc absent.inc\n.endl mos_tt\n\
         .lib 'mos_tt'\nEout out 0 code 0 0.5\n.ENDL 'old label' $ nominal\n",
    );
    let run = |threads| output(d.run("dc", &["--probe", "v(out)", "--threads", threads]));
    let serial = run("1");
    assert_eq!(serial, run("20"));
    let mut lines = serial.lines();
    assert!(lines.next().unwrap().ends_with(",v(out)"));
    for code in 0..256 {
        let expected = format!("{code},{}", f64::from(code) / 2.);
        assert_eq!(lines.next(), Some(expected.as_str()));
    }
    assert_eq!(lines.next(), None);
}

#[test]
fn deferred_lib_error_survives_disk_cache_replay_and_repair() {
    let deck = Deck::new("guard\n.param enabled=0\n.lib kit.lib TT\nV1 out 0 1");
    deck.write("kit.lib", ".lib tt\n.include mid.inc\n.endl");
    deck.write(
        "mid.inc",
        "* guard\r\n.if enabled\r\n\r\n.lib corners.lib Fast\r\n.endif",
    );
    deck.write("corners.lib", ".lib slow\n.param bias=1\n.endl");
    let cache = deck.0.join("cache");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .env("ZAMS_CACHE_DIR", &cache)
            .args(["dc", "--netlist", "test.sp", "--probe", "v(out)"])
            .output()
            .unwrap()
    };
    assert_eq!(output(run()), "v(out)\n1\n");
    let tree = fs::read_dir(cache.join("spice-cards"))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .find(|path| path.extension().is_some_and(|ext| ext == "tree"))
        .unwrap();
    let original = fs::read(&tree).unwrap();

    // Only the caller changes. The deferred card must still refer to mid.inc.
    deck.write(
        "test.sp",
        "guard\n.param enabled=1\n.lib kit.lib TT\nV1 out 0 1",
    );
    let diagnostic = || {
        let result = run();
        let err = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && result.stdout.is_empty(),
            "{result:?}"
        );
        assert!(
            err.contains("mid.inc:4: missing .lib section Fast in ") && err.contains("corners.lib"),
            "{err}"
        );
        result.stderr
    };
    let warm = diagnostic();
    fs::write(&tree, b"truncated").unwrap();
    assert_eq!(diagnostic(), warm);
    assert_eq!(fs::read(&tree).unwrap(), original);
    assert_eq!(diagnostic(), warm);
}

#[test]
fn library_corner_errors_identify_the_physical_card_before_solving() {
    let d = Deck::new("corner\n.lib 'cornerMOSlv.lib' \"mos_tt\" $ select\nV1 dq 0 1\n.end");
    for (library, diagnostic) in [
        (
            ".lib mos_tt\r\n.param r=1",
            ":1: unclosed .lib section mos_tt",
        ),
        (".lib mos_tt\n.endl tt\n.endl mos_tt", ":3: unmatched .endl"),
        (".lib mos_tt\n.endl ''", ":2: invalid .lib section"),
        (".lib mos_tt\n.endl tt extra", ":2: invalid .lib section"),
        (
            ".lib mos_tt\n.endl\n.lib MOS_TT $ duplicate\n.endl",
            ":3: duplicate .lib section",
        ),
        (
            ".lib mos_tt\n.inc \"unclosed $ file\n.endl",
            ":2: unterminated quoted file path",
        ),
        (".lib mos_tt\n.inc ''\n.endl", ":2: empty include path"),
    ] {
        d.write("cornerMOSlv.lib", library);
        let result = d.run("dc", &["--probe", "v(dq)"]);
        let log = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success()
                && result.stdout.is_empty()
                && log.contains(&format!("cornerMOSlv.lib{diagnostic}"))
                && !log.contains("panicked"),
            "{library}: {log}"
        );
    }
}

#[test]
fn library_corner_chain_stops_before_exhausting_the_stack() {
    let deck = Deck::new("depth\n.lib corners.lib c0\nV1 dq 0 1");
    // Different sections of one file form a deep, acyclic include chain.
    let mut library = String::new();
    for i in 0..150 {
        library.push_str(&format!(
            ".lib c{i}\n.lib corners.lib c{}\n.endl c{i}\n",
            i + 1
        ));
    }
    deck.write("corners.lib", &library);
    let run = deck.run("dc", &["--probe", "v(dq)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && run.stdout.is_empty()
            && err.contains("include depth")
            && err.contains("corners.lib")
            && !err.contains("panicked"),
        "{err}"
    );
}

#[test]
fn hierarchical_spef_never_chooses_between_duplicate_formals() {
    let deck = Deck::new(
        "two inputs
V1 dq 0 1
Xbank dq bank
.subckt bank bit
Xpad (bit, 0) receiver
.ends
.subckt receiver (din, DIN)
Rload din 0 1k
.ends",
    );
    deck.write(
        "link.spef",
        "*R_UNIT 1 OHM
*D_NET dq 0
*CONN
*I Xbank/Xpad:DIN I
*RES
1 dq Xbank/Xpad:din 10
*END",
    );
    let run = deck.run("dc", &["--probe", "i(v1)", "--parasitics", "link.spef"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && run.stdout.is_empty()
            && err.contains("test.sp:5: ambiguous extraction pin xbank.xpad:din")
            && !err.contains("panicked"),
        "{err}"
    );
}

#[cfg(unix)]
#[test]
fn osdi_display_keeps_json_and_csv_clean() {
    let d = Deck::new(
        "logging
pre_osdi mos.osdi
.model bin mos4
M1 d g 0 0 bin rd=0
Vd d 0 .2 ac 1
Vg g 0 1
Gamp out 0 fb 0 1
Rout out 0 1k
Cout out 0 1n
Rfb out fb 1k
.ac dec 40 1 1G
.tran 1n 2n",
    );
    let mocks = Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    let source = fs::read_to_string(mocks.join("mock_mos4.c")).unwrap();
    d.write(
        "logging.c",
        &source.replace(
            "static void configure(Model *m,OsdiInitInfo *out) {",
            r#"void (*osdi_log)(void *, char *, uint32_t);
               static void configure(Model *m,OsdiInitInfo *out) {
                   osdi_log(NULL, "setting up model\n", LOG_LVL_DISPLAY);"#,
        ),
    );
    assert!(Command::new("cc")
        .current_dir(&d.0)
        .args(["-shared", "-fPIC", "-I"])
        .arg(mocks)
        .args(["logging.c", "-lm", "-o", "mos.osdi"])
        .status()
        .unwrap()
        .success());
    let pss = ["--period", "2n", "--probe", "v(d)"];
    let pss_json = [&pss[..], &["--json"]].concat();
    let small_signal = [&pss_json[..], &["--frequency", "1k"]].concat();
    for (cmd, args, prefix) in [
        (
            "sim",
            &["--probe", "v(d)", "--json"][..],
            r#"{"schema":"zams.result/3","#,
        ),
        ("sim", &["--probe", "v(d)"], "time_s,v(d)\n"),
        ("dc", &["--probe", "v(d)"], "v(d)\n0.2\n"),
        ("op", &[][..], "instance,gm_S,"),
        ("pss", &pss, "time_s,v(d)\n"),
        ("pss", &pss_json, "{"),
        ("pac", &small_signal, "{"),
        ("pnoise", &small_signal, "{"),
        ("soa", &["--probe", "v(d)", "--limit", "2"], "{"),
        ("stb", &["--loops", "--json"], "{"),
    ] {
        let run = d.run(cmd, args);
        let stderr = String::from_utf8_lossy(&run.stderr).into_owned();
        let stdout = output(run);
        assert!(
            stdout.starts_with(prefix) && !stdout.contains("OSDI"),
            "{cmd}: {stdout}"
        );
        assert!(stderr.contains("OSDI: setting up model"), "{cmd}: {stderr}");
        if prefix == "{" {
            json::parse(&stdout);
        }
    }
}

#[test]
fn multiple_active_noise_cards_are_rejected() {
    let circuit = "V1 in 0 1 AC 1\nR1 in a 1k\nR2 a b 1k\nR3 b 0 1k";
    let first = ".noise V(a) V1 lin 1 1k 1k";
    let second = ".NOISE V(b) V1 lin 1 1k 1k";
    let d = Deck::new(&format!("noise\n{circuit}\n{first}\n{second}"));
    let reject = |location: &str| {
        let run = d.run("noise", &[]);
        assert!(!run.status.success() && run.stdout.is_empty());
        let error = String::from_utf8_lossy(&run.stderr);
        assert!(
            error.contains("multiple .noise") && error.contains(location),
            "{error}"
        );
    };
    reject("test.sp:7");
    d.write(
        "test.sp",
        &format!("noise\n{circuit}\n.if 1\n{first}\n.else\n{second}\n.endif"),
    );
    assert!(output(d.run("noise", &[])).starts_with("frequency_hz,output_psd"));

    let cell = format!("noise\n.subckt cell in\n{circuit}\n{first}\n.ends\nX1 a cell");
    d.write("test.sp", &format!("{cell}\nX2 b cell"));
    reject("test.sp:7");
    d.write(
        "test.sp",
        &format!("{cell}\n.subckt unused in\n{second}\n.ends"),
    );
    assert!(output(d.run("noise", &[])).starts_with("frequency_hz,output_psd"));
}

#[test]
fn nested_and_literal_dotted_instances_have_distinct_probes() {
    let d = Deck::new(
        "probe
.subckt cell p
R1 p m 1k
R2 m 0 1k
.ends
.subckt outer p
X2 p cell
.ends
X1.X2 b cell
X1 a outer
V1 a 0 2 ac 2
V2 b 0 4 ac 4
.tran 1n 2n
.ac lin 1 1k 1k",
    );
    for (probe, expected) in [("v(x1.x2.m)", 1.), ("v(x1%2ex2.m)", 2.)] {
        for cmd in ["dc", "sim", "ac"] {
            let csv = output(d.run(cmd, &["--probe", probe]));
            let mut rows = csv.lines();
            assert!(rows.next().unwrap().contains(probe));
            let value = rows
                .next()
                .unwrap()
                .split(',')
                .nth(usize::from(cmd != "dc"))
                .unwrap();
            close(value.parse().unwrap(), expected, 1e-12);
        }
    }
}

#[test]
fn spectre_capacitance_uses_parameter_even_with_same_named_spice_model() {
    let d = Deck::new(
        "simulator lang=spectre
parameters load=1u
V1 (in 0) vsource dc=0 mag=1
R1 (in out) resistor r=1k
C1 (out 0) capacitor c=load
simulator lang=spice
.model load C (cj=1)
.ac lin 1 1k 1k",
    );
    let csv = output(d.run("ac", &["--probe", "v(out)"]));
    let magnitude = csv.lines().nth(1).unwrap().split(',').nth(3).unwrap();
    close(
        magnitude.parse().unwrap(),
        1. / 1f64.hypot(std::f64::consts::TAU),
        1e-12,
    );
}

#[test]
fn spectre_nport_inherits_parallel_copies_per_instance() {
    let d = Deck::new(
        "simulator lang=spectre
subckt cell (p)
net (p 0) nport file=\"load.s1p\"
ends cell
drive (in 0) vsource dc=1 mag=1
series (in out) resistor r=25
refseries (in ref) resistor r=25
x (out) cell m=2
y (ref) cell",
    );
    d.write("load.s1p", "# Hz S RI R 50\n0 0 0\n");
    for (node, expected) in [("out", 0.5), ("ref", 2. / 3.)] {
        let probe = format!("v({node})");
        let dc = output(d.run("dc", &["--probe", &probe]));
        close(dc.lines().nth(1).unwrap().parse().unwrap(), expected, 1e-12);
    }
}

#[test]
fn mixed_pwl_file_steps_change_dc_only() {
    let d = Deck::new("");
    d.write("wave.txt", "0 1\n2n 3\n");
    for (name, pins, m, scale) in [("V1", "out 0", "", 1.), ("I1", "0 out", " m=3", 3.)] {
        d.write(
            "test.scs",
            &format!(
                "simulator lang=spice
{name} {pins} PWL FILE=wave.txt{m}
R1 out 0 1
.step {name} list 0 2
.tran 1n 2n"
            ),
        );
        let run = |cmd| d.run_netlist("test.scs", cmd, &["--probe", "v(out)"]);
        let dc = output(run("dc"))
            .lines()
            .skip(1)
            .map(|line| line.rsplit(',').next().unwrap().parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(dc, [0., 2. * scale]);
        let sim = run("sim");
        assert!(!sim.status.success() && sim.stdout.is_empty(), "{sim:?}");
        assert!(String::from_utf8_lossy(&sim.stderr).contains("cannot .step waveform"));
    }
}

#[test]
fn nested_step_lists_use_the_current_outer_parameter() {
    let deck = Deck::new(
        "nested sweep
.param rail=1
.step param rail list 2 4
.step param bias list {rail/2} {rail}
V1 out 0 {bias}",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "rail,bias,v(out)\n2,1,1\n2,2,2\n4,2,2\n4,4,4\n"
    );
}

#[test]
fn nested_step_lists_resolve_aliases_and_keep_repeated_entries() {
    let deck = Deck::new(
        "simulator lang=spice
.param half={rail/2}
.step param rail list 2 4
.step param bias list {half} {half}
.step param level list {rail+bias} {rail-bias}
V1 out 0 {level}",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)", "--threads", "2"])),
        "rail,bias,level,v(out)\n2,1,3,3\n2,1,1,1\n2,1,3,3\n2,1,1,1\n4,2,6,6\n4,2,2,2\n4,2,6,6\n4,2,2,2\n"
    );
}

#[test]
fn attached_params_marker_binds_subckt_defaults_and_call_overrides() {
    for header in ["divider", "simulator lang=spice", "divider\n.if 1\n.endif"] {
        let deck = Deck::new(&format!(
            "{header}
.param ratio=1
.subckt div p n PaRaMs:ratio=3
R1 p n {{ratio*1k}}
R2 n 0 1k
.ends
Vin in 0 12
X1 in a div
X2 in b div params:ratio=5"
        ));
        assert_eq!(output(deck.run("dc", &["--probe", "v(a)"])), "v(a)\n3\n");
        assert_eq!(output(deck.run("dc", &["--probe", "v(b)"])), "v(b)\n2\n");
    }
}

#[test]
fn multiplied_current_switch_uses_per_copy_control_and_parallel_contacts() {
    let circuit = "parallel switches
.subckt cell out
Ictrl 0 sense {drive}
Vsense sense 0 0
Wgate out 0 Vsense gate OFF
.model gate CSW(it=1m ih=.2m ron=10 roff=1meg)
.ends
X1 out cell m=2
Iload 0 out 1m
.step param drive list .75m 1.15m 1.3m";
    for header in ["parallel switches", "simulator lang=spice"] {
        let deck = Deck::new(&circuit.replace("parallel switches", header));
        let csv = output(deck.run("dc", &["--probe", "v(out)"]));
        let voltages: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().1.parse().unwrap())
            .collect();
        assert_eq!(voltages.len(), 3);
        for (v, expected) in voltages.into_iter().zip([500., 500., 0.005]) {
            close(v, expected, 1e-9);
        }
    }
}

#[test]
fn spectre_scalar_ac_counts_active_subcircuit_instances() {
    let single = "simulator lang=spectre
subckt cell (in)
parameters testfreq=1
check ac freq=testfreq
ends cell
drive (in 0) vsource mag=1
x1 (in) cell testfreq=1k";
    let deck = Deck::new(single);
    let csv = output(deck.run("ac", &["--probe", "v(in)"]));
    assert!(csv.lines().nth(1).unwrap().starts_with("1000,"), "{csv}");
    deck.write("test.sp", &format!("{single}\nx2 (in) cell testfreq=10k"));
    let run = deck.run("ac", &["--probe", "v(in)"]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success() && err.contains("multiple instances of the ac analysis"),
        "{run:?}"
    );
}

#[cfg(unix)]
#[test]
fn cold_warm_binned_osdi_outputs_match_at_one_and_twenty_threads() {
    let d = Deck::new(
        "binned sweep
pre_osdi mos.osdi
.lib kit.lib tt
.step param width list 1u 2u 3u
Vd d 0 .2
Vg g 0 1
M1 d g 0 0 nch rd=0 l=1u w={width}
.tran 1n 3n",
    );
    compile_mock_mos(&d.0.join("mos.osdi"));
    d.write("kit.lib", ".lib tt\n.include models.inc\n.endl");
    d.write("models.inc", ".model nch.1 mos4 lmin=0 lmax=2u wmin=0 wmax=2u\n+ delvto=.05\n.model nch.2 mos4(lmin=0 lmax=2u\n+ wmin=2u wmax=4u delvto=.125)");
    for command in ["sim", "dc"] {
        let mut baseline = None;
        for threads in ["1", "20"] {
            let cache = d.0.join(format!("cache-{command}-{threads}"));
            for _ in 0..2 {
                let actual = output(
                    Command::new(env!("CARGO_BIN_EXE_zams"))
                        .current_dir(&d.0)
                        .env("ZAMS_CACHE_DIR", &cache)
                        .args([
                            command,
                            "--netlist",
                            "test.sp",
                            "--probe",
                            "i(vd)",
                            "--threads",
                            threads,
                        ])
                        .output()
                        .unwrap(),
                );
                assert!(actual.lines().count() >= 4);
                assert_eq!(&actual, baseline.get_or_insert_with(|| actual.clone()));
                assert!(cache.join("spice-cards").read_dir().unwrap().any(|e| e
                    .unwrap()
                    .path()
                    .extension()
                    .is_some_and(|x| x == "tree")));
            }
        }
    }
}

#[test]
fn mismatch_accepts_only_unchanged_auxiliary_laws() {
    let fixed = "fixed auxiliary devices
.param bias=agauss(0.4,0.01,1)
V1 in 0 {bias}
B1 buf 0 V=2*v(in)
Etable out 0 TABLE {v(buf)} = (0,0) (1,2) (2,4) interp=pchip
Vsense ctrl 0 0
W1 out 0 Vsense contact
.model contact CSW(ron=1 roff=1meg it=.5)
Iwave out 0 PWL FILE=wave.txt AC 1 45";
    let deck = Deck::new(fixed);
    deck.write("wave.txt", "0 0\n1 1\n");
    let run = |n| deck.run("dcmatch", &["--probe", "v(out)", "--threads", n]);
    let csv = output(run("1"));
    assert_eq!(csv, output(run("20")));
    let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    // The first PCHIP interval has y(x) = 4x² - 2x³, x = 2*bias.
    close(row[1].parse().unwrap(), 1.536, 1e-12);
    close(row[4].parse().unwrap(), 0.0512, 1e-12);
    for (from, to, line) in [
        ("2*v(in)", "bias*v(in)", 4),
        ("(1,2)", "(1,{bias})", 5),
        ("ron=1 ", "ron={bias} ", 7),
        ("AC 1", "AC {bias}", 9),
    ] {
        deck.write("test.sp", &fixed.replace(from, to));
        let failed = run("20");
        assert!(!failed.status.success() && failed.stdout.is_empty());
        let err = String::from_utf8_lossy(&failed.stderr);
        assert!(
            err.contains("auxiliary device") && err.contains(&format!("test.sp:{line}")),
            "{err}"
        );
    }
}

#[test]
fn oscillator_loaders_select_the_single_transient_data_row() {
    let reference =
        include_str!("../analysis/leeson_rlc.sp").replace(".tran", "Vctrl ctrl 0 1\n.tran");
    let swept = reference.replace(
        ".tran 200p 400n",
        ".dc data=other
.data other dt
300p
400p
.enddata
.tran {dt} 400n sweep data=timing
.data timing dt
200p
.enddata",
    );
    let deck = Deck::new(&reference);
    let shoot = |n| {
        deck.run(
            "pss",
            &["--autonomous", "--probe", "v(tank)", "--threads", n],
        )
    };
    let noise = || {
        deck.run(
            "pnoise",
            &["--autonomous", "--probe", "v(tank)", "--frequency", "10k"],
        )
    };
    let tune = || {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args([
                "study",
                "pss",
                "--corner",
                "TT=test.sp",
                "--probe",
                "v(tank)",
                "--vctrl",
                "1,2",
            ])
            .output()
            .unwrap()
    };
    let expected = [output(shoot("1")), output(noise()), output(tune())];
    deck.write("test.sp", &swept);
    assert_eq!(
        [output(shoot("20")), output(noise()), output(tune())],
        expected
    );
    deck.write(
        "test.sp",
        &swept.replace("200p\n.enddata", "200p\n100p\n.enddata"),
    );
    for run in [shoot("1"), noise(), tune()] {
        assert!(!run.status.success());
        assert!(String::from_utf8_lossy(&run.stderr).contains("single deck point"));
    }
}

#[test]
fn verified_branch_names_follow_lexical_expansion() {
    let deck = Deck::new(
        "lexical expansion
X1 a b outer
.subckt outer a b
X2 a leaf
X3 b shared
.subckt leaf p
Vs p 0 2
.ends
.ends
.subckt shared p
Vs p 0 3
.ends
R1 a 0 1k
R2 b 0 1k
.tran 1u 2u",
    );
    let args = ["--probe", "i(x1.x2.vs),i(x1.x3.vs)"];
    let csv = output(deck.run("sim", &args));
    assert!(csv.starts_with("time_s,i(x1.x2.vs),i(x1.x3.vs)\n"));
    if Command::new("ngspice").arg("--version").output().is_ok() {
        assert_eq!(
            output(deck.run("sim", &[args[0], args[1], "--verify-ngspice"])),
            csv
        );
    }
}

#[test]
fn verified_ic_release_solves_the_first_positive_print_time() {
    if Command::new("ngspice").arg("--version").output().is_err() {
        return;
    }
    for times in ["1u 2u", "2u 3u 1u"] {
        let deck = Deck::new(&format!(
            "clamped RC\nR1 out 0 1k\nC1 out 0 1n\n.ic v(out)=1\n.tran {times}"
        ));
        let plain = output(deck.run("sim", &["--probe", "v(out)"]));
        assert_eq!(
            output(deck.run("sim", &["--probe", "v(out)", "--verify-ngspice"])),
            plain
        );
    }
}

#[test]
fn issue_1504_iq_rotates_the_carrier_once_and_preserves_its_offset() {
    let run = |source: &str| {
        let deck = Deck::new(&format!(
            "Nonlinear IQ load
{source}
R1 in out 1k
C1 out 0 10p
B1 out 0 I=0.1m*v(out)+0.05m*v(out)*v(out)
.hb 10meg 9"
        ));
        let run = |threads| {
            output(deck.run(
                "hb",
                &[
                    "--envelope",
                    "--dtau",
                    "1u",
                    "--iq",
                    "1,0;0.5,0.5;0.5,0.5",
                    "--probe",
                    "v(out)",
                    "-o",
                    "iq.json",
                    "--threads",
                    threads,
                ],
            ));
            serial_provenance(&fs::read_to_string(deck.0.join("iq.json")).unwrap())
        };
        let text = run("1");
        assert_eq!(text, run("4"));
        let report = json::sweep_table(&text);
        let rows = report["rows"].array();
        let last = rows.as_chunks::<10>().0.last().unwrap();
        (last[0].at(6), last[1].at(8), last[1].at(9))
    };
    let (dc, peak, phase) = run("V1 in 0 SIN(0 0.1 10meg)");
    close(peak, 0.05592, 1e-5);
    for source in [
        "V1 in 0 SIN(0 0.1 10meg 0 0 30)",
        // The Norton equivalent has a distinct OP bias and scaled SIN offset.
        "V1 in 0 -0.02\nI1 0 out DC 0.2m SIN(0.01m 0.05m 10meg 0 0 30) m=2",
    ] {
        let (bias, amplitude, angle) = run(source);
        close(bias, dc, 1e-10);
        close(amplitude, peak, 1e-10);
        close(angle, phase + 30., 1e-7);
    }
}

#[test]
fn iq_turn_off_preserves_zero_and_the_next_carrier() {
    let deck = Deck::new(
        "IQ turn-off
Vdrive src 0 SIN(0 1 1meg)
R1 src out 1k
R2 out 0 2k
D1 nonlinear 0 1e-14 0.026
R3 nonlinear 0 1k
.hb 1meg 1",
    );
    let run = |workers| {
        output(deck.run(
            "rf",
            &[
                "--engine",
                "envlp",
                "--dtau",
                "2u",
                "--iq",
                "0,1;-0,0;0,0;0,-1",
                "--probe",
                "v(out)",
                "--threads",
                workers,
            ],
        ))
    };
    let csv = run("1");
    assert_eq!(csv, run("20"));
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 8);
    for (row, expected) in rows
        .iter()
        .skip(1)
        .step_by(2)
        .zip([2. / 3., 0., 0., -2. / 3.])
    {
        close(
            row.split(',').nth(6).unwrap().parse().unwrap(),
            expected,
            1e-12,
        );
    }
    assert_eq!(
        rows[2]
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
            .to_bits(),
        (-0.0f64).to_bits()
    );
}

#[test]
fn analysis_source_selection_binds_literal_dots_and_percent() {
    let deck = Deck::new(
        "literal components
.subckt cell p
V.in% p 0 SIN(0 1 1k) AC 1
Rload p 0 1k
.ends
X.a out cell
.ac lin 2 1 10
.noise v(out) X.a.V.in% lin 2 1 10
.hb 1k 1",
    );
    for cmd in ["ac", "noise", "pz"] {
        let run = |source, workers| {
            output(deck.run(
                cmd,
                &[
                    "--probe",
                    "v(out)",
                    "--source",
                    source,
                    "--threads",
                    workers,
                ],
            ))
        };
        assert_eq!(run("X.a.V.in%", "1"), run("x%2ea.v%2ein%25", "20"));
    }
    let xf = output(deck.run("xf", &["--probe", "v(out)"]));
    assert!(xf.contains("x.a.v.in%"), "{xf}");
    let hb = output(deck.run("hb", &["--probe", "i(X.a.V%2ein%25)"]));
    assert!(hb.contains("i(x.a.v%2ein%25)"), "{hb}");
    let pxf = output(deck.run(
        "hb",
        &["--probe", "v(out)", "--pxf", "10", "--source", "X.a.V.in%"],
    ));
    assert!(pxf.contains("x.a.v.in%"), "{pxf}");
}

#[test]
fn ambiguous_source_labels_keep_distinct_escaped_paths() {
    let deck = Deck::new(
        "two literal paths
.subckt inner p
V.s p 0 AC 1
.ends
.subckt outer p
X.b p inner
.ends
X.a o outer
X.a.X.b q inner
.ac lin 1 1 1",
    );
    let bad = deck.run("ac", &["--source", "x.a.x.b.v.s", "--probe", "v(o)"]);
    assert!(!bad.status.success() && bad.stdout.is_empty());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("ambiguous SPICE name"));
    let xf = output(deck.run("xf", &["--probe", "v(o)"]));
    assert!(xf.contains("x%2ea.x%2eb.v%2es"), "{xf}");
    assert!(xf.contains("x%2ea%2ex%2eb.v%2es"), "{xf}");
}

#[test]
fn issue_1959_compat_reports_active_periodic_refusals_at_the_card() {
    let deck = Deck::new("");
    let check = |mode: &str, body: &str, problem: Option<(&str, &str)>| {
        deck.write(
            "test.sp",
            &format!(
                "periodic\nV1 in 0 SIN(0 1 1meg) AC 1\nR1 in a 50\n\
            {body}\nR2 b 0 50\n.tran 10n 1u\n.end"
            ),
        );
        let mut args = vec!["compat", "test.sp", "--analysis", mode];
        if mode == "hb" {
            args.extend(["--fund", "1meg", "--harmonics", "5"]);
        } else {
            args.extend(["--period", "1u"]);
            if mode != "pss" {
                args.extend(["--start", "10k"]);
            }
        }
        let exit = if problem.is_some() { 3 } else { 0 };
        let report = String::from_utf8(super::deterministic_cli(&deck.0, &args, exit)).unwrap();
        if let Some((card, reason)) = problem {
            assert!(report.contains(&format!("unsupported {card}")), "{report}");
            assert!(report.contains(reason), "{report}");
            assert!(
                report.contains("1 unsupported, 0 silent ignores"),
                "{report}"
            );
        }
    };
    for mode in ["pss", "pac", "pnoise"] {
        check(
            mode,
            "R3 a b 50\n.trannoise fmax=100meg",
            Some((".trannoise", "trannoise_fmax")),
        );
    }
    check(
        "pss",
        "R3 a b 50\n.if 0\n.trannoise fmax=100meg\n.endif",
        None,
    );
    let line = "O1 a 0 b 0 lt\n.model lt ltra r=0 l=250n c=100p len=0.5";
    check("pss", line, Some(("O1", "TLINE_UNSUPPORTED element=o1")));
    check("pss", &line.replace("r=0", "r=2"), None);
    check("hb", line, None);
    check(
        "hb",
        "R3 a b 50\nB1 0 b I=1m*exp(-time/1u)",
        Some(("B1", "time-invariant")),
    );
    check(
        "hb",
        "R3 a b 50\nB1 0 b I=1m*v(a)\n.if 0\nB2 0 b I=time\n.endif",
        None,
    );
}

#[test]
fn issue_1951_sens_spef_keeps_only_live_branches_with_their_segment_numbers() {
    let deck = Deck::new("wire\nVin in 0 6 AC 1\nRload out 0 2k\n.sens v(out)\n.end");
    // The short bypasses R2 and C1. The second net mirrors C2 as C1
    // and reuses index 2 for a different grounded capacitor.
    deck.write(
        "wire.spef",
        "*SPEF \"IEEE 1481-1998\"\n*C_UNIT 1 PF\n*R_UNIT 1 OHM
*D_NET in 2
*CONN
*P in I
*P out O
*CAP
1 in tap 1
2 in out 1
*RES
1 in tap 0
2 in tap 123
3 tap out 1000
*END
*D_NET out 3
*CAP
1 out in 1
2 out 2
*END",
    );
    let args = ["sens", "test.sp", "--parasitics", "wire.spef"];
    let csv = String::from_utf8(super::deterministic_cli(&deck.0, &args, 0)).unwrap();
    assert_eq!(csv.lines().count(), 6, "{csv}");
    for (name, value, derivative) in [
        ("r_spef_1_3", 1000., -6. * 2000. / 9e6),
        ("c_spef_1_2", 1e-12, 0.),
        ("c_spef_2_2", 2e-12, 0.),
    ] {
        let row = csv
            .lines()
            .find(|r| r.starts_with(&format!("\"{name}\",")))
            .unwrap();
        let mut fields = row.split(',').skip(1);
        assert_eq!(fields.next().unwrap().parse::<f64>().unwrap(), value);
        close(fields.next().unwrap().parse().unwrap(), derivative, 1e-15);
    }
}

#[test]
fn issue_1951_noise_and_hb_sens_extracted_rows_match_centered_differences() {
    // These single-ended probes have no embedded CSV separators.
    fn row<'a>(csv: &'a str, parameter: &str) -> std::collections::BTreeMap<&'a str, &'a str> {
        let mut lines = csv.lines();
        let header = lines.next().unwrap();
        let mut matches =
            lines.filter(|line| line.split(',').any(|v| v.trim_matches('"') == parameter));
        let line = matches
            .next()
            .unwrap_or_else(|| panic!("missing {parameter}: {csv}"));
        assert!(matches.next().is_none(), "duplicate {parameter}: {csv}");
        header.split(',').zip(line.split(',')).collect()
    }
    let host = "wire
Vin in 0 sin(0.4 0.2 1meg) ac 1
Rs in a 1k
Rload out 0 2k
D1 out 0 dm
.model dm d is=1e-14\n";
    let deck = Deck::new(host);
    deck.write(
        "wire.dspf",
        "*|DSPF 1.3\n*|NET a 1p\nRw1 a out 5000\nCw1 out 0 1p",
    );
    deck.write(
        "wire.spef",
        "*SPEF \"IEEE 1481-1998\"\n*C_UNIT 1 PF\n*R_UNIT 1 OHM\n\
        *D_NET a 1\n*CAP\n1 out 1\n*RES\n1 a out 5000\n*END",
    );
    for (cmd, flags, nominal, quantities) in [
        (
            "noise",
            &[
                "--sens", "--probe", "v(out)", "--source", "Vin", "--start", "1meg",
            ][..],
            "nominal",
            &[("output_psd", "d_output_psd")][..],
        ),
        (
            "hb",
            &["--fund", "1meg", "--harmonics", "5", "--sens", "v(out)"],
            "value",
            &[
                ("output_real", "derivative_real"),
                ("output_imag", "derivative_imag"),
            ],
        ),
    ] {
        let extracted = |file| {
            let args = [&[cmd, "test.sp", "--parasitics", file][..], flags].concat();
            String::from_utf8(super::deterministic_cli(&deck.0, &args, 0)).unwrap()
        };
        let dspf = extracted("wire.dspf");
        let spef = extracted("wire.spef");
        for (name, segment, value) in [("rw1", "r_spef_1_1", 5000.), ("cw1", "c_spef_1_1", 1e-12)] {
            let step = value * 1e-4;
            let sample = |x| {
                let (r, c) = if name == "rw1" {
                    (x, 1e-12)
                } else {
                    (5000., x)
                };
                deck.write(
                    "inline.sp",
                    &format!("{host}Rw1 a out {r:e}\nCw1 out 0 {c:e}"),
                );
                output(deck.run_netlist("inline.sp", cmd, flags))
            };
            let (lo, hi) = (sample(value - step), sample(value + step));
            let (lo, hi) = (row(&lo, name), row(&hi, name));
            for actual in [row(&dspf, name), row(&spef, segment)] {
                assert_eq!(actual[nominal].parse::<f64>().unwrap(), value);
                for &(output, derivative) in quantities {
                    let delta =
                        hi[output].parse::<f64>().unwrap() - lo[output].parse::<f64>().unwrap();
                    let fd = delta / (2. * step);
                    close(actual[derivative].parse().unwrap(), fd, fd.abs() * 1e-6);
                }
            }
        }
    }
}

#[test]
fn bug_487_sens_reports_dspf_rwire_and_cwire_once_with_inline_derivatives() {
    let deck = Deck::new("wire");
    deck.write(
        "wire.dspf",
        "\u{feff}*|DSPF 1.0\n.subckt extracted in out\n*|NET out 0\n\
         Cwire out VSS 1n\nRwire in out 1k\n* Instance Section\nRload out 0 2k\n\
         *|GROUND_NET VSS\n.ends",
    );
    for sweep in ["DC", "AC LIN 2 1k 100k"] {
        let host = format!("wire\nV1 in 0 DC 1 AC 1\nRload out 0 2k\n.sens V(out) {sweep}\n");
        deck.write("test.sp", &host);
        deck.write(
            "inline.sp",
            &format!("{host}Rwire in out 1k\nCwire out 0 1n"),
        );
        let actual = output(deck.run("sens", &["--parasitics", "wire.dspf"]));
        let expected = output(deck.run_netlist("inline.sp", "sens", &[]));
        assert!(
            actual.contains("\"rwire\"") && actual.contains("\"cwire\""),
            "{actual}"
        );
        assert_eq!(actual, expected);
    }
}

#[test]
fn sens_dspf_preserves_bound_internal_nodes_and_omits_ideal_ties() {
    let deck =
        Deck::new("wire\nV1 in 0 1\nX1 in load\n.subckt load a\nR1 a mid 1k\nR2 mid 0 1k\n.ends");
    deck.write("wire.dspf", "*|NET X1.mid 0\n*|I (tap X1.R2 p I 0 0 0)\nRwire X1.mid link 1k\nR__zams_short_0 link tap 0\nCopen tap 0 0\nCwire X1.mid 0 1p");
    let args = ["--probe", "i(v1)", "--parasitics", "wire.dspf"];
    let table = output(deck.run("sens", &args));
    let rows: Vec<_> = table.lines().skip(1).collect();
    assert_eq!(rows.len(), 5, "{table}");
    for (name, expected) in [
        ("v1.dc", -1. / 3000.),
        ("x1.r1", 1. / 9e6),
        ("x1.r2", 1. / 9e6),
        ("rwire", 1. / 9e6),
        ("cwire", 0.),
    ] {
        let row = rows
            .iter()
            .find(|row| row.starts_with(&format!("\"{name}\",")))
            .unwrap();
        close(
            row.rsplit(',').next().unwrap().parse().unwrap(),
            expected,
            1e-15,
        );
    }
}

#[test]
fn sens_dspf_capacitor_alone_can_load_a_nested_voltage() {
    let deck = Deck::new(
        "wire\nV1 in 0 DC 1 AC 1\nX1 in load\n.subckt load a\nR1 a mid 1k\nR2 mid 0 1k\n.ends",
    );
    deck.write("wire.dspf", "Cwire X1.mid 0 1n");
    let csv = output(deck.run(
        "sens",
        &[
            "--probe",
            "i(v1)",
            "--start",
            "1k",
            "--parasitics",
            "wire.dspf",
        ],
    ));
    let row = csv.lines().find(|row| row.contains("\"cwire\"")).unwrap();
    // dI/dC = -jw / (2 + jwRC)^2 for the equal-resistance divider.
    let w = std::f64::consts::TAU * 1e3;
    let x = w * 1e-6;
    let mut fields = row.split(',').skip(3);
    close(
        fields.next().unwrap().parse().unwrap(),
        -4. * x * w / (4. + x * x).powi(2),
        1e-10,
    );
    close(
        fields.next().unwrap().parse().unwrap(),
        (x * x - 4.) * w / (4. + x * x).powi(2),
        1e-10,
    );
}

#[test]
fn sens_dspf_comments_keep_labels_aligned_with_finite_branches() {
    let host = "comments\nV1 in 0 DC 1 AC 1\nRload out 0 2k\n.sens V(out) AC LIN 2 1k 100k\n";
    let deck = Deck::new(host);
    deck.write(
        "wire.dspf",
        "Copen out 0 0\n\
         Rfirst\\$1/* label */ in a 250 /* ignored\n\
         Cfake a 0 1n\n\
         */ R__zams_short_0 a b 0$ideal tie\n\
         Cwire out /* return */ 0 1n\n\
         Rsecond b out 750",
    );
    deck.write(
        "inline.sp",
        &format!("{host}Rfirst$1 in a 250\nRsecond b out 750\nCwire out 0 1n\nVtie a b 0"),
    );
    let actual = output(deck.run("sens", &["--parasitics", "wire.dspf"]));
    let expected = output(deck.run_netlist("inline.sp", "sens", &[]));
    let without_tie: Vec<_> = expected
        .lines()
        .filter(|row| !row.contains("vtie"))
        .collect();
    assert_eq!(actual.lines().collect::<Vec<_>>(), without_tie);
}

#[test]
fn sens_dspf_short_alone_binds_internal_node() {
    let deck = Deck::new(
        "short\nV1 in 0 1\nX1 in load\n.subckt load a\nR1 a mid 1k\nR2 mid 0 1k\n.ends\n.sens I(V1) DC",
    );
    deck.write("wire.dspf", "R__zams_short_0 X1.mid 0 0 $ bypass R2");
    let csv = output(deck.run("sens", &["--parasitics", "wire.dspf"]));
    assert_eq!(csv.lines().count(), 4, "{csv}");
    for (name, derivative) in [("v1.dc", -1e-3), ("x1.r1", 1e-6), ("x1.r2", 0.)] {
        let row = csv
            .lines()
            .find(|row| row.starts_with(&format!("\"{name}\",")))
            .unwrap();
        close(
            row.rsplit(',').next().unwrap().parse().unwrap(),
            derivative,
            1e-15,
        );
    }
}

#[test]
fn sens_dspf_disambiguates_only_top_level_collisions() {
    let deck = Deck::new("collisions");
    deck.write("wire.dspf", "r1 in tap 1k\nC1 out 0 1n\nR2 tap out 500");
    for selection in ["R1 out 0 2k", ".if 1\nR1 out 0 2k\n.endif"] {
        let host = format!(
            "collisions\nV1 in 0 DC 1 AC 1\n{selection}\nc1 tap 0 2n\nR1__dspf out 0 4k\n\
             X1 out load\n.subckt load p\nR2 p 0 3k\n.ends\n.sens V(out) AC LIN 2 1k 100k\n"
        );
        deck.write("test.sp", &host);
        deck.write(
            "inline.sp",
            &format!("{host}R1__dspf_2 in tap 1k\nR2 tap out 500\nC1__dspf out 0 1n"),
        );
        assert_eq!(
            output(deck.run("sens", &["--parasitics", "wire.dspf"])),
            output(deck.run_netlist("inline.sp", "sens", &[]))
        );
    }
}

#[test]
fn sens_dspf_short_resolves_literal_dot_and_late_ground() {
    let deck = Deck::new("literal\nV1 in 0 1\nR1 in tap.mid 1k\nR2 tap.mid 0 1k\n.sens I(V1) DC");
    deck.write(
        "wire.dspf",
        "R__zams_short_0 tap.mid VSS 0\nCopen in 0 0\n*|GROUND_NET VSS",
    );
    let csv = output(deck.run("sens", &["--parasitics", "wire.dspf"]));
    assert!(csv.contains("\"v1.dc\",1,-0.001\n"), "{csv}");
}

#[test]
fn sens_dspf_preserves_host_and_extracted_spectre_labels() {
    let deck = Deck::new(
        "simulator lang=spectre\nV1 (in 0) vsource dc=1\nR1 (out 0) resistor r=2k\nC1 (out 0) capacitor c=1n",
    );
    deck.write("wire.dspf", "R1 in out 1k\nC1 out 0 2n\nCwire in 0 1p");
    let csv = output(deck.run("sens", &["--parasitics", "wire.dspf", "--probe", "v(out)"]));
    for label in ["r1", "c1", "r1__dspf", "c1__dspf", "cwire"] {
        assert_eq!(csv.matches(&format!("\"{label}\",")).count(), 1, "{csv}");
    }
}

#[test]
fn dspf_line_comments_cannot_start_block_comments() {
    let deck = Deck::new("comments\nV1 in 0 1\nRload out 0 1k");
    for text in [
        "* ignored /*\nRwire in out 1k",
        "Rwire in out 1k // ignored /*",
        "Rwire in out 1k//ignored",
        "*|NET out 0 // ignored /*\nRwire in out 1k",
    ] {
        deck.write("wire.dspf", text);
        let csv = output(deck.run("dc", &["--parasitics", "wire.dspf", "--probe", "v(out)"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-12);
    }
}

#[test]
fn sens_dspf_flat_dotted_port_stays_separate_from_internal_voltage() {
    let deck = Deck::new(
        "flat port\nV1 in 0 1\nRload X1.mid 0 1k\nX1 in load\n\
         .subckt load a\nR1 a mid 1k\nR2 mid 0 2k\n.ends\n.sens I(V1) DC",
    );
    for internal in ["", "*|NET X1/mid 0\nRinner X1/mid 0 1k"] {
        deck.write(
            "wire.dspf",
            &format!("*|DIVIDER /\n*|NET X1.mid 0\n*|P (X1.mid O)\nRflat in X1.mid 1k\n{internal}"),
        );
        let csv = output(deck.run("sens", &["--parasitics", "wire.dspf"]));
        let derivative = |name: &str| {
            csv.lines()
                .find(|row| row.starts_with(&format!("\"{name}\",")))
                .unwrap()
                .rsplit(',')
                .next()
                .unwrap()
                .parse()
                .unwrap()
        };
        close(derivative("rflat"), 1. / 4e6, 1e-15);
        if !internal.is_empty() {
            close(derivative("rinner"), 4. / 25e6, 1e-15);
        }
    }
}

#[test]
fn dspf_double_slashes_in_net_and_pin_names_survive_reduction() {
    let deck = Deck::new("");
    deck.write(
        "wire.dspf",
        "*|NET out//bus 0 // ignore /*\n*|P (out//bus O)\n\
         *|I(tap//1 X1//Rload p)// ignore /*\nRwire out//bus tap//1 1k// ignore",
    );
    let reduced = reduce_extraction(&deck, "wire.dspf", "out.dspf", "1");
    assert!(reduced.contains("*|NET out//bus 0"), "{reduced}");
    assert!(reduced.contains("*|I (tap//1 x1//rload p)"), "{reduced}");
}

#[test]
fn sens_dspf_preserves_literal_dot_in_instance_path() {
    let deck = Deck::new(
        "literal\nV1 in 0 1\nX1.a in load\n.subckt load a\nR1 a mid 1k\nR2 mid 0 1k\n.ends\n.sens I(V1) DC",
    );
    deck.write(
        "wire.dspf",
        "*|DIVIDER /\n*|NET X1.a/mid 0\nRwire X1.a/mid 0 1k",
    );
    let csv = output(deck.run("sens", &["--parasitics", "wire.dspf"]));
    let row = csv
        .lines()
        .find(|row| row.starts_with("\"rwire\","))
        .unwrap();
    // Rwire shunts R2 at x1%2ea.mid.
    close(
        row.rsplit(',').next().unwrap().parse().unwrap(),
        1. / 9e6,
        1e-15,
    );
}

#[test]
fn dspf_ground_self_short_adds_no_branch() {
    let deck = Deck::new("ground\nV1 in 0 1\nRload out 0 1k");
    let wire = "Rwire in out 1k\n*|GROUND_NET VSS";
    for analysis in ["dc", "sens"] {
        let args = ["--parasitics", "wire.dspf", "--probe", "v(out)"];
        deck.write("wire.dspf", wire);
        let expected = output(deck.run(analysis, &args));
        deck.write("wire.dspf", &format!("{wire}\nR__zams_short_0 VSS 0 0"));
        assert_eq!(output(deck.run(analysis, &args)), expected);
    }
}

#[cfg(unix)]
#[test]
fn pdk_inspect_binds_lifecycle_evidence_to_the_loaded_image() {
    let deck = Deck::new("");
    let lib = deck.0.join("mos.osdi");
    compile_mock_mos(&lib);
    let digest = zams_osdi::OsdiLibrary::file_sha256(&lib).unwrap();
    let sidecar = lib.with_added_extension("lifecycle");
    let inspect = || {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["pdk", "inspect", "--osdi"])
            .arg(&lib)
            .output()
            .unwrap()
    };
    assert!(output(inspect()).contains("lifecycle unknown"));
    let clean = zams_osdi::Lifecycle::scan(b"module m; analog I(p)<+V(p); endmodule");
    std::fs::write(&sidecar, clean.receipt(&digest)).unwrap();
    assert!(output(inspect()).contains("lifecycle free"));
    std::fs::write(&sidecar, clean.receipt("wrong")).unwrap();
    assert!(!inspect().status.success());
    let hooks = zams_osdi::Lifecycle::scan(b"@(final_step)");
    std::fs::write(sidecar, hooks.receipt(&digest)).unwrap();
    let rejected = inspect();
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("final_step"));
}

fn run_spice(deck: &Deck, flags: &[&str]) -> Output {
    let (mode, options) = match flags {
        ["compat" | "-b", ..] => flags.split_at(1),
        _ => flags.split_at(0),
    };
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&deck.0)
        .args(mode)
        .arg("test.sp")
        .args(options)
        .output()
        .unwrap()
}

fn batch_report(deck: &Deck, flags: &[&str]) -> json::Json {
    let mut args = flags.to_vec();
    args.push("--json");
    json::parse(&output(run_spice(deck, &args)))
}

#[test]
fn issue_907_compact_conditional_cards_select_the_first_true_arm() {
    for (corner, expected) in [(1, "3"), (2, "1.5"), (3, "2")] {
        let deck = Deck::new(&format!(
            "compact guards
.param corner={corner}
V1 in 0 6
R9 out 0 1k
.IF(corner == 1)
R1 in out 1k
.ElseIf(corner==2)
R1 in out 3k
.else
R1 in out 2k
.endif
.op
.end"
        ));
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(out)"])),
            format!("v(out)\n{expected}\n")
        );
        let report = batch_report(&deck, &[]);
        let row = &report["runs"].array()[0]["table"]["rows"].array()[0];
        assert_eq!(row.at(1), expected.parse::<f64>().unwrap());
        output(run_spice(&deck, &["compat"]));
    }
}

#[test]
fn issue_908_data_columns_require_declared_or_free_parameters() {
    for analysis in [".dc data=d", ".tran 1n 1n sweep data=d"] {
        for col in ["rlod", "r1", "v1", "local"] {
            let deck = Deck::new(&format!(
                "table typo
.param rload=1k
V1 in 0 6
R1 in out {{rload}}
R2 out 0 1k
.subckt cell p local=2
R3 p 0 {{local}}
.ends
{analysis}
.data d rload {col}
1k 1
3k 2
.enddata"
            ));
            let run = run_spice(&deck, &["--json"]);
            assert_input_error(&run);
            let log = String::from_utf8_lossy(&run.stderr);
            assert!(
                log.contains("test.sp:10:") && log.contains(".data") && log.contains(col),
                "{log}"
            );
        }
    }
    for declaration in ["", ".param rload=1k"] {
        let deck = Deck::new(&format!(
            "rows\n{declaration}\nV1 in 0 6\nR1 in out {{rload}}\nR2 out 0 1k\n.dc data=d\n.data d RLOAD\n1k\n3k\n.enddata"
        ));
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(out)"])),
            "d,rload,v(out)\n0,1000,3\n1,3000,1.5\n"
        );
    }
}

#[test]
fn scalar_temp_replaces_each_data_row_and_its_label() {
    for (analysis, card) in [
        ("dc", ".dc V1 1 1 1"),
        ("ac", ".ac lin 1 1k 1k"),
        ("sim", ".tran 1n 2n"),
    ] {
        let src = format!(
            "corner table
.param r=1k
V1 in 0 1 AC 1
R1 in out 1k
R2 out 0 {{r}} tc1=0.01
.data corners r TEMP
1k 40
2k 50
.enddata
{card} sweep data=corners
.end"
        );
        let deck = Deck::new(&src);
        let run = |temp| deck.run(analysis, &["--probe", "v(out)", "--temp", temp]);
        let hot = output(run("125"));
        let control = Deck::new(&src.replace("1k 40", "1k 125").replace("2k 50", "2k 125"));
        assert_eq!(
            hot,
            output(control.run(analysis, &["--probe", "v(out)"])),
            "{analysis}"
        );
        if analysis == "dc" {
            let first = hot.lines().nth(1).unwrap().rsplit(',').next().unwrap();
            close(first.parse().unwrap(), 1.98 / 2.98, 1e-12);
        }
        let conflict = run("125,150");
        assert_eq!(conflict.status.code(), Some(3));
        assert!(String::from_utf8_lossy(&conflict.stderr).contains("duplicate sweep axis temp"));
    }
}

#[test]
fn issue_908_data_columns_can_bind_through_a_selected_include() {
    let deck = Deck::new(
        "deferred load
V1 in 0 6
.if(1)
.include load.inc
.else
.include missing.inc
.endif
R2 out 0 1k
.dc data=d
.data d rload
1k
3k
.enddata
.end",
    );
    deck.write("load.inc", "R1 in out {rload}\n");
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "d,rload,v(out)\n0,1000,3\n1,3000,1.5\n"
    );
    assert_eq!(batch_report(&deck, &[])["runs"].array().len(), 2);
    deck.write("load.inc", "R1 in out 1k\n");
    let run = deck.run("dc", &["--probe", "v(out)", "--json"]);
    assert_input_error(&run);
    assert!(String::from_utf8_lossy(&run.stderr).contains("unknown .data column rload"));
}

#[test]
fn issue_923_batch_schedules_only_selected_analyses_in_deck_order() {
    let deck = Deck::new(include_str!(
        "../../../../tests/fixtures/issues/0923/conditional.sp"
    ));
    deck.write(
        "an.inc",
        include_str!("../../../../tests/fixtures/issues/0923/an.inc"),
    );
    for flags in [&[][..], &["-b"][..]] {
        let report = batch_report(&deck, flags);
        let runs = report["runs"].array();
        let analyses: Vec<_> = runs
            .iter()
            .map(|r| (r["analysis"].string(), r["points"].number()))
            .collect();
        assert_eq!(analyses, [("op", 1.), ("dc", 2.), ("dc", 3.)]);
        assert_eq!(runs[0]["table"]["rows"].array()[0].at(1), 3.);
        assert_eq!(runs[1]["table"]["rows"].array()[1].at(2), 1.);
    }
}

#[test]
fn issue_923_batch_reselects_sweeps_per_step_and_alter() {
    for axes in [".step param full list 0 1", ".alter other\n.param full=1"] {
        let deck = Deck::new(&format!(
            "guarded sweep
.param full=0
V1 in 0 6
R1 in out 1k
R2 out 0 1k
.if(full)
.dc V1 1 2 1
.else
.dc R1 list 1k 2k 3k
.endif
{axes}
.end"
        ));
        let report = batch_report(&deck, &[]);
        let runs = report["runs"].array();
        assert_eq!(runs.len(), 2);
        assert_eq!(runs[0]["points"].number(), 3.);
        assert_eq!(runs[1]["points"].number(), 2.);
        assert_eq!(runs[0]["table"]["rows"].array()[2].at(2), 1.5);
        assert_eq!(runs[1]["table"]["rows"].array()[1].at(2), 1.);
    }
}

#[test]
fn issue_2036_parameter_overrides_check_syntax_without_evaluating_defaults() {
    let circuit =
        "divider\n.param load=1k\n.param w=1k load 5k\nV1 a 0 2\nR1 a o {w}\nR2 o 0 {load}\n.op";
    let step = format!("{circuit}\n.step param w list 1k 2k");
    let guarded = circuit.replace(
        ".param w=1k load 5k",
        ".if load\n.param w=1k load 5k\n.endif",
    );
    let cell = "simulator lang=spectre
parameters load=1k
subckt cell (a b)
parameters w=1k load 5k
R1 (a b) resistor r=w
R2 (b 0) resistor r=load
ends cell
V1 (a 0) vsource dc=2
X1 (a o) cell w=2k
d1 dc";
    let probe = ["--probe", "v(o)"];
    let set = ["--probe", "v(o)", "--set", "w=2k"];
    for (text, args, location) in [
        (step.as_str(), &probe[..], ":3:"),
        (circuit, &set, ":3:"),
        (&guarded, &set, ":4:"),
        (cell, &probe, ":4:"),
    ] {
        let deck = Deck::new(text);
        let run = || deck.run_exact("dc", args);
        let bad = run();
        assert_eq!(bad.status.code(), Some(3), "{bad:?}");
        assert!(bad.stdout.is_empty());
        let error = String::from_utf8_lossy(&bad.stderr);
        assert!(
            error.contains(location) && error.contains("expression syntax near \"load "),
            "{error}"
        );

        deck.write("test.sp", &text.replace("1k load 5k", "{missing+1/0}"));
        let csv = output(run());
        assert!(csv.ends_with("0.6666666666666666\n"), "{csv}");
    }
    let good = Deck::new(&step.replace("load 5k", "load=5k"));
    let csv = output(good.run_exact("dc", &probe));
    assert_eq!(
        csv,
        "w,v(o)\n1000,1.6666666666666665\n2000,1.4285714285714286\n"
    );
    // --set can replace a definition before user functions are expanded.
    let functions = circuit.replace(
        ".param w=1k load 5k",
        ".func f() {1/0}\n.func choose(a,b,c,d) {missing+d}\n.param w={choose(1,2,3,f())}",
    );
    let csv = output(Deck::new(&functions).run_exact("dc", &set));
    assert_eq!(csv, "v(o)\n0.6666666666666666\n");
}

#[test]
fn issue_2037_sweeps_validate_the_original_passive_or_source_operand() {
    let divider =
        "divider\nV1 a 0 1\nR1 a o 1k\nR2 o 0 1k rpoly\n.model rpoly r(tc1=10m)\n.temp 127";
    let probe = ["--probe", "v(o)"];
    for sweep in [".step R2 list 1k 2k\n.op", ".dc R2 1k 2k 1k"] {
        let valid = format!("{divider}\n{sweep}");
        let deck = Deck::new(&valid);
        let csv = output(deck.run_exact("dc", &probe));
        assert_eq!(csv, "r2,v(o)\n1000,0.6666666666666666\n2000,0.8\n");
        deck.write("test.sp", &valid.replace("1k rpoly", "{missing+1/0} rpoly"));
        assert_eq!(csv, output(deck.run_exact("dc", &probe)));
        for (bad, expected) in [
            ("1k rpolly", "expression syntax near \"rpolly\""),
            ("1k tc1 10m", "expression syntax near \"tc1"),
            ("{1 +} rpoly", "expected expression"),
        ] {
            deck.write("test.sp", &valid.replace("1k rpoly", bad));
            let run = deck.run_exact("dc", &probe);
            assert_eq!(run.status.code(), Some(3), "{bad}: {run:?}");
            assert!(run.stdout.is_empty());
            let error = String::from_utf8_lossy(&run.stderr);
            assert!(
                error.contains("test.sp:4:") && error.contains(expected),
                "{error}"
            );
        }
    }
    for (cmd, card, axis, typo) in [
        ("ac", "C2 o 0 1n cpolly", "C2 list 1n 2n", "cpolly"),
        (
            "ac",
            "C2 o 0 {1 +} cpoly",
            "C2 list 1n 2n",
            "expected expression",
        ),
        ("dc", "V2 o 0 1 ACC 1", "V2 list 1 2", "ACC"),
        (
            "dc",
            "V2 o 0 DC 1 ACC 1 PWL FILE=w.txt",
            "V2 list 1 2",
            "ACC",
        ),
    ] {
        let deck = Deck::new(&format!(
            "sweep\nV1 a 0 1 AC 1\nR1 a o 1k\n{card}\n.model cpoly c(tc1=10m)\n.ac lin 1 100k 100k\n.step {axis}"
        ));
        deck.write("w.txt", "0 1\n1u 2\n");
        let run = deck.run_exact(cmd, &probe);
        assert_eq!(run.status.code(), Some(3), "{run:?}");
        assert!(run.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&run.stderr).contains(typo),
            "{run:?}"
        );
    }
}

#[test]
fn issue_924_bare_passive_steps_ignore_unrelated_same_named_parameters() {
    for (target, last) in [("R2", "4.5"), ("param r2", "3")] {
        let deck = Deck::new(&format!(
            "bare step\n.param r2=5\nV1 in 0 6\nR1 in out 1k\nR2 out 0 1k\n.op\n.step {target} list 1k 3k"
        ));
        assert_eq!(
            output(deck.run("dc", &["--probe", "v(out)"])),
            format!("r2,v(out)\n1000,3\n3000,{last}\n")
        );
    }
    for element in ["C1", "L1"] {
        let body = format!("V1 in 0 ac 1\nR1 in out 1k\n{element} out 0 1u\n.step {element} list 1u 2u\n.ac lin 1 1k 1k");
        let run = |param: &str| {
            let deck = Deck::new(&format!("ac step\n{param}\n{body}"));
            output(deck.run("ac", &["--probe", "v(out)"]))
        };
        assert_eq!(run(&format!(".param {element}=5")), run(""));
    }
}

#[test]
fn issue_927_grouped_diode_and_switch_pins_share_the_ground_node() {
    for (diode, switch) in [
        ("(p) (0)", "(s) (0) c 0"),
        ("p (0)", "s (0) (c) (0)"),
        ("(p 0)", "(s 0) (c 0)"),
    ] {
        let deck = Deck::new(&format!(
            "grouped devices
V1 a 0 1
V2 c 0 1
R1 a p 1k
R2 a s 1k
X1 p s c cell
.subckt cell p s c
D1 {diode} dm
S1 {switch} sm
.ends
.model dm d(is=1e-14)
.model sm sw(vt=0.5 ron=1 roff=1meg)
.op
.print op v(p) v(s)
.end"
        ));
        let csv = output(deck.run("op", &[]));
        let (p, s) = csv.lines().nth(1).unwrap().split_once(',').unwrap();
        close(p.parse().unwrap(), 0.62944091048, 1e-8);
        close(s.parse().unwrap(), 1. / 1001., 1e-12);
        output(run_spice(&deck, &["compat"]));
    }
}

#[test]
fn issue_986_whitespace_temperature_options_match_assignments() {
    for (key, expected) in [("temp", 0.6), ("tnom", 1. / 3.)] {
        let mut results = Vec::new();
        for sep in ["=", " "] {
            let deck = Deck::new(&format!(
                "temperature\nV1 a 0 1\nR1 a b 1k\nR2 b 0 1k tc1=0.01\n.option gmin=1p {key}{sep}77 reltol=1m\n.op"
            ));
            let csv = output(deck.run("dc", &["--probe", "v(b)"]));
            close(
                csv.lines().nth(1).unwrap().parse().unwrap(),
                expected,
                1e-12,
            );
            results.push(csv);
        }
        assert_eq!(results[0], results[1]);
    }
}

#[test]
fn issue_992_comma_separated_dc_lists_keep_reversals_and_repeats() {
    for (axis, values, expected) in [
        ("Iload", "0, 1m, -1m", "0,1\n0.001,0.5\n-0.001,1.5\n"),
        ("Vin", "0, 2, 1.5", "0,-0.25\n2,0.75\n1.5,0.5\n"),
        ("R2", "1k, 3k, 2k", "1000,0.75\n3000,1.125\n2000,1\n"),
        ("Iload", "0 1m {min(1m,2m)}", "0,1\n0.001,0.5\n0.001,0.5\n"),
    ] {
        let deck = Deck::new(&format!(
            "loaded divider\nVin in 0 2\nR1 in out 1k\nR2 out 0 1k\nIload out 0 0.5m\n.dc {axis} list, {values}\n.end"
        ));
        let csv = output(deck.run("dc", &["--probe", "v(out)"]));
        assert_eq!(csv.split_once('\n').unwrap().1, expected);
        let report = batch_report(&deck, &[]);
        assert_eq!(report["runs"].array()[0]["points"].number(), 3.);
    }
}

#[test]
fn spice_instance_accepts_only_declared_or_consumed_arguments() {
    let source = "divider
V1 a 0 2
Ro o 0 1k
X1 a o cell rlaod=3k
.subckt cell p q rload=1k
R1 p q {rload}
.ends
.op";
    let run = |text: &str| Deck::new(text).run("dc", &["--probe", "v(o)"]);
    let plain = source.replace(" rload=1k", "").replace("{rload}", "1k");
    for text in [source, &plain] {
        let result = run(text);
        assert_eq!(result.status.code(), Some(3), "{result:?}");
        assert!(
            String::from_utf8_lossy(&result.stderr)
                .contains("test.sp:4: unknown parameter rlaod on cell (instance x1)"),
            "{result:?}"
        );
        let deck = Deck::new(text);
        let report = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args(["compat", "test.sp"])
            .output()
            .unwrap();
        assert!(!report.status.success(), "{report:?}");
        assert!(
            String::from_utf8_lossy(&report.stdout).contains("unknown parameter rlaod"),
            "{report:?}"
        );
    }
    let valid = source.replace("rlaod", "rload");
    let free = valid.replace(" rload=1k", "");
    for text in [
        valid.clone(),
        free.clone(),
        free.replace("R1 p q", "X2 p q leaf\n.ends\n.subckt leaf p q\nR1 p q"),
        valid.replace("rload=3k", "unit=1k rload={3*unit}"),
        free.replace("R1 p q {rload}", ".if rload==3k\nR1 p q 3k\n.endif"),
    ] {
        assert_eq!(output(run(&text)), "v(o)\n0.5\n");
    }
    let pulse = "waveform-only argument
X1 o cell high=3
.subckt cell p
V1 p 0 dc 2 pulse(0 {high} 1 1 1 1 6)
.ends
.op";
    assert_eq!(output(run(pulse)), "v(o)\n2\n");
}

#[test]
fn functions_do_not_make_instance_overrides_global() {
    for helper in ["", ".func dbl(x) {2*x}"] {
        for global in ["", ".param r=9k"] {
            let deck = Deck::new(&format!(
                "caller scope
{global}
{helper}
I1 0 a 1m
X1 a bank
.subckt bank p
X2 p cell r=2k
.ends
.subckt cell p r=5k
.func local(x) {{x}}
R1 p 0 {{local(r)}}
.ends
.temp 27 50
.op"
            ));
            let result = deck.run("op", &[]);
            let err = String::from_utf8_lossy(&result.stderr);
            assert_eq!(
                err.matches("x1.x2: parameter r collides with global binding")
                    .count(),
                usize::from(!global.is_empty()),
                "{err}"
            );
            assert!(!err.contains("parameter temper collides"), "{err}");
            assert_eq!(output(result), "temp,v(a)\n27,2\n50,2\n");
        }
    }
}

#[test]
fn swept_temperature_preserves_user_temp_and_its_dependents() {
    for directive in [
        ".temp 27 50",
        ".step temp list 27 50",
        ".dc temp 27 50 23",
        "",
    ] {
        let deck = Deck::new(&format!(
            "separate bindings
.param temp=3 twice='temp*2'
V1 a 0 {{temp}}
V2 b 0 {{twice}}
V3 c 0 {{temper}}
{directive}"
        ));
        let mut args = vec!["--probe", "v(a),v(b),v(c)"];
        if directive.is_empty() {
            args.extend(["--temp", "27,50"]);
        }
        assert_eq!(
            output(deck.run("dc", &args)),
            "temp,v(a),v(b),v(c)\n27,3,6,27\n50,3,6,50\n",
            "{directive}"
        );
    }
}

#[test]
fn set_lists_bind_before_deck_sweep_operands() {
    for (axis, name, expected) in [
        (
            ".step param rr list {q*1k} {twok}",
            "rr",
            [2000., 3000., 4000., 6000.],
        ),
        (
            ".step param rr {q*1k} {twok} {q*1k}",
            "rr",
            [2000., 3000., 4000., 6000.],
        ),
        (
            ".step oct param rr {q*1k} {twok} 1",
            "rr",
            [2000., 3000., 4000., 6000.],
        ),
        (".temp {27*q} {54*q}", "temp", [54., 81., 108., 162.]),
    ] {
        let deck = Deck::new(&format!(
            "dependent grid
.param q=1 rr=1k twok={{2k*q}}
V1 in 0 1
R1 in out 1k
R2 out 0 {{rr}}
V2 t 0 {{temper}}
{axis}
.save v(out) v(t)
.op"
        ));
        let csv = output(deck.run("op", &["--set", "q=2,3"]));
        let mut rows = csv.lines();
        assert_eq!(rows.next().unwrap(), format!("{name},q,v(out),v(t)"));
        for (i, value) in expected.into_iter().enumerate() {
            let row = rows
                .next()
                .unwrap()
                .split(',')
                .map(|x| x.parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(row[..2], [value, 2. + (i % 2) as f64]);
            let rr = if name == "rr" { value } else { 1000. };
            close(row[2], rr / (1000. + rr), 1e-14);
            assert_eq!(row[3], if name == "temp" { value } else { 27. });
        }
        assert!(rows.next().is_none());
    }
    let variable = Deck::new("ragged grid\n.param q=1\n.step param rr 1 {q} 1\nV1 out 0 {rr}");
    let result = variable.run("dc", &["--probe", "v(out)", "--set", "q=2,3"]);
    assert_eq!(result.status.code(), Some(3), "{result:?}");
    assert!(result.stdout.is_empty());
    assert!(String::from_utf8_lossy(&result.stderr).contains("range length changes across --set"));
}

#[test]
fn alter_replaces_all_parasitics_on_the_original_device() {
    for (card, expected) in [
        ("C1 o 0 1f", [0.5, 0.5, 1., 0.75]),
        ("L1 o 0 1p Rser=1k", [1. / 3., 1. / 3., 0.5, 3. / 7.]),
        ("V1 o 0 0 Rser=1k", [1. / 3., 1. / 3., 0.5, 3. / 7.]),
    ] {
        let deck = Deck::new(&format!(
            "edited shunts
I1 0 o 1m
R1 o 0 1k
{card} Rpar=1k
.op
.alter unchanged
{card} Rpar=1k
.alter removed
{card}
.alter changed
{card} Rpar=3k"
        ));
        let csv = output(deck.run("dc", &["--probe", "v(o)"]));
        let values = csv
            .lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().1.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(values.len(), expected.len());
        for (value, reference) in values.into_iter().zip(expected) {
            close(value, reference, 1e-12);
        }
        // Unfiltered OP also publishes private series nodes.
        assert_eq!(output(deck.run("op", &[])).lines().count(), 5);
    }
    let deck = Deck::new(
        "low pass
V1 in 0 ac 1
R1 in out 1k
C1 out 0 1p Cpar=1n
.ac lin 1 159154.943 159154.943
.alter
c1 out 0 1n",
    );
    let table = output(deck.run("ac", &["--probe", "v(out)"]));
    let magnitude = table
        .lines()
        .last()
        .unwrap()
        .split(',')
        .nth(4)
        .unwrap()
        .parse()
        .unwrap();
    close(magnitude, std::f64::consts::FRAC_1_SQRT_2, 1e-9);
}

#[test]
fn issue_1100_single_nodeset_selects_the_latch_before_release() {
    let source = include_str!("../../../../tests/fixtures/issues/1100/latch.sp");
    let chain = ".model n0 nmos(level=1 vto=0.5 kp=100u)
.model p0 pmos(level=1 vto=-0.5 kp=40u)
Va a 0 0
Ma1 b a 0 0 n0 w=2u l=1u
Ma2 b a d d p0 w=5u l=1u
Mb1 c b 0 0 n0 w=2u l=1u
Mb2 c b d d p0 w=5u l=1u";
    for (hint, extra, lambda) in [
        ("q", "", "0"),
        ("qb", "", "0"),
        ("q", ".nodeset v(d)=1.8", "0"),
        ("q", ".nodeset v(d)=1.8", "0.05"),
        ("q", chain, "0.05"),
    ] {
        let deck = Deck::new(
            &source
                .replace(".nodeset v(q)=0", &format!("{extra}\n.nodeset v({hint})=0"))
                .replace(".op", ".tran 1n 2n"),
        );
        let probes = if hint == "q" {
            "v(q),v(qb)"
        } else {
            "v(qb),v(q)"
        };
        for mode in ["dc", "sim"] {
            let param = format!("lam={lambda}");
            let run =
                |t| output(deck.run(mode, &["--probe", probes, "--set", &param, "--threads", t]));
            let csv = run("1");
            assert_eq!(csv, run("4"));
            assert!(csv.lines().count() > 1);
            for row in csv.lines().skip(1) {
                let mut voltages = row.rsplit(',');
                close(voltages.next().unwrap().parse().unwrap(), 1.8, 1e-7);
                close(voltages.next().unwrap().parse().unwrap(), 0., 1e-7);
            }
        }
    }
}

#[test]
fn issue_1177_mc_resamples_capacitor_charge_and_enforces_yield() {
    let src = include_str!("../../../../tests/fixtures/issues/1177/ic.sp");
    let deck = Deck::new(src);
    let sample = |threads| {
        let run = deck.run(
            "mc",
            &[
                "--analysis",
                "tran",
                "--runs",
                "256",
                "--seed",
                "0",
                "--threads",
                threads,
                "--spec",
                "x < 0.2",
                "--min-yield",
                "99",
                "--report",
                "summary",
            ],
        );
        assert_eq!(run.status.code(), Some(1), "{run:?}");
        String::from_utf8(run.stdout).unwrap()
    };
    let csv = sample("1");
    assert_eq!(csv, sample("4"));
    // With no other storage, a node IC produces the same draws and discharge.
    deck.write("test.sp", &src.replace(" ic={vi}", "\n.ic v(out)={vi}"));
    assert_eq!(csv, sample("1"));
    let (keys, row) = csv.split_once('\n').unwrap();
    let values: std::collections::BTreeMap<_, _> =
        keys.split(',').zip(row.trim().split(',')).collect();
    let sigma = values["v0_std"].parse().unwrap();
    close(sigma, 0.1, 0.005);
    close(
        values["x_std"].parse().unwrap(),
        sigma / std::f64::consts::E,
        1e-6,
    );
    assert_eq!(values["passed"], "170");
}

fn compile_issue_model(deck: &Deck, model: &str) {
    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/issues")
        .join(model);
    compile_osdi_fixture(deck, &source);
}

fn compile_osdi_fixture(deck: &Deck, source: &std::path::Path) {
    let build = Command::new("openvaf-r")
        .current_dir(&deck.0)
        .arg(source)
        .args(["-o", "model.osdi"])
        .output()
        .unwrap();
    assert!(build.status.success(), "{build:?}");
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1090_one_terminal_osdi_load_divides_the_supply() {
    let deck = Deck::new("");
    deck.write(
        "load.va",
        r#"`include "disciplines.vams"
module gload(p);
inout p; electrical p;
parameter real g=1m;
analog I(p) <+ g*V(p);
endmodule"#,
    );
    compile_osdi_fixture(&deck, &deck.0.join("load.va"));
    for source in [
        "load\nV1 a 0 1\nR1 a o 1k\nN1 o mload\n.model mload gload g=1m",
        "simulator lang=spectre
V1 (a 0) vsource dc=1
R1 (a o) resistor r=1k
N1 (o) mload
model mload gload g=1m",
    ] {
        deck.write("test.sp", source);
        let csv = output(deck.run_exact("dc", &["--osdi", "model.osdi", "--probe", "v(o)"]));
        close(csv.lines().nth(1).unwrap().parse().unwrap(), 0.5, 1e-12);
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1180_aging_uses_the_effective_fresh_threshold() {
    let deck = Deck::new("");
    compile_issue_model(&deck, "1180/mos.va");
    deck.write(
        "law.txt",
        include_str!("../../../../tests/fixtures/issues/1180/law.txt"),
    );
    deck.write(
        "die.csv",
        include_str!("../../../../tests/fixtures/issues/1180/die.csv"),
    );
    for (model, instance, overdrive) in [(-0.1, 0., 0.6_f64), (0.05, 0.1, 0.5)] {
        let src = include_str!("../../../../tests/fixtures/issues/1180/aged.sp")
            .replace("delvto=0", &format!("delvto={instance}"))
            .replace("delvto=-0.1", &format!("delvto={model}"));
        deck.write("test.sp", &src);
        let run = deck.run(
            "soa",
            &[
                "--osdi",
                "model.osdi",
                "--aging",
                "law.txt",
                "--thermal-history",
                "die.csv",
            ],
        );
        assert_eq!(run.status.code(), Some(1), "{run:?}");
        let report = json::parse(std::str::from_utf8(&run.stdout).unwrap());
        close(report["delvto"].number(), 0.05, 1e-14);
        close(
            report["fresh"]["value"].number(),
            1e-3 * overdrive.powi(2),
            1e-15,
        );
        close(
            report["aged"]["value"].number(),
            1e-3 * (overdrive - 0.05).powi(2),
            1e-15,
        );
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1218_spectre_aliases_follow_device_assignment_order() {
    let deck = Deck::new("");
    compile_issue_model(&deck, "1218/alres.va");
    let check = |src: &str, expected: &[f64]| {
        deck.write("alias.scs", src);
        let csv = output(deck.run_netlist(
            "alias.scs",
            "dc",
            &["--osdi", "model.osdi", "--probe", "v(b)"],
        ));
        let voltages: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|row| row.rsplit(',').next().unwrap().parse().unwrap())
            .collect();
        assert_eq!(voltages.len(), expected.len(), "{csv}");
        for (v, &want) in voltages.into_iter().zip(expected) {
            close(v, want, 1e-14);
        }
    };
    let src = include_str!("../../../../tests/fixtures/issues/1218/alias.scs");
    check(&format!("{src}again alter dev=n1 param=scale value=4\nlast dc dev=v1 param=dc start=1 stop=1 step=1"), &[0.5, 0.75, 0.8]);
    let (base, _) = src.split_once("base dc").unwrap();
    check(
        &format!("{}op1 dc", base.replace("scale=1", "scale=1 mult=3")),
        &[0.75],
    );
    for card in ["scale=1", "mult=1 scale=2"] {
        check(
            &format!(
                "{}s sweep dev=n1 param=mult values=[1 3] {{\nop1 dc\n}}",
                base.replace("scale=1", card)
            ),
            &[0.5, 0.75],
        );
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1227_spectre_bounds_reach_the_selected_descriptor() {
    let deck = Deck::new("");
    compile_issue_model(&deck, "1227/binr.va");
    let src = include_str!("../../../../tests/fixtures/issues/1227/group.scs");
    let numbered = src
        .replace("model mod binr {\n", "")
        .replace("1:", "model mod.1 binr")
        .replace("2:", "model mod.2 binr")
        .replace("}\n", "");
    for text in [src, &numbered] {
        for (length, amps) in [("1.5u", -0.003), ("3u", -0.005)] {
            deck.write("group.scs", &text.replace("l=3u", &format!("l={length}")));
            let csv = output(deck.run_netlist(
                "group.scs",
                "dc",
                &["--osdi", "model.osdi", "--probe", "i(vd)"],
            ));
            close(csv.lines().nth(1).unwrap().parse().unwrap(), amps, 1e-15);
        }
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1259_raw_osdi_outputs_use_the_print_time() {
    let deck = Deck::new(include_str!(
        "../../../../tests/fixtures/issues/1259/sine.sp"
    ));
    compile_issue_model(&deck, "1259/sinsrc.va");
    let raw = |threads| {
        output(deck.run(
            "sim",
            &[
                "--osdi",
                "model.osdi",
                "--threads",
                threads,
                "--raw-out",
                "o.raw",
                "--raw-ascii",
            ],
        ));
        fs::read_to_string(deck.0.join("o.raw")).unwrap()
    };
    let text = raw("1");
    assert_eq!(text, raw("4"));
    let data: Vec<f64> = text
        .split_once("Values:")
        .unwrap()
        .1
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(data.len(), 6 * 5);
    for &[_, time, voltage, vs, power] in data.as_chunks::<5>().0 {
        let exact = (std::f64::consts::TAU * 1e6 * time).sin();
        close(vs, exact, 1e-14);
        close(voltage, exact / 2., 1e-12);
        close(power, -exact * exact / 200., 1e-14);
    }
}

#[cfg(unix)]
#[test]
fn issue_1986_check_bin_includes_internal_charge_by_default() {
    let deck = Deck::new("");
    compile_mock_mos(&deck.0.join("mos.osdi"));
    let check = |extra: &[&str]| {
        let args = [
            "--instance",
            "M1",
            "--axis",
            "w",
            "--length",
            "1u",
            "--width",
            "1u",
            "--step",
            "0.1n",
            "--bias",
            "d=0.8,g=0.8,s=0,b=0",
        ];
        deck.run("check-bin", &[&args[..], extra].concat())
    };
    // At fixed saturation current, doubling rd doubles Qdi. The change
    // in the total gate charge stays below the default relative tolerance.
    for rd in [1, 2] {
        deck.write(
            "test.sp",
            &format!(
                "charge behind the drain resistance
pre_osdi mos.osdi
.model bin mos4
.if (w<1u)
M1 d g 0 0 bin rd=1
.else
M1 d g 0 0 bin rd={rd}
.endif
.end"
            ),
        );
        assert!(output(check(&["--charges", "d,g,s,b"])).contains("passed=true"));
        let run = check(&[]);
        if rd == 1 {
            assert!(output(run).contains("passed=true"));
        } else {
            assert_eq!(run.status.code(), Some(3), "{run:?}");
            assert!(String::from_utf8_lossy(&run.stderr).contains("charge[4]"));
            assert_eq!(run.stderr, check(&["--charges", "d,g,s,b,di"]).stderr);
        }
    }
}

#[cfg(unix)]
#[test]
fn issue_1263_check_bin_includes_internal_drain_response() {
    let deck = Deck::new("");
    compile_mock_mos(&deck.0.join("mos.osdi"));
    let check = |library, bias| {
        deck.run(
            "check-bin",
            &[
                "--instance",
                "M1",
                "--axis",
                "l",
                "--length",
                "1u",
                "--width",
                "1u",
                "--step",
                "0.1n",
                "--bias",
                bias,
                "--osdi",
                library,
            ],
        )
    };
    let gm_jump = |run: std::process::Output| {
        assert_eq!(run.status.code(), Some(3), "{run:?}");
        let err = String::from_utf8_lossy(&run.stderr);
        let (_, values) = err.split_once("gm ").unwrap_or_else(|| panic!("{err}"));
        let (lo, hi) = values.split_once(" -> ").unwrap();
        [lo, hi.split('"').next().unwrap()].map(|s| s.parse::<f64>().unwrap())
    };
    // In saturation the external gm equals beta * (Vgs - Vth) through
    // the series resistor. The direct drain/gate Jacobian entry is zero.
    let probe = "d=1,g=0.8,s=0,b=0";
    for shift in [0., 0.2] {
        deck.write(
            "test.sp",
            &format!(
                "series resistance
.param l=1u w=1u
.model mod.1 mos4 lmin=0.1u lmax=1u wmin=0.1u wmax=10u
.model mod.2 mos4 lmin=1u lmax=10u wmin=0.1u wmax=10u delvto={shift}
M1 d g 0 0 mod l={{l}} w={{w}} rd=10"
            ),
        );
        let run = check("mos.osdi", probe);
        if shift == 0. {
            assert!(output(run).contains("passed=true"));
        } else {
            let [lo, hi] = gm_jump(run);
            close(lo, 0.004 / 0.9999, 1e-14);
            close(hi, 0.002 / 1.0001, 1e-14);
        }
    }
    let lib = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if lib.is_file() {
        let src = include_str!("../../../../tests/fixtures/issues/1263/bin.sp");
        deck.write("test.sp", src);
        let [lo, hi] = gm_jump(check(lib.to_str().unwrap(), probe));
        // Terminal current slopes at Vg = 0.8 V, measured with a 10 uV
        // central difference in ngspice-47 on each selected card.
        close(lo, 145.391095e-6, 1e-9);
        close(hi, 75.484564e-6, 1e-9);
        deck.write("test.sp", &src.replace("u0=0.025", "u0=0.05"));
        assert!(output(check(lib.to_str().unwrap(), probe)).contains("passed=true"));
    }
}

#[test]
fn issue_1274_spectre_drain_junction_is_counted_once_and_varies_with_m() {
    let source = include_str!("../../../../tests/fixtures/issues/1274/areas.scs");
    let deck = Deck::new("");
    let run = |cmd, args: &[&str]| deck.run_netlist("areas.scs", cmd, args);
    let at = |m| {
        deck.write(
            "areas.scs",
            &source.replace("ad=100p", &format!("ad=100p m={m}")),
        );
        output(run("sim", &["--probe", "v(d)"]))
            .lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap()
    };
    let slope = (at(1.001) - at(0.999)) / 0.002;
    close(slope, -0.35449, 1e-5);
    for area in ["", " as=50p", " as=100p"] {
        deck.write(
            "areas.scs",
            &source.replace("ad=100p", &format!("ad=100p{area}")),
        );
        let info = json::parse(&output(run("op", &["--info", "oppoint"])));
        let row = &info["cutoff"].array()[0];
        let cj = 1e-13 / (1. + row["volts"].array()[0].number() / 0.8).sqrt();
        close(row["cdb_F"].number(), cj, 1e-26);
        let table = json::parse(&output(run("op", &["--info", "captab"])));
        let db = table["pairs"]
            .array()
            .iter()
            .find(|p| p["i"].string() == "d" && p["j"].string() == "0")
            .unwrap();
        close(db["total"].number(), cj, 1e-26);
        close(table["rows"].array()[0]["cdb_F"].number(), cj, 1e-26);
        let sens = output(run("sens", &["--analysis", "tran", "--probe", "v(d)"]));
        let m = sens
            .lines()
            .find(|line| line.starts_with("\"m1.m\","))
            .unwrap();
        close(m.rsplit_once(',').unwrap().1.parse().unwrap(), slope, 1e-5);
        let erc = |limit| {
            run(
                "check",
                &[
                    "--erc",
                    "--rules",
                    "dyn_nodecap",
                    "--node",
                    "d",
                    "--cap-max",
                    limit,
                ],
            )
        };
        assert_eq!(erc("50f").status.code(), Some(1));
        assert!(output(erc("80f")).contains("PASS dyn_nodecap"));
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1287_custom_mos_ft_uses_conductance_of_all_copies() {
    let source = include_str!("../../../../tests/fixtures/issues/1287/gain.sp");
    let deck = Deck::new(source);
    compile_issue_model(&deck, "1287/sqm.va");
    let nested = source.replace(
        "N3 d3 g3 0 0 mm m=3",
        ".subckt sf d g\nN3 d g 0 0 mm m=3\n.ends\nX1 d3 g3 sf m=2",
    );
    let check = |input: &str, total: f64| {
        deck.write("test.sp", input);
        let doc = json::parse(&output(
            deck.run("op", &["--osdi", "model.osdi", "--info", "oppoint"]),
        ));
        assert_eq!(doc["rows"].array().len(), 2);
        for (row, m) in doc["rows"].array().iter().zip([1., total]) {
            close(row["gm"].number(), m * 1e-3, 1e-17);
            close(row["gds"].number(), m * 1e-6, 1e-20);
            close(row["cgg_F"].number(), m * 2e-15, 1e-28);
            close(
                row["ft"].number(),
                1e-3 / (std::f64::consts::TAU * 2e-15),
                1e-3,
            );
        }
    };
    check(source, 3.);
    check(&nested, 6.);
    // The exported values may already include the simulator multiplier.
    let model = include_str!("../../../../tests/fixtures/issues/1287/sqm.va");
    deck.write("scaled.va", &model.replace("= ddx", "= $mfactor*ddx"));
    compile_osdi_fixture(&deck, &deck.0.join("scaled.va"));
    check(source, 3.);
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1297_osdi_inverter_interpolation_stays_inside_rails() {
    let deck = Deck::new(include_str!(
        "../../../../tests/fixtures/issues/1297/inv.sp"
    ));
    compile_issue_model(&deck, "1297/inv.va");
    let args = ["--osdi", "model.osdi", "--probe", "v(o)"];
    for method in ["trap", "gear", "trbdf2"] {
        let csv = output(deck.run("sim", &[&args[..], &["--method", method]].concat()));
        let samples: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|row| row.split_once(',').unwrap().1.parse().unwrap())
            .collect();
        assert_eq!(samples.len(), 400);
        assert!(samples.contains(&0.) && samples.contains(&1.8));
        assert!(samples.iter().all(|v| (0.0..=1.8).contains(v)), "{method}");
    }
    output(
        deck.run(
            "sim",
            &[
                &args[..],
                &["--raw-out", "o.raw", "--raw-ascii", "--wave-out", "o.zwf"],
            ]
            .concat(),
        ),
    );
    let raw = fs::read_to_string(deck.0.join("o.raw")).unwrap();
    let data = raw.split_once("Values:").unwrap().1.split_whitespace();
    let samples: Vec<f64> = data
        .skip(2)
        .step_by(3)
        .map(|v| v.parse().unwrap())
        .collect();
    assert_eq!(samples.len(), 401);
    assert!(samples.iter().all(|v| (0.0..=1.8).contains(v)));
    let hits = output(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args([
                "wave", "find", "o.zwf", "--probe", "v(o)", "--cross", "1.85",
            ])
            .output()
            .unwrap(),
    );
    assert_eq!(hits.trim(), "row,time_s,direction");
    let source = include_str!("../../../../tests/fixtures/issues/1297/inv.sp");
    deck.write("test.sp", &source.replace("R1", "CL o 0 10p\nR1"));
    let loaded = output(deck.run("sim", &[&args[..], &["--method", "gear"]].concat()));
    for row in loaded.lines().skip(1) {
        let v = row.split_once(',').unwrap().1.parse::<f64>().unwrap();
        assert!((0.0..=1.8).contains(&v));
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1315_osdi_n_and_m_cards_follow_the_same_channel() {
    let source = include_str!("../../../../tests/fixtures/issues/1315/path.sp");
    let deck = Deck::new(source);
    compile_issue_model(&deck, "1315/sqmos.va");
    let weak = source.replace("VG g", "Rgate vg g 1t\nVG vg");
    let driven = source
        .replace("VG g 0 1.2", "VG g 0 3")
        .replace("N1 vdd g 0 0 nm", "N1 vdd g o 0 nm\nCL o 0 10f");
    for (input, rule, exit) in [
        (source, "dyn_dcpath", 1),
        (weak.as_str(), "dyn_floatdcpath", 1),
        (weak.as_str(), "dyn_highz", 1),
        (driven.as_str(), "dyn_highz", 0),
    ] {
        for card in ["N1", "M1"] {
            deck.write("test.sp", &input.replace("N1", card));
            let result = deck.run("check", &["--erc", "--rules", rule, "--osdi", "model.osdi"]);
            assert_eq!(
                result.status.code(),
                Some(exit),
                "{card} {rule}: {result:?}"
            );
        }
    }
    // Descriptor pin order can differ from SPICE. An unknown terminal
    // must not silently turn a four-pin device into a two-pin path.
    let model = include_str!("../../../../tests/fixtures/issues/1315/sqmos.va");
    for (ports, pins, code) in [("s,g,d,b", "0 g vdd 0", 1), ("d,g,s,aux", "vdd g 0 0", 5)] {
        deck.write("other.va", &model.replace("d,g,s,b", ports));
        compile_osdi_fixture(&deck, &deck.0.join("other.va"));
        deck.write("test.sp", &source.replace("vdd g 0 0", pins));
        let result = deck.run(
            "check",
            &["--erc", "--rules", "dyn_dcpath", "--osdi", "model.osdi"],
        );
        assert_eq!(result.status.code(), Some(code), "{ports} {result:?}");
    }
}

#[test]
fn issue_0901_bjt_parasitic_pins_end_before_instance_options() {
    let source = include_str!("../../../../tests/fixtures/issues/0901/m.sp");
    let wire = include_str!("../../../../tests/fixtures/issues/0901/wire.spef");
    // The extracted base pins are qualified names after the collector.
    // Use the same canonical row permutation for the hand-wired oracle.
    let hand = source
        .replace("Q1 col base", "Rw base b1 10\nQ1 col b1")
        .replace("col", "a_col");
    let expected = output(Deck::new(&hand).run("dc", &["--probe", "i(vcc)"]));
    for card in [
        "qmod m=2",
        "qmod m=2 area=1",
        "qmod area=1 m=2",
        "0 qmod m=2",
    ] {
        let d = Deck::new(&source.replace("qmod m=2", card));
        d.write("wire.spef", wire);
        let got = output(d.run("dc", &["--parasitics", "wire.spef", "--probe", "i(vcc)"]));
        assert_eq!(got, expected, "{card}");
    }
}

fn run_sensitivity_row(deck: &str, args: &[&str], name: &str) -> Vec<f64> {
    sensitivity_row(&output(Deck::new(deck).run("sens", args)), name)
}

#[test]
fn poly_gains_match_linear_sources_in_dc_and_ac() {
    for (name, control) in [("e1", "a 0"), ("g1", "a 0"), ("f1", "V1"), ("h1", "V1")] {
        let deck = |law: &str| {
            format!(
                "gain stage
V1 in 0 1 AC 1 30
R1 in a 1k
R2 a 0 3k
{name} e 0 {law}
R3 e b 1k
R4 b 0 2k
.end"
            )
        };
        for args in [
            &["--probe", "v(b)"][..],
            &["--probe", "v(b)", "--start", "1k"],
        ] {
            let reference = run_sensitivity_row(&deck(&format!("{control} 2")), args, name);
            let poly = run_sensitivity_row(&deck(&format!("POLY(1) {control} 0 2")), args, name);
            assert_eq!(poly.len(), reference.len());
            assert_eq!(poly[0], 2.);
            if name == "e1" && args.len() == 2 {
                close(poly[1], 0.5, 1e-14);
            }
            for (p, r) in poly.into_iter().zip(reference) {
                close(p, r, 1e-12 * r.abs());
            }
        }
    }
}

#[test]
fn poly_coefficients_include_zero_terms_products_and_ac_bias() {
    // At x=2, y=3 with unit AC on x, g = 1 + 2xy = 13 and dg/dx = 6.
    // Squaring the output exercises both the direct AC and bias derivatives.
    let deck = Deck::new(
        "product
Vx x 0 DC 2 AC 1
Vy y 0 DC 3
G1 0 g POLY(2) (x,0) (y,0) (1,0,0,0,2,0)
R1 g 0 1
B1 out 0 V=v(g)*v(g)
.end",
    );
    let dc = output(deck.run("sens", &["--probe", "v(out)"]));
    let ac = output(deck.run("sens", &["--probe", "v(out)", "--start", "1k"]));
    let basis = [(1., 0.), (2., 1.), (3., 0.), (4., 4.), (6., 3.), (9., 0.)];
    for (i, (term, slope)) in basis.into_iter().enumerate() {
        let key = format!("g1.p{i}");
        close(sensitivity_row(&dc, &key)[1], 26. * term, 1e-10);
        close(
            sensitivity_row(&ac, &key)[1],
            12. * term + 26. * slope,
            1e-10,
        );
    }
}

fn parallel_poly_stage(instances: &str) -> Deck {
    Deck::new(&format!(
        "parallel copies
{instances}
.subckt stage e f
V1 in 0 DC 2 AC 1
R1 in 0 1
H1 e 0 POLY(1) V1 3 0
F1 0 f POLY(1) V1 0 1 m=3
.ends
Rf f 0 1
B1 out 0 V=v(e)*v(e)+v(f)
.end"
    ))
}

#[test]
fn poly_zero_gain_and_parallel_copies_keep_card_derivatives() {
    let deck = parallel_poly_stage("X1 e f stage m=2");
    // Each V1 supplies 2 A. H1 imposes 3 V even with two copies.
    // F1 sums six copies of the per-branch control current.
    let dc = output(deck.run("sens", &["--probe", "v(out)"]));
    let ac = output(deck.run("sens", &["--probe", "v(out)", "--start", "1k"]));
    for (name, value) in [("x1.h1", 0.), ("x1.f1", 1.)] {
        assert_eq!(sensitivity_row(&dc, name), [value, -12.]);
        assert_eq!(sensitivity_row(&ac, name), [value, -6., 0.]);
    }
}

#[test]
fn poly_nested_copies_share_the_probe_current() {
    let deck = parallel_poly_stage(
        "X0 e f outer m=3
.subckt outer e f
X1 e f stage m=2
.ends",
    );
    // H1 sees -2 A per copy. F1 sums three local copies in each of six stages.
    let dc = output(deck.run("sens", &["--probe", "v(out)"]));
    assert_eq!(sensitivity_row(&dc, "x0.x1.h1"), [0., -12.]);
    assert_eq!(sensitivity_row(&dc, "x0.x1.f1"), [1., -36.]);
}

#[test]
fn issue_1661_mixed_spice_gains_and_reactive_cards_match_spice() {
    let deck = Deck::new("");
    for (body, args) in [
        ("Vs in q 0\nR3 q 0 1k\nF1 0 out Vs 2 m=3", &[][..]),
        (
            "R1 in out 1k m=2\nC1 out 0 2n m=3\nL1 out 0 1m m=2",
            &["--start", "100k"],
        ),
    ] {
        deck.write(
            "test.sp",
            &format!("* reference\nV1 in 0 dc 1 ac 1\nR2 out 0 1k\n{body}"),
        );
        deck.write(
            "test.scs",
            &format!(
                "simulator lang=spectre
V1 (in 0) vsource dc=1 mag=1
R2 (out 0) resistor r=1k
simulator lang=spice
{body}"
            ),
        );
        let args = [&["--probe", "v(out)"][..], args].concat();
        assert_eq!(
            output(deck.run_netlist("test.scs", "sens", &args)),
            output(deck.run("sens", &args))
        );
    }
}

#[test]
fn issue_1661_spectre_temperature_scaled_passives_keep_card_sensitivities() {
    // At 75 C the R, C and L factors are 1.5, 2.5 and 2. Compare the
    // feedback loop with the equivalent branches after applying M as well.
    let feedback = "Vloop tap ret 0
Rtop ret fb 5k
Rbottom fb 0 20k
Rfeed out fb 100k
G1 a 0 fb 0 20m
G2 b 0 0 a 1m
R2 b 0 1k
C2 b 0 400p
G3 out 0 0 b 1m
R3 out 0 1k
C3 out 0 100p
.stb Vloop dec 40 100 10meg
.ac lin 3 100k 300k
.tran 10n 100n";
    let deck = Deck::new(&format!(
        "* effective values
V1 in 0 dc 1 ac 1
R1 a in 10k
C1 a 0 10n
L1 out tap 1m
{feedback}"
    ));
    let run = |cmd: &str, args: &[&str]| {
        let scs = |threads: &str| {
            output(
                Command::new(env!("CARGO_BIN_EXE_zams"))
                    .current_dir(&deck.0)
                    .env("RAYON_NUM_THREADS", threads)
                    .args([cmd, "--netlist", "test.scs", "--threads", threads])
                    .args(args)
                    .output()
                    .unwrap(),
            )
        };
        let one = scs("1");
        assert_eq!(
            one,
            crate::result::serial_provenance(&scs("4")),
            "{cmd} {args:?}"
        );
        let reference = output(deck.run(cmd, &[args, &["--threads", "1"]].concat()));
        (one, reference)
    };
    let copies = [("r1", 20e3, 0.5), ("c1", 2e-9, 5.), ("l1", 2e-3, 0.5)];
    for (cards, axes) in [
        (
            "R1 (a in) resistor r=20k tc1=0.01 m=3
C1 (a 0) capacitor c=2n tc1=0.01 tc2=0.0004 m=2
L1 (out tap) inductor l=2m tc1=0.01 tc2=0.0002 m=4
simulator lang=spice",
            copies,
        ),
        (
            "simulator lang=spice
R1 a in r=20k tc1=0.01 m=3
C1 a 0 2n m=2 tc1=0.01 tc2=0.0004
L1 out tap 2m tc2=0.0004 m=4",
            copies,
        ),
        // Even a single copy needs the temperature derivative.
        (
            "R1 (a in) resistor r=5k tc1=0.02
C1 (a 0) capacitor c=5n tc1=0.02
L1 (out tap) inductor l=500u tc1=0.02
simulator lang=spice",
            [("r1", 5e3, 2.), ("c1", 5e-9, 2.), ("l1", 5e-4, 2.)],
        ),
    ] {
        deck.write(
            "test.scs",
            &format!(
                "simulator lang=spectre
V1 (in 0) vsource dc=1 mag=1
setup options temp=75 tnom=25
{cards}
{feedback}"
            ),
        );
        for (cmd, args) in [
            ("op", &[][..]),
            ("dc", &["--probe", "v(out)"]),
            ("ac", &["--probe", "v(out)"]),
            ("sim", &["--probe", "v(out)", "--uic"]),
        ] {
            let (actual, expected) = run(cmd, args);
            assert_eq!(actual, expected, "{cmd}");
        }
        let (actual, reference) = run("sens", &["--probe", "v(out)", "--start", "100k"]);
        for (name, nominal, scale) in axes {
            let row = sensitivity_row(&actual, name);
            let merged = sensitivity_row(&reference, name);
            assert_eq!(row[0], nominal);
            for i in [1, 2] {
                close(row[i] / merged[i], scale, 1e-12);
            }
        }
        let (actual, reference) = run("stb", &["--sens", "r1,c1,l1", "--json"]);
        let (actual, reference) = (json::sweep_table(&actual), json::sweep_table(&reference));
        let rows = actual["rows"].array();
        assert_eq!(rows.len(), 12);
        for (row, merged) in rows.iter().zip(reference["rows"].array()) {
            let name = row.array()[3].string();
            let (_, nominal, scale) = axes.into_iter().find(|a| a.0 == name).unwrap();
            assert_eq!(row.array()[0].string(), merged.array()[0].string());
            assert_eq!(name, merged.array()[3].string());
            assert_eq!(row.at(1), merged.at(1));
            assert_eq!(row.at(4), nominal);
            close(row.at(5) / merged.at(5), scale, 1e-12);
            close(row.at(6) / merged.at(6), 1., 1e-12);
        }
    }
}

#[test]
fn sheet_resistor_sensitivity_uses_nominal_ohms_per_copy() {
    for (instance, model, factor) in [("m=2", "", 0.5), ("", "tc1=5m", 1.5)] {
        let deck = Deck::new(&format!(
            "sheet resistor divider
V1 a 0 1
R2 out 0 1k
R1 a out rm l=10u w=1u {instance}
.model rm r(rsh=100 {model})
.temp 127
.sens v(out)
.end"
        ));
        let csv = output(deck.run_exact_workers("sens", &[], &["4", "8"]));
        let row = sensitivity_row(&csv, "r1");
        close(row[0], 1000., 1e-12);
        // d[R2 / (R2 + factor * R)] / dR, at R = R2 = 1 kOhm.
        close(row[1], -factor / (1000. * (1_f64 + factor).powi(2)), 1e-15);
    }
}

#[test]
fn nested_resistor_sensitivity_retains_fixed_and_sheet_nominals_after_scaling() {
    // Both offset conventions leave a 10 µm by 1 µm sheet after scaling.
    for (geometry, model, options) in [
        ("", "res=1k", ""),
        ("l=11 w=2", "rsh=100 dl=1u dw=1u", " res2dw=0"),
        ("l=12 w=3", "rsh=100 dl=1u dw=1u", ""),
        ("l=12 w=3", "rsh=100 dlr=1u dw=1u", ""),
    ] {
        let deck = Deck::new(&format!(
            "nested parallel resistors
V1 a 0 1
R2 out 0 1k
.subckt film p n
R1 p n rm {geometry} m=2
.model rm r({model} tc1=5m)
.ends
X1 a out film m=3
.temp 127
.options scale=1u{options}
.sens v(out)
.end"
        ));
        let csv = output(deck.run_exact_workers("sens", &[], &["4", "8"]));
        let row = sensitivity_row(&csv, "x1.r1");
        // Temperature scales each 1 kOhm copy by 1.5. Six copies give
        // 250 ohms in the stamp and a factor of 0.25 in the derivative.
        close(row[0], 1000., 1e-12);
        close(row[1], -0.00016, 1e-15);
    }
}

#[test]
fn issue_0915_sens_differentiates_unmerged_card_values() {
    let dc = include_str!("../../../../tests/fixtures/issues/0915/dc.sp");
    for (probe, name, value, slope) in [
        ("v(b)", "r1", 2000., -0.000125),
        ("v(outg)", "g1", 0.001, 3000.),
        ("v(outf)", "f1", 2., 2.),
    ] {
        let row = run_sensitivity_row(dc, &["--probe", probe], name);
        assert_eq!(row[0], value);
        close(row[1] / slope, 1., 1e-12);
    }
    let nested = dc.replace(
        "G1 0 outg a 0 1m m=3",
        ".subckt amp a outg\nG1 0 outg a 0 1m m=3\n.ends\nX1 a outg amp m=4",
    );
    let row = |s: &str| run_sensitivity_row(s, &["--probe", "v(outg)"], "x1.g1");
    assert_eq!(row(&nested), [0.001, 12000.]);
    assert_eq!(row(&nested.replace("1m m=3", "0 m=3")), [0., 12000.]);

    let ac = include_str!("../../../../tests/fixtures/issues/0915/ac.sp");
    let modeled = ac
        .replace("1n m=3", "1n cmod m=3")
        .replace(".ac", ".model cmod c cap=2n\n.ac");
    let cap = |deck: &str| run_sensitivity_row(deck, &["--probe", "v(c)", "--start", "1meg"], "c1");
    assert_eq!(cap(&modeled), cap(ac));
    let inherited = ac
        .replace(
            "C1 c 0 1n m=3",
            ".subckt cap c\nC1 c 0 1n\n.ends\nX1 c cap m=3",
        )
        .replace(
            "L1 l 0 20u m=2",
            ".subckt coil l\nL1 l 0 20u\n.ends\nX2 l coil m=2",
        );
    // Hc = 1/(1+jwR*mC), Hl = jwL/(mR+jwL).
    for (probe, name, nominal, x, sign) in [
        ("v(c)", "c1", 1e-9, 100. * 3. * 1e-9, -1.),
        ("v(l)", "l1", 20e-6, 20e-6 / (2. * 100.), 1.),
    ] {
        let args = ["--probe", probe, "--start", "1meg"];
        let row = run_sensitivity_row(ac, &args, name);
        let path = if name == "c1" { "x1.c1" } else { "x2.l1" };
        assert_eq!(run_sensitivity_row(&inherited, &args, path), row);
        let x = std::f64::consts::TAU * 1e6 * x;
        let scale = sign * x / (nominal * (1. + x * x).powi(2));
        close(row[0] / nominal, 1., 1e-14);
        close(row[1] / scale, 2. * x, 1e-12);
        close(row[2] / scale, 1. - x * x, 1e-12);
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1089_voltage_noise_matches_parallel_resistors() {
    let source = include_str!("../../../../tests/fixtures/issues/1089/vres.sp");
    let deck = Deck::new(source);
    compile_issue_model(&deck, "1089/vres.va");
    let noise = |input: &str| {
        deck.write("test.sp", input);
        output(deck.run("noise", &["--osdi", "model.osdi"]))
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    let parallel = noise(&source.replace(" m=3", "\nN2 o 0 rm\nN3 o 0 rm"));
    close(parallel, 4. * 1.380649e-23 * 300.15 * 1e3 / 3., 1e-30);
    close(noise(source), parallel, 1e-30);
    let model = include_str!("../../../../tests/fixtures/issues/1089/vres.va");
    deck.write(
        "flicker.va",
        &model.replace(
            "white_noise(4*1.380649e-23*$temperature*r,",
            "flicker_noise(1e-13,1,",
        ),
    );
    compile_osdi_fixture(&deck, &deck.0.join("flicker.va"));
    close(noise(source), 1e-16 / 3., 1e-30);
}

#[test]
fn issue_0915_noise_and_transient_share_capacitor_card_units() {
    let deck = include_str!("../../../../tests/fixtures/issues/0915/tran.sp");
    for args in [
        &["--analysis", "tran", "--probe", "v(c)"][..],
        &[
            "--analysis",
            "tran",
            "--probe",
            "v(c)",
            "--checkpoints",
            "3",
        ],
        &["--analysis", "noise", "--probe", "v(c)"],
    ] {
        let row = run_sensitivity_row(deck, args, "c1");
        let merged = run_sensitivity_row(&deck.replace("1n m=3", "3n"), args, "c1");
        close(row[0] / 1e-9, 1., 1e-14);
        close(row[1] / merged[1], 3., 1e-10);
    }
    let noise = |gain: &str| {
        let deck = deck
            .replace(
                "C1 c 0 1n m=3",
                &format!("G1 0 out c 0 {gain}\nRg out 0 1k"),
            )
            .replace(".noise v(c)", ".noise v(out)");
        run_sensitivity_row(&deck, &["--analysis", "noise", "--probe", "v(out)"], "g1")
    };
    let gain = noise("1m m=3");
    assert_eq!(gain[0], 0.001);
    close(gain[1] / noise("3m")[1], 3., 1e-10);
}

#[test]
fn issue_0915_design_and_mismatch_apply_the_multiplier_once() {
    let source = include_str!("../../../../tests/fixtures/issues/0915/ac.sp")
        .replace("1n m=3", "{cap} m=3")
        .replace("V1 a", ".param cap=1n\nV1 a");
    let deck = Deck::new(&source);
    let design = output(deck.run(
        "sens",
        &[
            "--probe",
            "v(c)",
            "--design",
            "cap",
            "--analysis",
            "ac",
            "--start",
            "1meg",
        ],
    ));
    let design = json::parse(&design);
    let cap = &design["payload"]["parameters"].array()[0];
    assert_eq!(cap["method"].string(), "adjoint");
    // d|Hc|/dC with x = w*R*m*C.
    let x = std::f64::consts::TAU * 1e6 * 100. * 3e-9;
    let expected = -x * x / (1e-9 * (1. + x * x).powf(1.5));
    close(cap["derivatives"].array()[0].number() / expected, 1., 1e-8);

    deck.write("test.sp", &source.replace("cap=1n", "cap=agauss(1n,1p,1)"));
    let mismatch = output(deck.run("acmatch", &["--probe", "v(c)"]));
    let row: Vec<_> = mismatch.lines().nth(1).unwrap().split(',').collect();
    let d = run_sensitivity_row(
        include_str!("../../../../tests/fixtures/issues/0915/ac.sp"),
        &["--probe", "v(c)", "--start", "1meg"],
        "c1",
    );
    for i in [1, 2] {
        close(
            row[i + 3].parse::<f64>().unwrap() / (1e-12 * d[i]),
            1.,
            1e-8,
        );
    }
}

#[test]
fn issue_0915_transient_export_perturbs_the_flattened_stamp_in_card_units() {
    let deck = Deck::new(include_str!(
        "../../../../tests/fixtures/issues/0915/tran.sp"
    ));
    output(deck.run(
        "sens",
        &[
            "--analysis",
            "tran",
            "--probe",
            "v(c)",
            "--emit-ngspice",
            ".",
        ],
    ));
    let manifest = json::parse(&fs::read_to_string(deck.0.join("manifest.json")).unwrap());
    let cap = manifest["parameters"]
        .array()
        .iter()
        .find(|p| p["name"].string() == "c1")
        .unwrap();
    close(cap["nominal"].number() / 1e-9, 1., 1e-14);
    close(cap["delta"].number() / 1e-11, 1., 1e-14);
    let plus = if cap["rank"].number() == 1. {
        "02_top1_plus.sp"
    } else {
        "04_top2_plus.sp"
    };
    for (file, value) in [("01_nominal.sp", 3e-9), (plus, 3.03e-9)] {
        let text = fs::read_to_string(deck.0.join(file)).unwrap();
        let c = text
            .lines()
            .find_map(|s| s.strip_prefix("c1 c 0 "))
            .unwrap();
        close(c.parse::<f64>().unwrap() / value, 1., 1e-14);
    }
}

#[test]
fn issue_1563_dc_when_accepts_a_rounded_arrival_at_from() {
    let deck = Deck::new(
        "offset grid
V1 o 0 0
R1 o 0 1k
.dc V1 -3 3 0.3
.meas dc x WHEN v(o)=0.3 FROM=0.3
.end",
    );
    let report = batch_report(&deck, &[]);
    let m = &report["runs"].array()[0]["measurements"];
    assert_eq!(m["x"].number(), 0.3);
}

#[test]
fn issue_1563_dc_when_accepts_rounded_arrivals_on_an_offset_grid() {
    let deck = Deck::new(
        "offset grid
V1 o 0 0
R1 o 0 1k
.dc V1 -1 1 0.1
.meas dc x WHEN v(o)=0.7 FROM=-1 TO=0.7
.meas dc small WHEN v(o)=0.1 FROM=-1 TO=0.1
.end",
    );
    let report = batch_report(&deck, &[]);
    let m = &report["runs"].array()[0]["measurements"];
    assert_eq!(m["x"].number(), 0.7);
    // Even with a fused multiply-add the eleventh step is four ulps high.
    assert_eq!(m["small"].number(), 0.1);
}

#[test]
fn issue_1563_dc_when_includes_crossings_at_decimal_window_limits() {
    let deck = Deck::new(
        "absolute value
V1 o 0 0
R1 o 0 1k
B1 q 0 V=abs(v(o)-0.5)
.dc V1 0 1 0.1
.meas dc last WHEN v(q)=0.2 CROSS=LAST FROM=0 TO=0.7
.meas dc second WHEN v(q)=0.2 CROSS=2 FROM=0 TO=0.7
.meas dc first WHEN v(q)=0.2 CROSS=LAST FROM=0 TO=0.3
.meas dc before WHEN v(q)=0.2 CROSS=LAST FROM=0 TO=0.699
.end",
    );
    let report = batch_report(&deck, &[]);
    let m = &report["runs"].array()[0]["measurements"];
    for (name, expected) in [
        ("last", 0.7),
        ("second", 0.7),
        ("first", 0.3),
        ("before", 0.3),
    ] {
        close(m[name].number(), expected, 1e-15);
    }
}

#[test]
fn issue_948_signal_when_in_dc_and_control_measurements() {
    let deck = Deck::new(
        "divider
Vs s 0 1
Vr r 0 0.6
R1 s m 1k
R2 m 0 1k
.dc Vs 0 2 0.1
.meas dc cross_at when v(m)=v(r)
.meas dc branch find i(Vs) when v(m)=v(r)
.meas dc slope deriv i(Vs) when v(m)=v(r)
.end",
    );
    let run = || {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args(["test.sp", "--json"])
            .output()
            .unwrap();
        json::parse(&output(out))
    };
    let dc = run();
    let m = &dc["runs"].array()[0]["measurements"];
    close(m["cross_at"].number(), 1.2, 1e-12);
    close(m["branch"].number(), -0.0006, 1e-15);
    close(m["slope"].number(), -0.0005, 1e-15);
    deck.write(
        "test.sp",
        "ramps
Va a 0 PWL(0 0 10n 2)
Vb b 0 PWL(0 2 10n 0)
Vc c 0 PWL(0 1 10n 5)
.tran 100p 10n
.control
run
meas tran sample find v(c) when v(a)=v(b)
.endc
.end",
    );
    close(
        run()["runs"].array()[0]["measurements"]["sample"].number(),
        3.,
        1e-12,
    );
}

#[test]
fn issue_950_spectre_sens_uses_the_unscaled_card_parameters() {
    let check = |src: &str, probe: &str, parameter: &str, value: f64, derivative: f64| {
        let deck = Deck::new(src);
        let csv = output(deck.run("sens", &["--probe", probe]));
        let row = csv
            .lines()
            .find_map(|line| line.strip_prefix(&format!("\"{parameter}\",")))
            .unwrap_or_else(|| panic!("{csv}"));
        let (actual, slope) = row.split_once(',').unwrap();
        close(actual.parse().unwrap(), value, value * 1e-14);
        close(slope.parse().unwrap(), derivative, derivative.abs() * 2e-8);
    };
    let divider = "simulator lang=spectre
v1 (a 0) vsource dc=1
r1 (a b) resistor r=1k
r2 (b 0) resistor r=1k\n";
    for (device, name, m) in [
        ("rz (b 0) resistor r=1k m=2", "rz", 2.),
        ("rz (b 0) resistor r=1k m=3", "rz", 3.),
        (
            "subckt cell (p)\nrz (p 0) resistor r=1k\nends\nx1 (b) cell m=2",
            "x1.rz",
            2.,
        ),
        ("simulator lang=spice\nrz b 0 1k m=2\n.end", "rz", 2.),
    ] {
        check(
            &format!("{divider}{device}"),
            "v(b)",
            name,
            1000.,
            m / (1000. * (2. + m) * (2. + m)),
        );
    }
    check(
        "simulator lang=spectre
model nm mos1 type=n vto=0.5 kp=100u lambda=0
v1 (a 0) vsource dc=5
vg (g 0) vsource dc=1.5
r1 (a d) resistor r=10k
mz (d g 0 0) nm w=2u l=1u m=2",
        "v(d)",
        // Spectre MOS1 stamps retain the instance name, including in DC sensitivities.
        "mz.kp",
        100e-6,
        -20000.,
    );
}

fn measured_transient(deck: &Deck, method: &str, name: &str) -> f64 {
    let run = |workers| {
        let r = deck.run("sim", &["--method", method, "--threads", workers]);
        assert!(r.status.success(), "{method} {r:?}");
        String::from_utf8(r.stderr).unwrap()
    };
    let log = run("1");
    assert_eq!(log, run("4"));
    log.lines()
        .find_map(|s| s.strip_prefix(&format!("{name} = ")))
        .unwrap()
        .parse()
        .unwrap()
}

#[test]
fn tightly_coupled_windings_damp_the_uic_leakage_mode() {
    let deck = Deck::new(
        "Tapped inductor
Vin s 0 2
Rs s a 200
Lmain a b 90u ic=10m
Ltap 0 b 10u
K1 Lmain Ltap -0.9999
Rload b 0 928
.tran 10n 1u uic
.meas tran low min v(b) from=0.5u
.meas tran high max v(b) from=0.5u
.meas tran rms_b rms v(b) from=0.5u
.end",
    );
    // The fast leakage mode has died out. The remaining decay agrees
    // with Gear and ngspice-47 to within 1 mV over the last 500 ns.
    let report = json::parse(&output(deck.run("sim", &["--json"])));
    let m = &report["runs"].array()[0]["measurements"];
    close(m["low"].number(), 0.03593, 0.001);
    close(m["high"].number(), 0.066, 0.001);
    close(m["rms_b"].number(), 0.05046, 0.001);
}

#[test]
fn nonlinear_ramp_outputs_are_resolved_with_an_unrelated_winding() {
    for (supply, gate, devices, expected) in [
        (
            2,
            1,
            "R1 s o 100\nS1 o 0 g 0 m\n.model m sw(vt=.5 vh=-0.2 ron=1 roff=100k)",
            0.0915,
        ),
        (
            3,
            3,
            "M1 o g 0 0 n w=10u l=1u
M2 o g s s p w=20u l=1u
.model n nmos(vto=.7 kp=100u lambda=.02)
.model p pmos(vto=-.7 kp=50u lambda=.02)",
            2.872,
        ),
    ] {
        let deck = Deck::new(&format!(
            "Memoryless stage driven by a ramp
Vs s 0 {supply}
Vg g 0 PULSE(0 {gate} 217n 20n 20n 150n 500n)
{devices}
R9 s x 50
L9 x 0 1u
.tran 5n 1u
.meas tran v225 find v(o) at=225n
.end"
        ));
        // Static divider and inverter voltages 40% of the way up the edge.
        for method in ["trap", "gear"] {
            close(measured_transient(&deck, method, "v225"), expected, 0.005);
        }
    }
}

#[test]
fn gear_resolves_a_memoryless_comparator_crossing() {
    let deck = Deck::new(
        "Comparator
Vin in 0 PWL(0 0 1u 1)
Bcmp out 0 V='0.5+0.5*tanh((v(in)-0.47)/0.005)'
Rl out 0 1k
.options reltol=1e-7
.tran 100n 1u
.meas tran tcross when v(out)=0.5 rise=1
.end",
    );
    close(measured_transient(&deck, "gear", "tcross"), 470e-9, 0.1e-9);
}

#[test]
fn short_time_windows_in_voltage_sources_and_resistors() {
    for source in [
        "B1 p 0 V='(time>3300n && time<3302n) ? 1 : 0'",
        "E1 p 0 VALUE={(3300n<time && 3302n>time) ? 1 : 0}",
        "Vs s 0 1\nB1 p 0 V='(time>=3300n && time<=3302n) ? v(s) : 0'",
    ] {
        let deck = Deck::new(&format!(
            "Charge delivered by a two-nanosecond window
{source}
Rp p 0 1
G1 0 q p 0 1m
C1 q 0 100p
R1 q 0 1t
.tran 50n 5u
.meas tran vend find v(q) at=5u
.end"
        ));
        // 1 mA for 2 ns into 100 pF.
        for method in ["trap", "gear", "be", "trbdf2"] {
            close(measured_transient(&deck, method, "vend"), 0.02, 1e-5);
        }
    }
    let deck = Deck::new(
        "Short load pulse
Vs s 0 1
Rs s o 10
C1 o 0 1n
RL o 0 R='(time>2.013u && time<2.053u) ? 10 : 1k'
.tran 50n 5u
.meas tran vmin min v(o)
.end",
    );
    // The divider approaches 0.5 V for eight time constants.
    for method in ["trap", "gear", "be", "trbdf2"] {
        close(measured_transient(&deck, method, "vmin"), 0.5, 0.001);
    }
}

#[test]
fn nonlinear_charge_does_not_mask_rc_error_after_source_corners() {
    for (source, cap, diode, time, expected) in [
        (
            "PWL(0 0 10u 0 10u 1)",
            "10p",
            "Vx x 0 1\nDz 0 x d",
            "10.01u",
            1. - (-1_f64).exp(),
        ),
        (
            "PULSE(0 1 10u 200n 200n 20u 50u)",
            "30p",
            "Dz 0 in d",
            "10.23u",
            1. - (30. / 200.) * (1. - (-200_f64 / 30.).exp()) * (-1_f64).exp(),
        ),
    ] {
        let deck = Deck::new(&format!(
            "RC with independent nonlinear charge
Vin in 0 {source}
Rz in z 1k
Cz z 0 {cap}
.model d D(is=1e-14 cjo=1p)
{diode}
.tran 2u 100u
.meas tran vz find v(z) at={time}
.end"
        ));
        // Evaluate the RC response one time constant after the edge ends.
        close(measured_transient(&deck, "trap", "vz"), expected, 0.003);
    }
}

#[test]
fn issue_2150_capacitor_current_monitor_follows_the_outgoing_ramp() {
    for resistance in [1., 1.0001] {
        let deck = Deck::new(&format!(
            "Capacitor current monitor
V1 in 0 PULSE(0 1.8 0.3n 0.1n 0.1n 1n 2n)
C1 in a 1f
R1 a 0 {resistance}k
C2 a 0 12f
B1 0 q I=ddt(12f*v(a))
R2 q 0 1k
.tran 10p 4n
.meas tran q310 find v(q) at=0.31n
.end"
        ));
        // The input ramp supplies 18 uA. The 12 fF plate takes 12/13
        // of the initial current and decays with the R1 * 13 fF pole.
        let expected = 18e-3 * (12. / 13.) * (-10e-12_f64 / (resistance * 13e-12)).exp();
        for method in ["trap", "gear", "be", "trbdf2"] {
            let tol = if method == "be" { 5e-5 } else { 1e-5 };
            close(measured_transient(&deck, method, "q310"), expected, tol);
        }
    }
}

#[test]
fn issue_2151_driven_gates_preserve_the_extracted_rc_loads() {
    let deck = Deck::new(
        "Coupled RC loads on an ideal supply
.model nm nmos level=54 vth0=0.4 toxe=2.2n
.model pm pmos level=54 vth0=-0.4 toxe=2.3n
Vs vs 0 1.2
Vi in 0 PULSE(0 1.2 0.1n 40p 40p 0.9n 2n)
MP0 n0 in vs vs pm w=2u l=0.1u
MP1 n1 n0 vs vs pm w=2u l=0.1u
MP2 n2 in vs vs pm w=2u l=0.1u
MP3 n3 n2 vs vs pm w=2u l=0.1u
MP4 n4 n3 vs vs pm w=2u l=0.1u
Rn4_0 n4_0 n4 21.9
Rn4_1 n4_1 n4_0 262.1
MN5 n5 n0 0 0 nm w=1u l=0.1u
MN6 n6 n0 0 0 nm w=1u l=0.1u
Rn6_0 n6_0 n6 11.44
Cn6_0 n6_0 n5 9.157e-17
Rn6_1 n6_1 n6_0 1.795
Rn6_2 n6_2 n6_1 4.767
Cn6_2 n6_2 n5 1.185e-16
MP7 n7 n2 vs vs pm w=2u l=0.1u
.tran 20p 0.3n
.meas tran v7 find v(n7) at=0.28n
.end",
    );
    // ngspice-47, with the same ideal supply.
    for method in ["trap", "gear", "be", "trbdf2"] {
        close(measured_transient(&deck, method, "v7"), 1.32392, 0.0005);
    }
}

#[test]
fn issue_2152_diffusion_only_buck_with_esr_or_diode_probe() {
    for (diode, load, expected) in [
        ("D1 0 sw dm", "C1 out e 10u\nResr e 0 10m", 3.4398),
        ("D1 0 k dm\nVm k sw 0", "C1 out 0 10u", 3.4619),
    ] {
        let deck = Deck::new(&format!(
            "Buck with a diffusion-only diode
Vin in 0 5
Vg g 0 PULSE(0 1 0 10n 10n 0.5u 1u)
.model sw SW(VT=0.5 VH=0.1 RON=0.1 ROFF=1meg)
S1 in sw g 0 sw
{diode}
.model dm D(IS=1e-12 RS=20m TT=5n)
L1 sw out 10u
{load}
RL out 0 5
.tran 20n 40u
.meas tran x AVG v(out) FROM=30u TO=40u
.end"
        ));
        // Same ngspice-47 reference and first-order allowance as the bare buck.
        for method in ["trap", "gear", "be", "trbdf2"] {
            let tol = if method == "be" { 0.005 } else { 0.0005 };
            close(measured_transient(&deck, method, "x"), expected, tol);
        }
    }
}

#[test]
fn issue_2153_switching_windings_with_static_diodes() {
    let circuit = |k: f64, rs: f64| {
        format!(
            "Flyback with a coupled secondary
Vin in 0 12
L1 in sw 20u
L2 0 s 5u
K1 L1 L2 {k}
S1 sw 0 g 0 sm
.model sm sw vt=2.5 vh=0.5 ron=50m roff=1meg
Vg g 0 PULSE(0 5 0 10n 10n 2u 5u)
D1 s out dm
.model dm d is=1e-9 rs={rs}
Co out 0 22u
RL out 0 5"
        )
    };
    let flyback = Deck::new(&format!(
        "{}
.tran 20n 200u
.meas tran p avg v(out) from=150u to=200u
.end",
        circuit(0.98, 0.)
    ));
    // With the secondary blocking, Vs = -K * sqrt(L2/L1) * (12 - Vsw).
    // Check both the dependent flux rows and the private anode behind RS.
    for (k, rs) in [(1., 0.), (0.98, 0.05)] {
        let deck = Deck::new(&format!(
            "{}
.tran 20n 30n
.meas tran vs find v(s) at=20n
.end",
            circuit(k, rs)
        ));
        for method in ["trap", "gear", "be", "trbdf2"] {
            close(measured_transient(&deck, method, "vs"), -6. * k, 0.001);
        }
    }
    let clamp = Deck::new(
        "Low-side clamp with lead inductance
Vbus bus 0 12
S1 dr 0 g 0 sm
.model sm sw vt=2.5 vh=0 ron=10m roff=10meg
Vg g 0 PULSE(0 5 0.2u 5n 5n 1.7u 3.8u)
Cd dr 0 300p
Ld dr dx 16n
L1 bus dx 6.4u
D1 dx bus dm
.model dm d is=1e-12
.tran 60n 30u
.meas tran p avg v(dr)
.end",
    );
    for method in ["trap", "gear", "be", "trbdf2"] {
        // Flyback mean from ngspice-47.
        let tol = if method == "be" { 0.015 } else { 0.001 };
        close(measured_transient(&flyback, method, "p"), 3.771, tol);
        // Independent 2 ps trapezoidal integration of the two winding
        // currents and Cd, solving I(D1) = I(L1) + I(Ld) at each step.
        // Halving the step from 10 ps to 5 ps moves the mean by 44 uV.
        close(measured_transient(&clamp, method, "p"), 7.0585, 0.02);
    }
}

// Read the first rise arc from the serialized one-point Liberty table (ns).
fn liberty_rise_ps(deck: &Deck, spec: &str) -> f64 {
    deck.write("cell.toml", spec);
    let r = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&deck.0)
        .args([
            "char",
            "--liberty",
            "cell.toml",
            "--out",
            "cell.lib",
            "--threads",
            "4",
        ])
        .output()
        .unwrap();
    assert!(r.status.success(), "{r:?}");
    let lib = fs::read_to_string(deck.0.join("cell.lib")).unwrap();
    1e3 * lib
        .split_once("cell_rise (delay) { values (\"")
        .unwrap()
        .1
        .split_once('"')
        .unwrap()
        .0
        .parse::<f64>()
        .unwrap()
}

#[test]
fn issue_929_latch_ammeter_and_clock_corner_preserve_charge_in_both_card_orders() {
    let latch = include_str!("../../../../tests/fixtures/issues/929/latch.sp");
    let mut reversed: Vec<_> = latch.lines().collect();
    reversed[3..13].reverse();
    for cell in [latch, &reversed.join("\n")] {
        let sim = Deck::new(&cell.replace(
            ".end",
            "\
Vdd vdd 0 1
Vd d 0 0
Vc clk 0 pwl(0 0 266.667p 0 333.333p 1 566.667p 1 633.333p 0)
Vm q qc 0
CL qc 0 1f
.tran 1p 1.5n
.meas tran held FIND v(q) AT=1n
.end",
        ));
        for method in ["be", "trbdf2"] {
            close(measured_transient(&sim, method, "held"), 0., 1e-7);
        }
    }
    let deck = Deck::new("");
    deck.write("latch.sp", latch);
    let spec = include_str!("../../../../tests/fixtures/issues/929/latch.toml");
    // ngspice-47 clock-to-Q with a 33.333 ps full ramp and a 10 fF load.
    close(liberty_rise_ps(&deck, spec), 29.0345, 0.1);
}

#[test]
fn issue_970_coupled_diode_and_macro_supply_currents_follow_plate_charge() {
    let deck = Deck::new(include_str!(
        "../../../../tests/fixtures/issues/970/clamp.sp"
    ));
    // ngspice-47 Gear, reltol=1e-5. Allow 0.15 mV for first-order BE.
    for (method, tol) in [("be", 1.5e-4), ("trbdf2", 1e-6)] {
        close(measured_transient(&deck, method, "x"), -0.0826354, tol);
    }
    deck.write(
        "mac.sp",
        include_str!("../../../../tests/fixtures/issues/970/mac.sp"),
    );
    let spec = include_str!("../../../../tests/fixtures/issues/970/mac.toml");
    // ngspice-47 with a 50 ps full ramp and the 3 fF plate on the 0.8 V rail.
    close(liberty_rise_ps(&deck, spec), 28.259, 0.1);
}

#[test]
fn issue_1156_unloaded_sum_allows_the_carry_to_switch() {
    let ha = include_str!("../../../../tests/fixtures/issues/1156/ha.sp");
    let deck = Deck::new(ha);
    deck.write(
        "cell.inc",
        include_str!("../../../../tests/fixtures/issues/1156/cell.inc"),
    );
    // ngspice-47 gives 134.092 ps, with the input crossing at 100 ps.
    for method in ["trap", "gear", "be", "trbdf2"] {
        close(
            measured_transient(&deck, method, "td"),
            134.092e-12,
            0.2e-12,
        );
    }
    deck.write(
        "cell.sp",
        include_str!("../../../../tests/fixtures/issues/1156/cell.sp"),
    );
    let spec = include_str!("../../../../tests/fixtures/issues/1156/ha.toml");
    close(liberty_rise_ps(&deck, spec), 34.092, 0.2);
}

#[test]
fn issue_1166_schmitt_timing_resolves_regeneration_even_on_a_coarse_print_grid() {
    let source = include_str!("../../../../tests/fixtures/issues/1166/schmitt.sp");
    for (src, nominal_ns) in [
        (source.to_owned(), 664.6),
        (source.replace(".tran 1n", ".tran 10n"), 664.6),
        (
            source.replace("0 10f", "0 100f").replace("0 5f", "0 20f"),
            666.9,
        ),
    ] {
        let deck = Deck::new(&src.replace(".tran ", ".option method=trbdf2\n.tran "));
        let sample = |workers| {
            output(deck.run(
                "tranmatch",
                &[
                    "--probe",
                    "v(b)",
                    "--threshold",
                    "0.9",
                    "--direction",
                    "rising",
                    "--threads",
                    workers,
                ],
            ))
        };
        let csv = sample("1");
        assert_eq!(csv, sample("4"));
        let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
        // 500 MC draws (seed 1) give 664.56 ns and 1.66 ns on the first deck.
        // The slow-ramp estimate is 0.5 us * sigma(R1) / R2 for both loads.
        close(row[1].parse().unwrap(), nominal_ns * 1e-9, 0.3e-9);
        close(row[3].parse().unwrap(), 0.5e-6 * 100. / 30000., 0.06e-9);
    }
}

#[test]
fn issue_1516_capacitor_draw_has_no_bsim4_bias_shift() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        return;
    }
    let deck = Deck::new("two-stage Miller op amp in unity feedback
.model nch nmos level=54 toxe=4.1n vth0=0.42 k1=0.55 k2=0.01 lpe0=0 xj=0.1u ngate=1e20 u0=0.035 vsat=9e4
.model pch pmos level=54 toxe=4.1n vth0=-0.42 k1=0.55 k2=0.01 lpe0=0 xj=0.1u ngate=1e20 u0=0.0095 vsat=7e4
Vdd vdd 0 1.5
Vin inp 0 0.9
Mb1 vbn vbn 0 0 nch w=4u l=1u
Mb2 vbp vbn sr 0 nch w=4u l=1u m=4
Rb sr 0 4k
Mb3 vbn vbp vdd vdd pch w=10u l=1u
Mb4 vbp vbp vdd vdd pch w=10u l=1u
M1 x1 inm tail vdd pch w=20u l=0.5u m=2
M2 x2 inp tail vdd pch w=20u l=0.5u m=2
M3 x1 x1 0 0 nch w=5u l=0.5u m=2
M4 x2 x1 0 0 nch w=5u l=0.5u m=2
M5 tail vbp vdd vdd pch w=10u l=1u m=4
M6 out x2 0 0 nch w=10u l=0.5u m=8
M7 out vbp vdd vdd pch w=10u l=1u m=16
Rz x2 zz 800
Cc zz out 1p
CL out 0 {2p*(1+agauss(0,0.01,1))}
RL out 0 100k
Vprobe out inm 0
.stb Vprobe dec 50 1k 10g
.end");
    let csv = output(deck.run_exact("stbmatch", &["--osdi", lib.to_str().unwrap()]));
    // Central differences of Tian margins with CL = 1.98 and 2.02 pF.
    for (name, value, sigma) in [
        ("unity_gain_hz", 50.34e6, 14e3),
        ("phase_margin_deg", 80.02, 0.087),
    ] {
        let row = csv
            .lines()
            .find(|r| r.starts_with(&format!("\"{name}\",")))
            .unwrap();
        let fields: Vec<_> = row.split(',').collect();
        close(fields[1].parse().unwrap(), value, value * 2e-4);
        close(fields[2].parse().unwrap(), sigma, sigma * 0.01);
    }
}

#[test]
fn mixed_bsim4_mismatch_matches_spice_model_and_instance_draws() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        return;
    }
    let deck = Deck::new("");
    for (width, threshold) in [("5u", "{0.45+dv}"), ("{5u+dv*1u}", "0.45")] {
        let mos = format!(
            ".param dv=agauss(0,0.01,1)
M1 out g 0 0 nm w={width} l=0.5u
.model nm nmos level=54 version=4.8 toxe=4n vth0={threshold} u0=0.04 k1=0.5 k2=0"
        );
        deck.write(
            "test.sp",
            &format!("amp\nVdd vdd 0 1.8\nVg g 0 dc 0.7 ac 1\nR1 vdd out 2k\n{mos}\n.end"),
        );
        deck.write(
            "amp.scs",
            &format!(
                "simulator lang=spectre
Vdd (vdd 0) vsource dc=1.8
Vg (g 0) vsource dc=0.7 mag=1
R1 (vdd out) resistor r=2k
simulator lang=spice
{mos}"
            ),
        );
        for mode in ["dcmatch", "acmatch"] {
            let mut args = vec!["--osdi", lib.to_str().unwrap(), "--probe", "v(out)"];
            if mode == "acmatch" {
                args.extend(["--start", "1k"]);
            }
            let reference = output(deck.run(mode, &args));
            let slope = reference.lines().nth(1).unwrap().split(',').nth(4).unwrap();
            assert!(slope.parse::<f64>().unwrap().abs() > 1e-5);
            assert_eq!(output(deck.run_netlist("amp.scs", mode, &args)), reference);
        }
    }
}

#[test]
fn issue_1188_off_bsim4_switch_preserves_ac_sensitivity_and_mismatch() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        return;
    }
    let deck = Deck::new("");
    let run = |src: &str, mode: &str| {
        deck.write("test.sp", src);
        let solve = |workers| {
            let mut args = vec!["--osdi", lib.to_str().unwrap(), "--threads", workers];
            if mode != "sens" {
                args.extend(["--probe", "v(out)"]);
            }
            output(deck.run(mode, &args))
        };
        let csv = solve("1");
        assert_eq!(csv, solve("4"));
        let line = csv
            .lines()
            .skip(1)
            .find(|line| mode != "sens" || line.contains(",\"rd\","))
            .unwrap();
        let col = match mode {
            "sens" => 3,
            "acmatch" => 4,
            _ => 1,
        };
        let fields: Vec<_> = line.split(',').collect();
        [col, col + 1].map(|i| fields[i].parse::<f64>().unwrap())
    };
    let amp = include_str!("../../../../tests/fixtures/issues/1188/amp.sp");
    for freq in ["10k", "1meg", "100meg"] {
        let source = amp.replace("1meg", freq);
        let ac = source.replace(".sens v(out) ac", ".ac");
        let derivative = run(&source, "sens");
        let draw = run(&ac.replace("out 10k", "out {agauss(10k,100,1)}"), "acmatch");
        let low = run(&ac.replace("out 10k", "out 9990"), "ac");
        let high = run(&ac.replace("out 10k", "out 10010"), "ac");
        for i in 0..2 {
            let fd = (high[i] - low[i]) / 20.;
            close(derivative[i], fd, 1e-5 * fd.abs());
            close(draw[i], 100. * derivative[i], 1e-8 * draw[i].abs());
        }
    }
    // A series conductance in the noise model can mask the much
    // weaker channel derivative on the internal drain diagonal.
    let pair = include_str!("../../../../tests/fixtures/issues/1188/pair.sp");
    let derivative = run(pair, "sens");
    let ac = pair.replace(".sens v(out) ac", ".ac");
    let low = run(&ac.replace("out 10k", "out 9900"), "ac");
    let high = run(&ac.replace("out 10k", "out 10100"), "ac");
    for i in 0..2 {
        close(derivative[i], (high[i] - low[i]) / 200., 5e-11);
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1281_bsim_setup_temperature_matches_global_in_mismatch_and_noise() {
    let source = include_str!("../../../../tests/fixtures/issues/1281/temp.sp");
    let deck = Deck::new(source);
    compile_issue_model(&deck, "1281/sq.va");
    let run = |input: &str, mode: &str| {
        let src = match mode {
            "acmatch" => input
                .replace("g 0 0.6", "g 0 0.6 ac 1")
                .replace(".op", ".ac dec 1 1k 1meg"),
            "tranmatch" => input
                .replace("g 0 0.6", "g 0 pwl(0 0.4 1n 0.8)")
                .replace(".op", ".tran 10p 2n"),
            // Hold the resistor noise temperature constant too. Changing
            // the global temperature changes 4kT/R even for zero TC.
            "sim" => input
                .replace(" delvto={dv}", "")
                .replace(".param dv=agauss(0,2m,1)", "")
                .replace("out 5k", "out 5k temp=27")
                .replace(".op", ".tran 0.1n 5n"),
            _ => input.to_owned(),
        };
        deck.write("test.sp", &src);
        let solve = |threads| {
            let mut args = vec![
                "--osdi",
                "model.osdi",
                "--probe",
                "v(out)",
                "--threads",
                threads,
            ];
            match mode {
                "tranmatch" => args.extend(["--threshold", "1.1"]),
                "sim" => args.extend(["--noise-fmax", "10g"]),
                _ => {}
            }
            output(deck.run(mode, &args))
        };
        let csv = solve("1");
        assert_eq!(csv, solve("4"));
        csv
    };
    let global = source
        .replace(" temp=60", "")
        .replace(".op", ".temp 60\n.op");
    for mode in ["dcmatch", "acmatch", "tranmatch", "sim"] {
        let reference = run(&global, mode);
        for local in [
            source.to_owned(),
            source.replace("temp=60 delvto={dv}", "delvto={dv} dtemp=33"),
            // Explicit BSIM TEMP overrides DTEMP in either order.
            source.replace("temp=60", "dtemp=10 temp=60"),
            source.replace("temp=60", "temp=60 dtemp=10"),
        ] {
            assert_eq!(run(&local, mode), reference, "{mode}");
        }
        let fields: Vec<_> = reference.lines().last().unwrap().split(',').collect();
        let value = |i: usize| fields[i].parse::<f64>().unwrap();
        match mode {
            "dcmatch" => {
                // Implicit derivative of (1.2 - v)/5k = 1m * u² * v/(1+v).
                let (v, u) = (value(1), 0.233_f64);
                close(v, 1.06030491617, 1e-10);
                let sigma = 0.002 * 2. * u * v / (1. + v) / (0.2 + (u / (1. + v)).powi(2));
                close(value(3), sigma, 1e-10);
                let hot = run(
                    &source.replace("temp=60 delvto={dv}", "temp={60+dv*1000}"),
                    mode,
                );
                let sensitivity = hot.lines().nth(1).unwrap().split(',').nth(4).unwrap();
                close(sensitivity.parse().unwrap(), -sigma, 1e-10);
            }
            "acmatch" => close(value(4), 0.00720008, 1e-8),
            "tranmatch" => close(value(3), 0.002 / 0.4 * 1e-9, 1e-16),
            _ => assert!((value(1) - 1.06030491617).abs() > 1e-5),
        }
    }
}

#[test]
fn issue_1260_tied_bsim4_plates_match_split_gate_and_leakage() {
    let source = include_str!("../../../../tests/fixtures/issues/1260/tied.sp");
    let deck = Deck::new(source);
    let measure = |src: &str, cmd: &str| {
        deck.write("test.sp", src);
        let solve = |threads| {
            let mut args = vec!["--threads", threads];
            if cmd == "ac" {
                args.extend(["--probe", "v(out)"]);
            }
            output(deck.run(cmd, &args))
        };
        let csv = solve("1");
        assert_eq!(csv, solve("4"));
        csv
    };
    let voltage = |src: &str| {
        let csv = measure(src, "op");
        let mut lines = csv.lines();
        let col = lines
            .next()
            .unwrap()
            .split(',')
            .position(|s| s == "v(out)")
            .unwrap();
        lines
            .next()
            .unwrap()
            .split(',')
            .nth(col)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    // ngspice-47 gives 1.82485 pA through 1 kOhm.
    close(voltage(source), 1.8 - 1.82485e-9, 1e-14);
    for (model, common) in [
        (source.to_owned(), "0"),
        (
            source
                .replace("54", "14")
                .replace("out 0 0 0", "out b b b")
                .replace("R1", "Vb b 0 0.3\nR1"),
            "b",
        ),
        (
            source
                .replace("R1 in", "R1 0")
                .replace("out 0 0 0", "out in in in")
                .replace("nmos", "pmos")
                .replace("vth0=0.5", "vth0=-0.5"),
            "in",
        ),
    ] {
        let split = model.replace(
            &format!("M1 out {common} "),
            &format!("Vg g {common} 0\nM1 out g "),
        );
        close(voltage(&model), voltage(&split), 1e-14);
        let ac = |src: &str| {
            measure(
                &src.replace("0 1.8", "0 1.8 ac 1")
                    .replace(".op", ".ac lin 2 1g 10g"),
                "ac",
            )
        };
        let (a, b) = (ac(&model), ac(&split));
        assert_eq!(a.lines().count(), 3);
        for (lhs, rhs) in a.lines().skip(1).zip(b.lines().skip(1)) {
            let phasor = |line: &str| {
                let mut fields = line.split(',').skip(1);
                [0, 1].map(|_| fields.next().unwrap().parse::<f64>().unwrap())
            };
            let actual = phasor(lhs);
            assert!(actual[1].abs() > 0.01);
            for (v, expected) in actual.into_iter().zip(phasor(rhs)) {
                close(v, expected, 1e-13);
            }
        }
    }
}

#[test]
fn issue_1281_bsim4_ecl_hot_device_sigma_matches_drain_current_slope() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !lib.is_file() {
        return;
    }
    let source = include_str!("../../../../tests/fixtures/issues/1281/temp.sp");
    let deck = Deck::new(source);
    let lib = lib.to_str().unwrap();
    let field = |csv: &str, name: &str| {
        let mut lines = csv.lines();
        let col = lines
            .next()
            .unwrap()
            .split(',')
            .position(|s| s == name)
            .unwrap();
        lines
            .next()
            .unwrap()
            .split(',')
            .nth(col)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    // A 2 mV threshold sigma equals the span of this centered difference.
    let id = |dv| {
        field(
            &output(deck.run("op", &["--set", dv, "--osdi", lib])),
            "id_A",
        )
    };
    let expected = 5000. * (id("dv=-1m") - id("dv=1m"));
    close(expected, 0.00296667, 1e-7);
    let mismatch = |src: &str, threads| {
        deck.write("test.sp", src);
        output(deck.run(
            "dcmatch",
            &["--osdi", lib, "--probe", "v(out)", "--threads", threads],
        ))
    };
    let local = mismatch(source, "1");
    assert_eq!(local, mismatch(source, "4"));
    close(field(&local, "sigma"), expected, 1e-7);
    // This descriptor has its own dtemp slot. Do not apply it twice.
    let global = source
        .replace(" temp=60", "")
        .replace(".op", ".temp 60\n.op");
    assert_eq!(local, mismatch(&global, "1"));
    assert_eq!(local, mismatch(&source.replace("temp=60", "dtemp=33"), "4"));
}

// Compare all round-trippable solver samples, including signs of zero.
fn deterministic_csv(deck: &Deck, cmd: &str, args: &[&str]) -> String {
    let run = |threads: &str| {
        output(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&deck.0)
                .env("RAYON_NUM_THREADS", threads)
                .args([cmd, "--netlist", "test.sp", "--threads", threads])
                .args(args)
                .output()
                .unwrap(),
        )
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    serial
}

#[test]
fn issue_2066_series_elements_share_the_selected_include_scope() {
    let includes = ".include c1.inc\n.include c2.inc";
    let omega = std::f64::consts::TAU * 1e5;
    for body in [
        format!("X1 i o decap\n.subckt decap i o\n{includes}\n.ends"),
        format!(".param q=1\n.if (q==1)\n{includes}\n.endif"),
    ] {
        let deck = Deck::new(&format!(
            "split filter\nV1 i 0 1 ac 1\nR1 i o 1k\n{body}\n.ac lin 1 100k 100k"
        ));
        deck.write("c1.inc", "C1 i 0 1n Rser=10\n");
        for (load, x) in [
            ("C2 o 0 2n", 1. / (omega * 2e-9)),
            ("L2 o 0 1m", omega * 1e-3),
        ] {
            deck.write("c2.inc", &format!("{load} Rser=20\n"));
            let csv = deterministic_csv(&deck, "ac", &["--probe", "v(o)"]);
            let row = csv.lines().nth(1).unwrap();
            let magnitude = row.split(',').nth(3).unwrap().parse().unwrap();
            close(magnitude, 20_f64.hypot(x) / 1020_f64.hypot(x), 1e-12);
        }
    }
}

#[test]
fn issue_2066_inline_series_nodes_are_private_to_each_instance() {
    let deck = Deck::new("");
    let simulate = |elements| {
        deck.write(
            "test.sp",
            &format!(
                "two filters
Va a 0 ac 1
Vb b 0 ac 2
Xa a filter
Xb b filter
.subckt filter p
{elements}
.ends
.ac dec 1 10k 1meg"
            ),
        );
        deterministic_csv(&deck, "ac", &["--probe", "i(va),i(vb)"])
    };
    assert_eq!(
        simulate("C1 p mid 1n Rser=10\nL1 mid 0 1m Rser=20"),
        simulate("Rc p x 10\nC1 x mid 1n\nRl mid y 20\nL1 y 0 1m")
    );
}

#[test]
fn issue_2066_spectre_series_elements_preserve_scoped_operands() {
    let deck = Deck::new("");
    let simulate = |device, startup| {
        deck.write(
            "test.sp",
            &format!(
                "simulator lang=spectre
R1 (i 0) resistor r=800
simulator lang=spice
{device}
.tran 1n 10n {startup}"
            ),
        );
        deterministic_csv(&deck, "sim", &["--probe", "v(i)"])
    };
    assert_eq!(
        simulate("V1 i 0 PAT(1 0 0 1n 1n 5n b10) Rser=100", ""),
        simulate("Rs i x 100\nV1 x 0 PAT(1 0 0 1n 1n 5n b10)", "")
    );
    assert_eq!(
        simulate("I1 0 i 1m\nL1 i 0 1u Rser=100 m=2 ic=0.1m", "uic"),
        // The generated series node sorts before i.
        simulate("I1 0 i 1m\nRs i a 100 m=2\nL1 a 0 1u m=2 ic=0.1m", "uic")
    );
}

#[test]
fn issue_2067_extraction_binds_external_pins_before_parasitic_expansion() {
    let deck = Deck::new("");
    let probe = ["--probe", "i(v1)"];
    let host = "extracted load\nV1 i 0 ac 1\n.ac dec 1 1meg 100meg";
    let spice = format!("{host}\nR1 i o 100");
    let embedded = "simulator lang=spice\nV1 i 0 ac 1\n.ac dec 1 1meg 100meg\nR1 i o 100";
    let mixed = "simulator lang=spectre
V1 (i 0) vsource mag=1
R1 (i o) resistor r=100
simulator lang=spice
.ac dec 1 1meg 100meg";
    let phasors = |csv: String| {
        csv.lines()
            .skip(1)
            .map(|row| {
                let mut fields = row.split(',').skip(1);
                [(); 2].map(|_| fields.next().unwrap().parse::<f64>().unwrap())
            })
            .collect::<Vec<_>>()
    };
    for (name, value) in [("C1", "10p"), ("L1", "10u")] {
        deck.write(
            "w.dspf",
            &format!(
                "*|NET o 0
*|I (R1:2 R1 2 X 0 0 0)
*|I ({name}:1 {name} 1 X 0 0 0)
Rw R1:2 {name}:1 400"
            ),
        );
        deck.write(
            "w.spef",
            &format!(
                "*DIVIDER /
*DELIMITER :
*R_UNIT 1 OHM
*D_NET o 0
*CONN
*I R1:n I
*I {name}:p I
*RES
1 R1:n {name}:p 400
*END"
            ),
        );
        for (options, load) in [
            ("Rser=1", format!("{name} o x {value}\nRs x 0 1")),
            ("Rpar=100k", format!("{name} o 0 {value}\nRp o 0 100k")),
            ("Cpar=1p", format!("{name} o 0 {value}\nCp o 0 1p")),
            (
                "Rser=1 Rpar=100k Cpar=1p",
                format!("{name} o x {value}\nRs x 0 1\nRp o 0 100k\nCp o 0 1p"),
            ),
        ] {
            deck.write(
                "test.sp",
                &format!("{host}\nR1 i a 100\nRw a o 400\n{load}"),
            );
            let reference = phasors(output(deck.run("ac", &probe)));
            assert_eq!(reference.len(), 3);
            for (source, path) in [
                (spice.as_str(), "w.dspf"),
                (spice.as_str(), "w.spef"),
                (embedded, "w.dspf"),
                (mixed, "w.dspf"),
            ] {
                deck.write(
                    "test.sp",
                    &format!("{source}\n{name} o 0 {value} {options}"),
                );
                let actual = phasors(deterministic_csv(
                    &deck,
                    "ac",
                    &["--probe", "i(v1)", "--parasitics", path],
                ));
                assert_eq!(actual.len(), reference.len());
                for (value, expected) in actual.iter().flatten().zip(reference.iter().flatten()) {
                    close(*value, *expected, 1e-14);
                }
            }
        }
    }
}

#[test]
fn issue_2067_both_taps_follow_the_included_winding() {
    let deck = Deck::new(
        "winding
V1 i 0 1
R1 i o 100
X1 o ret cell
R2 ret 0 100
.subckt cell p n
.include load.inc
.ends",
    );
    deck.write("load.inc", "L1 p n 1u Rser=100 Rpar=100 Cpar=10p");
    deck.write(
        "both.dspf",
        "*|DIVIDER /
*|NET o 0
*|I (a R1 2 X 0 0 0)
*|I (b X1/L1 1 X 0 0 0)
Rw1 a b 400
*|NET ret 0
*|I (c X1/L1 2 X 0 0 0)
*|I (d R2 1 X 0 0 0)
Rw2 c d 350",
    );
    let args = ["--parasitics", "both.dspf", "--probe", "i(v1)"];
    let csv = deterministic_csv(&deck, "dc", &args);
    // 750 ohms of wire, 200 of load and 100 || 100 at DC.
    close(csv.lines().nth(1).unwrap().parse().unwrap(), -0.001, 1e-14);
    deck.write("load.inc", "L1 p wrong 1u Rser=100");
    let bad = deck.run("dc", &args);
    assert_eq!(bad.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&bad.stderr).contains("x1.l1:2 belongs to ret"));
}

#[test]
fn issue_2067_only_the_voltage_source_owns_its_file_waveform() {
    let deck = Deck::new("file drive\nV1 i 0 PWL FILE=w.txt Rser=100\nR1 i 0 800\n.tran 100u 1m");
    deck.write("w.txt", "0 1\n1m 3");
    deck.write(
        "pins.dspf",
        "*|NET i 0\n*|I (drive V1 1 X 0 0 0)\n*|I (load R1 1 X 0 0 0)\nRw drive load 100",
    );
    let csv = deterministic_csv(
        &deck,
        "sim",
        &["--parasitics", "pins.dspf", "--probe", "v(load)"],
    );
    let (_, voltage) = csv.lines().last().unwrap().split_once(',').unwrap();
    close(voltage.parse().unwrap(), 2.4, 1e-12);
}

// Ramp the applied power from zero to 1 W over one thermal time constant.
// For R = 10 K/W, the temperature rise at that instant is 10/e K.
fn check_thermal_ramp(deck: &Deck, model: &str, tau: &str, step: &str, max_step: &str) {
    deck.write(
        "test.sp",
        &format!(
            "thermal ramp
I1 0 a PWL(0 0 {tau} 1)
N1 a 0 m
.model m {model}
.tran {step} {tau} 0 {max_step}"
        ),
    );
    let csv = deterministic_csv(deck, "sim", &["--osdi", "model.osdi", "--probe", "v(a)"]);
    let (_, rise) = csv.lines().last().unwrap().split_once(',').unwrap();
    close(rise.parse().unwrap(), 10. / std::f64::consts::E, 1e-4);
}

#[test]
fn issue_2070_osdi_thermal_transient_is_thread_invariant() {
    let deck = Deck::new("");
    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    // REQUIRED_R supplies a reactive term q = 1 ps * i.
    native::compile(
        &source,
        &deck.0.join("model.osdi"),
        &[
            r#"-DMOCK_POTENTIAL_UNITS="K""#,
            r#"-DMOCK_FLOW_UNITS="W""#,
            "-DREQUIRED_R",
        ],
    );
    check_thermal_ramp(&deck, "resistor resistance=10", "1p", "100f", "1f");
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_2070_non_electrical_modules_contribute_their_own_flow_laws() {
    let deck = Deck::new("");
    deck.write(
        "loads.va",
        r#"`include "disciplines.vams"
module rth(a,b);
    inout a,b; thermal a,b;
    analog Pwr(a,b) <+ Temp(a,b)/10 + ddt(1e-3*Temp(a,b));
endmodule
module heater(p,n,t,g);
    inout p,n,t,g; electrical p,n; thermal t,g;
    analog begin
        V(p,n) <+ I(p,n)*(1 + 0.01*Temp(t,g));
        Pwr(t,g) <+ -V(p,n)*I(p,n);
    end
endmodule
module mag(a,b);
    inout a,b; magnetic a,b;
    analog Phi(a,b) <+ MMF(a,b)/2;
endmodule
module rot(a,b);
    inout a,b; rotational_omega a,b;
    analog Tau(a,b) <+ 2*Omega(a,b);
endmodule
"#,
    );
    compile_osdi_fixture(&deck, &deck.0.join("loads.va"));
    check_thermal_ramp(&deck, "rth", "10m", "1m", "10u");
    for (load, input, expected) in [
        (
            "rth",
            "V1 i 0 1\nN1 i 0 a 0 mh\n.model mh heater",
            50. * (1.4_f64.sqrt() - 1.),
        ),
        ("mag", "I1 0 a 1", 2.),
        ("rot", "I1 0 a 1", 0.5),
    ] {
        deck.write(
            "test.sp",
            &format!("one load\n{input}\nN2 a 0 m\n.model m {load}\n.op"),
        );
        let csv = deterministic_csv(&deck, "dc", &["--osdi", "model.osdi", "--probe", "v(a)"]);
        close(csv.lines().nth(1).unwrap().parse().unwrap(), expected, 1e-7);
    }
}

#[test]
fn issue_2079_file_source_current_controls_match_inline_waveforms() {
    let deck = Deck::new("");
    deck.write("w.txt", "0 1\n1m 3\n");
    for (control, first, last) in [
        ("f1 (0 y) cccs gain=-1 probe=v1", 1.2, 3.),
        ("h1 (y 0) ccvs rm=1k probe=v1", -1.2, -3.),
        (
            "simulator lang=spice\nF1 0 y v1 -1\nsimulator lang=spectre",
            1.2,
            3.,
        ),
        (
            "simulator lang=spice\nH1 y 0 v1 1k\nsimulator lang=spectre",
            -1.2,
            -3.,
        ),
        (
            "simulator lang=spice
Vdd supply 0 1
W1 supply y v1 gate
.model gate CSW(ron=1k roff=9k it=-2m ih=0.1m)
simulator lang=spectre",
            0.5,
            0.1,
        ),
    ] {
        // File sources are registered after native devices. Use a forward
        // reference so the inline control has the same matrix ordering.
        let simulate = |wave| {
            deck.write(
                "test.sp",
                &format!(
                    "simulator lang=spectre
r1 (in 0) resistor r=1k
{control}
ry (y 0) resistor r=1k
v1 (in 0) vsource type=pwl {wave}
t tran stop=1m step=100u"
                ),
            );
            deterministic_csv(&deck, "sim", &["--probe", "v(y)"])
        };
        let csv = simulate("file=\"w.txt\"");
        assert_eq!(csv, simulate("wave=[0 1 1m 3]"));
        let voltage = |row: &str| row.split_once(',').unwrap().1.parse().unwrap();
        close(voltage(csv.lines().nth(1).unwrap()), first, 1e-12);
        close(voltage(csv.lines().last().unwrap()), last, 1e-12);
    }
}

fn check_uic_voltage(deck: &Deck, args: &[&str], expected: f64, tolerance: f64) {
    let sample = |workers| {
        let result = deck.run("sim", &[args, &["--threads", workers]].concat());
        let log = String::from_utf8_lossy(&result.stderr);
        assert!(result.status.success(), "{log}");
        let v = log
            .lines()
            .find_map(|line| line.strip_prefix("sample = "))
            .unwrap_or_else(|| panic!("{log}"))
            .parse::<f64>()
            .unwrap();
        close(v, expected, tolerance);
        (v.to_bits(), result.stdout)
    };
    let serial = sample("1");
    for workers in ["4", "8"] {
        assert_eq!(serial, sample(workers));
    }
}

#[test]
fn issue_1455_uic_transfers_source_charge_through_current_controls() {
    // A unity mirror copies 1 pC into 2 pF before the 2 us decay.
    for (sense, mirror, initial) in [
        ("VS in a 0\nC1 a 0 1p", "F1 0 b VS 1", 0.5),
        ("VS in a 0\nC1 a 0 1p", "B1 0 b I=i(VS)", 0.5),
        ("C1 in 0 1p", "F1 0 b V1 -1", 0.5),
        ("VS in a 0\nC1 a 0 1p ic=0.25", "F1 0 b VS -2", -0.75),
    ] {
        let deck = Deck::new(&format!(
            "mirror
V1 in 0 1
{sense}
{mirror}
C2 b 0 2p
R2 b 0 1meg
.tran 1n 100n uic
.meas tran sample find v(b) at=10n"
        ));
        check_uic_voltage(
            &deck,
            &["--probe", "v(b)"],
            initial * (-0.005_f64).exp(),
            1e-6,
        );
    }
    let deck = Deck::new(
        "transresistance
V1 in 0 1
VS in a 0
C1 a 0 1p
H1 h 0 VS 1k
RH h b 1k
C2 b 0 2p
.tran 10p 10n uic
.meas tran sample find v(b) at=20p",
    );
    check_uic_voltage(&deck, &["--probe", "v(b)"], 0.5 * (-0.01_f64).exp(), 2e-6);
}

#[test]
fn issue_1455_uic_preserves_integrated_charge_in_a_loaded_divider() {
    for (element, expected) in [
        ("C1 v a 1p", 0.38940),
        ("C1 v a C='1p*(1+0*v(v,a))'", 0.38940),
        ("B1 v a I=ddt(1p*v(v,a))", 0.38940),
        // Integral of C(v) is 1 pF * (v + 0.2*v²).
        ("C1 v a C='1p*(1+.4*v(v,a))'", 0.41705),
    ] {
        let deck = Deck::new(&format!(
            "divider
V1 v 0 1
{element}
C9 a 0 1p
R9 a 0 10k
.tran 10p 20n uic
.meas tran sample find v(a) at=5n"
        ));
        check_uic_voltage(&deck, &["--probe", "v(a)"], expected, 1e-5);
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1455_uic_native_capacitor_reporting_its_current() {
    let deck = Deck::new(
        "native\nV1 a 0 1\nN1 a 0 mm\nR1 a b 1k\nC1 b 0 1p\n.model mm capvar\n.tran 1n 5n uic\n.meas tran sample find v(b) at=1n",
    );
    deck.write(
        "capvar.va",
        r#"`include "disciplines.vams"
module capvar(p,n);
 inout p,n; electrical p,n;
 (* desc="capacitor current" *) real ic;
 analog begin
  ic = ddt(1p*V(p,n));
  I(p,n) <+ ic;
 end
endmodule
"#,
    );
    compile_osdi_fixture(&deck, std::path::Path::new("capvar.va"));
    check_uic_voltage(
        &deck,
        &["--probe", "v(b)", "--osdi", "model.osdi"],
        0.6290,
        1e-4,
    );
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1497_device_tables_count_osdi_copies_once() {
    let deck = Deck::new(
        "parallel copies
.model mm custom_mos
Vg g 0 0.9
Vd d 0 1
N1 d g 0 0 mm
N3 d g 0 0 mm m=3
.dc Vg 0.9 0.9 1
.end",
    );
    let model = r#"`include "disciplines.vams"
module custom_mos(d,g,s,b);
  inout d,g,s,b;
  electrical d,g,s,b;
  (* desc="gm" *) real gm;
  (* desc="gds" *) real gds;
  (* desc="cgg" *) real cgg;
  real ids;
  analog begin
    ids = 1m*(V(g,s)-0.4)*(V(g,s)-0.4)*(1+0.1*V(d,s));
    gm = ddx(ids,V(g));
    gds = ddx(ids,V(d));
    cgg = 1f;
    I(d,s) <+ ids;
    I(g,s) <+ ddt(1f*V(g,s));
  end
endmodule"#;
    for factor in ["", "$mfactor*"] {
        let src = model
            .replace("= ddx", &format!("= {factor}ddx"))
            .replace("= 1f", &format!("= {factor}1f"));
        deck.write("mos.va", &src);
        compile_osdi_fixture(&deck, &deck.0.join("mos.va"));
        for (cmd, extra) in [("op", "--devices"), ("dc", "--gm-id")] {
            let csv = output(deck.run(cmd, &[extra, "--osdi", "model.osdi"]));
            assert_eq!(csv.lines().count(), 3, "{csv}");
            for (row, m) in csv.lines().skip(1).zip([1., 3.]) {
                let fields: Vec<_> = row.rsplit(',').collect();
                let value = |i: usize| fields[i].parse().unwrap();
                close(value(7), m * 1.1e-3, 1e-17);
                close(value(6), m * 25e-6, 1e-18);
                close(value(3), m * 1e-15, 1e-28);
                close(value(1), m * 0.275e-3, 1e-17);
                close(value(0), 4., 1e-13);
            }
        }
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1498_bsim6_threshold_is_already_polarity_normalized() {
    let deck = Deck::new("");
    deck.write(
        "mos.va",
        r#"`include "disciplines.vams"
module bsim6(d,g,s,b);
  inout d,g,s,b;
  electrical d,g,s,b;
  parameter integer TYPE=1;
  (* desc="gate" *) real VGS;
  (* desc="drain" *) real VDS;
  (* desc="threshold" *) real VTH;
  (* desc="saturation" *) real VDSAT;
  analog begin
    VGS = V(g,s);
    VDS = V(d,s);
    VTH = 0.3;
    VDSAT = 0.2;
    I(d,s) <+ 1u*V(d,s);
  end
endmodule"#,
    );
    compile_osdi_fixture(&deck, &deck.0.join("mos.va"));
    for sign in [1., -1.] {
        for (gate, region) in [(0., 0.), (0.5, 2.)] {
            deck.write("test.sp", &format!(
                "mirrored MOS\n.model mm bsim6 TYPE={sign}\nN1 d g 0 0 mm\nVd d 0 {}\nVg g 0 {}\n.end",
                sign * 0.6, sign * gate
            ));
            let doc = json::parse(&output(
                deck.run("op", &["--osdi", "model.osdi", "--info", "oppoint"]),
            ));
            let row = doc["rows"]
                .array()
                .iter()
                .chain(doc["cutoff"].array())
                .next()
                .unwrap();
            close(row["vov"].number(), gate - 0.3, 1e-15);
            assert_eq!(row["region"].number(), region);
            assert_eq!(row["status"].string().contains("cutoff"), gate == 0.);
        }
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1707_memoryless_osdi_divider_samples_the_source_ramp() {
    let deck = Deck::new("");
    deck.write(
        "vcr.va",
        r#"`include "disciplines.vams"
module vcr(p,n,c);
  inout p,n,c;
  electrical p,n,c;
  analog I(p,n) <+ V(p,n)/(100+3k*V(c));
endmodule"#,
    );
    compile_osdi_fixture(&deck, &deck.0.join("vcr.va"));
    for edge in [
        "PWL(0 0 97n 0 107n 1 500n 1)",
        "PULSE(0 1 97n 10n 10n 500n 1u)",
    ] {
        deck.write(
            "test.sp",
            &format!(
                "static divider\nV1 in 0 {edge}\nN1 in out in m\n.model m vcr\nR2 out 0 1k\n\
             .tran 100n 500n\n.meas tran v100 find v(out) at=100n\n.end"
            ),
        );
        for method in ["trap", "gear"] {
            let run = deck.run(
                "sim",
                &[
                    "--osdi",
                    "model.osdi",
                    "--probe",
                    "v(out)",
                    "--method",
                    method,
                ],
            );
            let log = String::from_utf8_lossy(&run.stderr).into_owned();
            let csv = output(run);
            let measured = log.lines().find_map(|s| s.strip_prefix("v100 = ")).unwrap();
            // At 100 ns the source is at 0.3 V and both resistors are 1 kOhm.
            close(measured.parse().unwrap(), 0.15, 1e-4);
            let printed = csv.lines().nth(1).unwrap().split_once(',').unwrap().1;
            close(printed.parse().unwrap(), 0.15, 1e-4);
        }
    }
}

#[test]
fn issue_1602_default_level_uses_the_same_breakdown_law() {
    let deck = Deck::new("");
    let sweep = |source: &str, card: &str, dc: &str, probe: &str| {
        let run = |level: &str| {
            deck.write(
                "test.sp",
                &format!("clamp\n{source}\nD1 0 k dz\n.model dz d({card} {level})\n.dc {dc}\n.end"),
            );
            output(deck.run("dc", &["--probe", probe]))
        };
        let csv = run("");
        assert_eq!(csv, run("level=1"));
        csv.lines()
            .skip(1)
            .map(|row| row.rsplit(',').next().unwrap().parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let v = sweep(
        "I1 0 k 1m",
        "is=1e-13 bv=5.1 ibv=1m",
        "temp 215 223 2",
        "v(k)",
    );
    assert!(v.windows(2).all(|p| (p[1] - p[0]).abs() < 0.1), "{v:?}");
    close(v[2], 5.2512, 0.002);
    // Place IBV = IS * BV / VT at 27 C and straddle it by a microkelvin.
    // A finite onset iteration must also join the unshifted branch.
    let vt = 1.380649e-23 / 1.602176634e-19 * 300.15;
    let isat = 1e-3 * vt / 5.1;
    let temperatures = "temp 26.999999 27.000001 1u";
    for n in [1., 2.] {
        let knee = sweep(
            "I1 0 k 1m",
            &format!("is={isat} bv=5.1 ibv=1m n={n}"),
            temperatures,
            "v(k)",
        );
        assert_eq!(knee.len(), 3);
        assert!(
            knee.windows(2).all(|p| (p[1] - p[0]).abs() < 1e-4),
            "N={n}: {knee:?}"
        );
        // Put the shifted onset at 3 N VT. Use appreciable leakage so
        // a hard switch of calibration is visible on the temperature sweep.
        for (bv, ibv) in [
            (6. * n * vt, 1e-5 * (3_f64.exp_m1() + 3. * n)),
            (3. * n * vt, 2e-5), // unshifted onset at the same boundary
        ] {
            let card = format!("is=10u n={n} bv={bv} ibv={ibv}");
            let i = sweep(&format!("V1 k 0 {bv}"), &card, temperatures, "i(V1)");
            assert_eq!(i.len(), 3);
            for current in i {
                close(current, -ibv, 1e-11);
            }
            let bias = sweep("I1 0 k 10u", &card, temperatures, "v(k)");
            assert_eq!(bias.len(), 3);
            assert!(
                bias.windows(2).all(|p| (p[1] - p[0]).abs() < 1e-7),
                "{bias:?}"
            );
        }
    }
    let i = sweep(
        "V1 k 0 40",
        "is=1e-7 n=1.05 rs=0.05 bv=40 ibv=0.5m",
        "V1 39 41 0.5",
        "i(V1)",
    );
    close(i[2], -346.1e-6, 0.2e-6);
    // IS(T) underflows here. The directly calibrated breakdown remains.
    let cold = sweep(
        "V1 k 0 5.1",
        "is=1e-13 bv=5.1 ibv=1m",
        "temp -260 -260 1",
        "i(V1)",
    );
    close(cold[0], -1e-3, 1e-10);
}

#[test]
fn issue_1433_external_terminals_reach_extracted_internal_names() {
    for (local, reference) in [("m:1", "m:1"), ("vp.n1", "vp.n1"), ("vp.n1", "vp%2en1")] {
        let deck = Deck::new(&format!(
            "extracted
V1 in 0 1
Rq x1.{reference} z 1k
R9 z 0 1k
X1 in out cell
.subckt cell a b
R1 a {local} 1k
R2 {local} b 1k
.ends
R3 out 0 1k
E1 y 0 x1.{reference} 0 2
.end"
        ));
        let csv = output(deck.run_exact("dc", &["--probe", "v(z),v(y)"]));
        let row = csv.lines().nth(1).unwrap();
        assert_eq!(row, "0.25,1", "{local}: {csv}");
    }
}

#[test]
fn batch_sp_json_includes_complex_port_matrices_with_or_without_control() {
    for card in [".sp lin 2 1meg 2meg", ".control\nsp lin 2 1meg 2meg\n.endc"] {
        let deck = Deck::new(&format!(
            "matched pad
V1 a 0 DC 0 AC 1 portnum 1 z0 50
V2 b 0 DC 0 AC 1 portnum 2 z0 50
R1 a c 16.6667
R2 c b 16.6667
R3 c 0 66.6667
{card}
.end"
        ));
        let report = batch_report(&deck, &[]);
        let table = &report["runs"].array()[0]["table"];
        let columns = table["columns"].array();
        assert_eq!(columns.len(), 25);
        assert_eq!(columns[5]["name"].string(), "real(s_2_1)");
        assert_eq!(columns[13]["name"].string(), "real(y_2_1)");
        assert_eq!(columns[22]["name"].string(), "imag(z_2_1)");
        let rows = table["rows"].array();
        assert_eq!(rows.len(), 2);
        for (row, hz) in rows.iter().zip([1e6, 2e6]) {
            assert_eq!(row.at(0), hz);
            assert!((row.at(5) - 0.5).abs() < 1e-6);
            assert_eq!(row.at(6), 0.);
        }
    }
}

#[test]
fn issue_1433_dotted_instance_probes_and_fork_names() {
    let deck = Deck::new(
        "bias
V1 in 0 1 ac 1
X1.0 in cell
.subckt cell a
R1 a b 1k
C1 b 0 1n
R2 b 0 1k
.ends
.nodeset v(X1.0.b)=0.5
.ic v(X1.0.b)=0.2
.tran 0.1u 1u
.noise v(X1.0.b) v1 lin 1 1k 1k
.sens v(X1.0.b)
.end",
    );
    output(deck.run("sim", &["--probe", "v(x1.0.b)"]));
    for cmd in ["sens", "noise"] {
        output(deck.run(cmd, &[]));
    }
    deck.write("fork.sp", "fork\n.param rr=10k\nV1 in 0 1\nR1 in a.n3 {rr}\nC1 a.n3 0 10p\nR2 a.n3 0 100k\n.tran 20n 2u\n.end");
    let fork = |probe: &str| {
        output(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&deck.0)
                .args([
                    "fork", "campaign", "fork.sp", "--at", "1u", "--branch", "rr=20k", "--probe",
                    probe,
                ])
                .output()
                .unwrap(),
        )
    };
    assert_eq!(fork("v(a.n3)"), fork("v(a%2en3)"));
}

#[test]
fn issue_1433_spef_coupling_and_aging_use_dotted_names() {
    let deck = Deck::new(
        "coupling\nV1 in 0 ac 1\nR1 in out 1k\nR2 out 0 1k\nR3 q.b 0 1\n.ac lin 1 1meg 1meg\n.end",
    );
    deck.write(
        "wire.spef",
        "*SPEF\n*C_UNIT 1 PF\n*D_NET out 600\n*CAP\n1 out q\\.b 600\n*END",
    );
    let csv = output(deck.run("ac", &["--parasitics", "wire.spef", "--probe", "v(out)"]));
    let mag: f64 = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(3)
        .unwrap()
        .parse()
        .unwrap();
    close(
        mag,
        0.5 * ((1. + (std::f64::consts::TAU * 6e-4).powi(2))
            / (1. + (501. * std::f64::consts::TAU * 6e-4).powi(2)))
        .sqrt(),
        1e-12,
    );
    deck.write("test.sp", "aging\nV1 in 0 .7\nV2 dd 0 1.8\nR1 dd out 1k\nM.1 out in 0 0 n w=10u l=1u\n.model n nmos(level=1 vto=.3 kp=200u)\n.end");
    let aging = |device: &str| output(deck.run("aging", &["--sens", "--device", device]));
    assert_eq!(aging("M.1"), aging("m%2e1"));
}

#[test]
fn batch_four_json_retains_harmonic_frequency_and_phase() {
    let deck =
        Deck::new("sine\nV1 in 0 sin(0 1 1k)\nR1 in 0 1k\n.tran 10u 2m\n.four 1k v(in)\n.end");
    let report = batch_report(&deck, &[]);
    let table = &report["runs"].array()[1]["table"];
    assert_eq!(table["columns"].array()[2]["name"].string(), "phase_deg");
    let rows = table["rows"].array();
    assert_eq!(rows.len(), 10);
    assert_eq!(rows[1].at(0), 1e3);
    assert!((rows[1].at(1) - 1.).abs() < 1e-5);
    assert!((rows[1].at(2) + 90.).abs() < 1e-4);
}

#[cfg(unix)]
#[test]
fn gm_id_rebuilds_temperature_resistance_and_spectre_parameter_sweeps() {
    let deck = Deck::new("");
    compile_mock_mos(&deck.0.join("mos.osdi"));
    let run = |cmd, threads| output(deck.run(cmd, &["--osdi", "mos.osdi", "--threads", threads]));
    for (axis, prefix, rows) in [
        ("temp 27 127 100", "temp,", 2),
        ("Rd 1k 3k 2k", "rd,", 2),
        ("Vg 0.7 0.9 0.2 temp 27 127 100", "temp,source_value,", 4),
    ] {
        deck.write(
            "test.sp",
            &format!(
                "bias
.model bin mos4
Vd dd 0 0.9
Vg g 0 0.7
Rd dd d 1k
M1 d g 0 0 bin rd=0
.dc {axis}
.end"
            ),
        );
        let csv = run("gm-id", "1");
        assert!(csv.starts_with(&format!("{prefix}instance,gm_S,")), "{csv}");
        assert_eq!(csv.lines().count(), rows + 1);
        assert_eq!(csv, run("dc", "4"));
    }
    deck.write(
        "test.sp",
        "simulator lang=spectre
parameters rr=1k
Vd (dd 0) vsource dc=0.9
Vg (g 0) vsource dc=0.7
Rd (dd d) resistor r=rr
model bin mos4
M1 (d g 0 0) bin rd=0
save d
a1 dc param=rr values=[1k 3k]",
    );
    let csv = run("gm-id", "4");
    assert!(csv.starts_with("rr,instance,gm_S,"), "{csv}");
    assert!(
        csv.contains("\n1000,\"m1\",") && csv.contains("\n3000,\"m1\","),
        "{csv}"
    );
    assert_eq!(csv, run("gm-id", "1"));
}
