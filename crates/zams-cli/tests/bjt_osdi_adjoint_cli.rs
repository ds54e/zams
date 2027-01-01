//! Compare complete compact sensitivity tables with independently re-elaborated
//! DC points and forward transients. Only the PDK cases need external files.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[path = "support/json.rs"]
mod json;
#[allow(dead_code)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/result.rs"]
mod result;

use cold_cli::Bench;
use std::path::{Path, PathBuf};

const BANDGAP: &str = ".options reltol=1e-10 abstol=1e-16 vntol=1e-12
.temp 52
.param isn=1e-16 isp=5e-16 betan=150 betap=90 area2=8
Vcc vcc 0 3.3
Rstart vcc bg 500k
Q1 bg bg tail 0 n 1
Q2 ctrl bg e2 0 n {area2}
Rd e2 tail 540
Rt tail 0 2400
Q3 ctrl ctrl vcc vcc p
Q4 bg ctrl vcc vcc p
.model n npn(is={isn} bf={betan} vaf=100 eg=1.11 xtb=1.4)
.model p pnp(is={isp} bf={betap} vaf=80)
.nodeset v(bg)=1.2 v(ctrl)=2.6 v(tail)=0.55 v(e2)=0.61
.sens v(bg)";

// Each MOS has its own internal drain and limiter state. Mode 4 changes
// the channel law at the DC/TRAN boundary. Both devices use the same model.
const MOS: &str = ".options method=trbdf2 reltol=1e-9 abstol=1e-15 vntol=1e-13
.param width=1.2u length=1u dv=0.025
Vdd dd 0 1.05
Vin in 0 pwl(0 0.6 1 0.77)
Rd dd out 350
Rg in g 160
Cd out 0 1m
Cg g 0 0.7m
N1 out g 0 0 nch w={width} l={length} rd=17 stateful_mode=4
N2 out g 0 0 nch w=0.5u l=1u rd=21 stateful_mode=4
.model nch mos4 delvto={dv}
.tran 0.001953125 1
.sens v(out)";

fn native_fixture(name: &str, deck: &str) -> Bench {
    let b = Bench::new();
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(format!("../zams-osdi/tests/osdi_mock/mock_{name}.c"));
    native::compile(&source, &b.0.join(format!("{name}.osdi")), &[]);
    b.deck(deck);
    b
}

#[test]
fn osdi_op_composes_local_and_inherited_copies() {
    let b = Bench::new();
    // This descriptor exposes only $mfactor and stamps 2 S per copy.
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_noii.c");
    native::compile(&source, &b.0.join("copies.osdi"), &["-DTHERMAL_NOII"]);
    let current = |devices: &str| {
        b.deck(&format!(".model dut PSP103_mock\nVd d 0 1\n{devices}"));
        let run = |threads| {
            b.ok(&[
                "dc",
                "case.sp",
                "--osdi",
                "copies.osdi",
                "--probe",
                "i(Vd)",
                "--threads",
                threads,
            ])
        };
        let one = run("1");
        assert_eq!(one, run("4"));
        assert_eq!(one, run("8"));
        one
    };
    let parallel = |n| {
        current(
            &(1..=n)
                .map(|i| format!("M{i} d 0 dut"))
                .collect::<Vec<_>>()
                .join("\n"),
        )
    };
    let six = parallel(6);
    assert_eq!(six, "i(vd)\n-12\n");
    let cell = |local: &str, calls: &str| {
        current(&format!(
            ".subckt cell p\nM1 p 0 dut {local}\n.ends\n{calls}"
        ))
    };
    for local in [
        "M=2",
        "$mfactor=2",
        "$mfactor=1 M=2",
        "M=1 $mfactor=2",
        "(M=1 M=2)",
    ] {
        assert_eq!(cell(local, "X1 d cell m=3"), six, "{local}");
    }
    assert_eq!(cell("M=1", "X1 d cell m=3"), parallel(3));
    assert_eq!(
        cell("M=1", ".subckt pair a\nX2 a cell m=2\n.ends\nX1 d pair m=3"),
        six
    );
}

fn table(b: &Bench, args: &[&str]) -> json::Json {
    table_for(b, "case.sp", args)
}

fn table_for(b: &Bench, file: &str, args: &[&str]) -> json::Json {
    let run = |threads| {
        let mut flags = vec!["sens", file, "--json", "--threads", threads];
        flags.extend(args);
        result::serial_provenance(&b.ok(&flags))
    };
    let one = run("1");
    assert_eq!(one, run("4"));
    assert_eq!(one, run("8"));
    json::parse(&one)
}

// The oracle goes through a separate invocation of dc or sim for each sign,
// including fresh device setup, bias and adaptive time integration.
fn certify(b: &Bench, library: Option<&Path>, axes: &[(&str, &str, f64)]) -> f64 {
    let names = axes.iter().map(|a| a.0).collect::<Vec<_>>().join(",");
    let (mode, command, probe) = if library.is_some() {
        ("osdi", "sim", "v(out)")
    } else {
        ("bjt", "dc", "v(bg)")
    };
    let mut args = vec!["--compact", mode, "--param", &names];
    let mut forward = vec![command, "case.sp", "--probe", probe, "--threads", "1"];
    if let Some(lib) = library {
        let load = ["--osdi", lib.to_str().unwrap()];
        args.extend(load);
        forward.extend(load);
    }
    let report = table(b, &args);
    let columns = report.table()["columns"]
        .array()
        .iter()
        .map(|col| col["name"].string())
        .collect::<Vec<_>>();
    assert_eq!(
        &columns[..4],
        ["parameter", "value", "derivative", "output_v"]
    );
    let rows = report.table()["rows"].array();
    assert_eq!(rows.len(), axes.len());
    if library.is_some() {
        args.extend(["--analysis", "tran", "--checkpoints", "4"]);
        let bounded = table(b, &args);
        let replay = bounded.table()["rows"].array();
        assert_eq!(rows.len(), replay.len());
        for (a, b) in rows.iter().zip(replay) {
            assert_eq!(a.array()[0].string(), b.array()[0].string());
            for i in 1..=3 {
                assert_eq!(a.at(i).to_bits(), b.at(i).to_bits());
            }
            assert_eq!(a.at(4), 0.);
            assert!((1.0..=4.0).contains(&b.at(4)));
        }
    }
    let solve = |change: Option<String>| {
        let mut flags = forward.clone();
        if let Some(set) = &change {
            flags.extend(["--set", set.as_str()]);
        }
        let csv = result::serial_provenance(&b.ok(&flags));
        let last = csv.lines().last().unwrap();
        last.rsplit(',').next().unwrap().parse::<f64>().unwrap()
    };
    let output = solve(None);
    for &(key, param, value) in axes {
        let row = rows.iter().find(|r| r.array()[0].string() == key).unwrap();
        assert!((row.at(1) / value - 1.).abs() < 1e-12);
        assert!((row.at(3) - output).abs() < 1e-6);
        for fraction in [1e-4, 5e-5] {
            let hi = value + value.abs() * fraction;
            let lo = value - value.abs() * fraction;
            let fd = (solve(Some(format!("{param}={hi:e}")))
                - solve(Some(format!("{param}={lo:e}"))))
                / (hi - lo);
            let d = row.at(2);
            let error = ((d - fd) / fd).abs();
            eprintln!(
                "{mode} {key} h/|p|={fraction:e} adjoint={d:e} central={fd:e} relative={error:e}"
            );
            assert!(
                fd.is_finite() && fd != 0. && error <= 1e-4,
                "{key}: {d} vs {fd}"
            );
        }
    }
    output
}

#[test]
fn bjt_passive_multipliers_match_parallel_copies_in_card_units() {
    let b = Bench::new();
    let solve = |file: &str, load: &str| {
        let header = if file.ends_with(".scs") {
            "simulator lang=spice"
        } else {
            "Common emitter"
        };
        let deck = format!(
            "{header}
.model qn npn is=1e-16 bf=100
Vcc vcc 0 5
Vb b 0 0.7
Rc vcc out 1k
Q1 out b 0 qn
{load}
.end"
        );
        std::fs::write(b.0.join(file), deck).unwrap();
        let result = table_for(&b, file, &["--compact", "bjt", "--probe", "v(out)"]);
        result.table()["rows"]
            .array()
            .iter()
            .map(|r| {
                (
                    r.array()[0].string().to_owned(),
                    [r.at(1), r.at(2), r.at(3)],
                )
            })
            .collect::<std::collections::BTreeMap<_, _>>()
    };
    let cell = |calls: &str, body: &str| {
        solve(
            "case.sp",
            &format!("{calls}\n.subckt cell a\n{body}\n.ends"),
        )
    };
    let copies = "X1 out cell\nX2 out cell";
    let cap = "C1 a 0 1p";
    let parallel = cell(copies, cap);
    for (result, name) in [
        (cell("X1 out cell m=2", cap), "x1.c1"),
        (cell("X1 out cell", "C1 a 0 1p m=2"), "x1.c1"),
        (solve("case.scs", "Ce out 0 1p m=2"), "ce"),
    ] {
        assert_eq!(result["rc"], parallel["rc"]);
        assert_eq!(result[name], parallel["x1.c1"]);
    }

    let rl = "L1 a k 1u\nR1 k 0 1meg";
    let parallel = cell(copies, rl);
    let dr = parallel["x1.r1"][1] + parallel["x2.r1"][1];
    // Separate branch rows can change the order of the solve. Moving the
    // shared resistor card changes both copies, so their derivatives add.
    let close = |a: f64, b: f64| assert!((a - b).abs() <= 1e-12 * b.abs(), "{a} vs {b}");
    // Keep a Spectre device in the deck to exercise mixed-language expansion
    // as well as the all-SPICE path for an L card with a local multiplier.
    let mixed = "L1 out k 1u m=2
simulator lang=spectre
R1 (k 0) resistor r=1M m=2
simulator lang=spice";
    for (result, prefix) in [
        (cell("X1 out cell m=2", rl), "x1."),
        (solve("case.scs", "L1 out k 1u m=2\nR1 k 0 1meg m=2"), ""),
        (solve("case.scs", mixed), ""),
    ] {
        close(result["rc"][1], parallel["rc"][1]);
        close(result["rc"][2], parallel["rc"][2]);
        let [l, dl, _] = result[&format!("{prefix}l1")];
        assert_eq!([l, dl], [1e-6, 0.]);
        let [r, d, _] = result[&format!("{prefix}r1")];
        assert_eq!(r, 1e6);
        close(d, dr);
    }
}

#[test]
fn native_level_one_pnp_bjt_dtemp_tracks_ambient_unless_temp_is_set() {
    let b = Bench::new();
    let ic = |ambient: i32, local: &str| {
        b.deck(&format!(
            ".temp {ambient}
Vc c 0 -1.2
Vb b 0 -0.7
.model dut pnp level=1 is=1e-16 bf=100
Q1 c b 0 dut {local}"
        ));
        let run = |threads| b.ok(&["dc", "case.sp", "--probe", "i(vc)", "--threads", threads]);
        let one = run("1");
        assert_eq!(one, run("4"));
        one.lines().last().unwrap().parse::<f64>().unwrap()
    };
    // ngspice 47 collector currents. Allow for the native model's physical
    // constants, but require identical bits for equivalent temperatures.
    let hot = ic(39, "");
    let fixed = ic(37, "");
    assert!((hot / 1.1731038955967976e-4 - 1.).abs() < 2e-5);
    assert!((fixed / 1.0429784627781778e-4 - 1.).abs() < 2e-5);
    assert!(ic(27, "") < fixed && fixed < hot);
    assert_eq!(ic(27, "dtemp=12").to_bits(), hot.to_bits());
    for local in ["temp=37 dtemp=12", "dtemp=12 temp=37"] {
        assert_eq!(ic(27, local).to_bits(), fixed.to_bits(), "{local}");
    }
}

#[test]
fn bjt_dtemp_in_language_selected_spice_matches_absolute_temp_at_all_worker_counts() {
    let b = Bench::new();
    // Select SPICE explicitly so the mixed-language reader binds the Q card.
    let deck = "simulator lang=spice
.temp 27
Vcc vdd 0 1.8
Rload vdd c 1k
Vb b 0 PULSE(.59 .63 .5n .5n .5n 2n 5n) AC 1
Q1 c b 0 qm dtemp=+25
.model qm npn(is=1f bf=90 rb=75 rc=8 re=2 trb1=1m vaf=60 cje=1p cjc=2p tf=.5n)
.op
.ac lin 32 1meg 32meg
.noise v(c) Vb lin 32 1meg 32meg
.tran .1n 2n
.end";
    for mode in ["dc", "ac", "noise", "sim"] {
        let run = |local: &str, threads: &str| {
            std::fs::write(b.0.join("case.sp"), deck.replace("dtemp=+25", local)).unwrap();
            let mut args = vec![mode, "case.sp", "--threads", threads];
            if mode != "noise" {
                args.extend(["--probe", "v(c)"]);
            }
            b.ok(&args)
        };
        let hot = run("temp=52", "1");
        assert_ne!(hot, run("", "1"), "{mode}");
        for threads in ["1", "4", "8"] {
            assert_eq!(hot, run("dtemp=+25", threads), "{mode} {threads}T");
        }
    }
}

#[test]
fn bandgap_shared_npn_pnp_and_instance_area() {
    let b = Bench::new();
    b.deck(BANDGAP);
    certify(
        &b,
        None,
        &[
            ("n.is", "isn", 1e-16),
            ("n.bf", "betan", 150.),
            ("p.is", "isp", 5e-16),
            ("p.bf", "betap", 90.),
            ("q2.area", "area2", 8.),
        ],
    );
    let diff = table(
        &b,
        &[
            "--compact",
            "bjt",
            "--analysis",
            "dc",
            "--probe",
            "V(bg,tail)",
            "--param",
            "N.IS,Q2.AREA",
            "--top-k",
            "1",
        ],
    );
    let rows = diff.table()["rows"].array();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].array()[0].string(), "n.is");
    let csv = b.ok(&["dc", "case.sp", "--probe", "v(bg),v(tail)"]);
    let (bg, tail) = csv.lines().last().unwrap().split_once(',').unwrap();
    let voltage = bg.parse::<f64>().unwrap() - tail.parse::<f64>().unwrap();
    assert!((rows[0].at(3) - voltage).abs() < 1e-10);
    let sweep = table(
        &b,
        &["--compact", "bjt", "--temp", "27,52", "--param", "n.is"],
    );
    let points: Vec<_> = sweep["runs"]
        .array()
        .iter()
        .flat_map(|r| r["table"]["rows"].array())
        .collect();
    assert_eq!(points.len(), 2);
    assert_eq!([points[0].at(0), points[1].at(0)], [27., 52.]);
    assert_ne!(points[0].at(3), points[1].at(3));
    assert!(b.error(&["sens", "case.sp"]).contains("BJT_UNSUPPORTED"));
}

#[test]
fn native_geometry_shared_model_and_checkpoint_replay() {
    let b = native_fixture("mos4", MOS);
    let output = certify(
        &b,
        Some(Path::new("mos4.osdi")),
        &[
            ("n1.w", "width", 1.2e-6),
            ("n1.l", "length", 1e-6),
            ("nch.delvto", "dv", 0.025),
        ],
    );
    let args = [
        "--compact",
        "osdi",
        "--osdi",
        "mos4.osdi",
        "--probe",
        "v(out,dd)",
    ];
    let full = table(&b, &args);
    assert_eq!(full.table()["rows"].array().len(), 4);
    let diff = full.table()["rows"].array()[0].at(3);
    assert!((diff - (output - 1.05)).abs() < 1e-6);
}

#[test]
fn trbdf2_gate_current_projection_at_delayed_and_initial_edges() {
    // Start at zero bias so only source currents change at the corner.
    // Gate-drain charge coupling drives the output as the channel turns on.
    let direct = ".options method=trbdf2 reltol=1e-7 abstol=1e-15 vntol=1e-13
.param width=1.2u
Vin g 0 pulse(0 0.875 0.5 0.5 0.5 1 4)
Rd out 0 350
Cd out 0 1m
N1 out g 0 0 nch w={width} l=1u
.model nch mos4
.tran 0.02 1
.sens v(out)";
    let b = native_fixture("mos4", direct);
    let metered = direct.replace("Vin g", "Vsense in g 0\nVin in");
    let startup = metered.replace("0.875 0.5 0.5", "0.875 0 1");
    for deck in [direct, &metered, &startup] {
        b.deck(deck);
        certify(
            &b,
            Some(Path::new("mos4.osdi")),
            &[("n1.w", "width", 1.2e-6)],
        );
    }

    let args = [
        "sens",
        "case.sp",
        "--compact",
        "osdi",
        "--osdi",
        "mos4.osdi",
        "--param",
        "n1.w",
    ];
    for link in [
        "Vsense in g 0\nFcopy out 0 Vsense 1",
        "Vsense in g 0.05",
        "Ebuffer g 0 in 0 1",
    ] {
        b.deck(&metered.replace("Vsense in g 0", link));
        let err = b.error(&args);
        assert!(
            err.contains("unsupported event or projection"),
            "{link}: {err}"
        );
    }
}

#[test]
fn memoryless_native_worker_replays_caller_checkpoints() {
    // The ramp immediately draws C_in * dVin/dt from the ideal source.
    let deck = ".options method=trbdf2 reltol=1e-9 abstol=1e-15 vntol=1e-13
.param native_r=2000
.model load resistor r={native_r}
Vin in 0 pwl(0 1 1m 1.2)
Cin in 0 1u
Rd in out 1k
Nload out 0 load
Cd out 0 1u
.tran 3.90625u 1m
.sens v(out)";
    let b = native_fixture("resistor", deck);
    certify(
        &b,
        Some(Path::new("resistor.osdi")),
        &[("load.r", "native_r", 2000.)],
    );
    let args = [
        "sens",
        "case.sp",
        "--compact",
        "osdi",
        "--osdi",
        "resistor.osdi",
        "--param",
        "load.r",
    ];
    let fine = b.ok(&args);
    b.deck(&deck.replace("3.90625u", "1m"));
    assert_eq!(fine, b.ok(&args));

    // Copying that current into the output makes its projection observable.
    b.deck(&deck.replace("Rd in", "Fcopy out 0 Vin 1\nRd in"));
    assert!(b.error(&args).contains("unsupported event or projection"));
}

fn installed_model(file: &str) -> Option<PathBuf> {
    zams_cli::env_compat::osdi_dir(None)
        .ok()
        .into_iter()
        .chain(
            std::env::var_os("HOME").map(|h| PathBuf::from(h).join("zams-work/pdk_signoff_v045")),
        )
        .map(|dir| dir.join("osdi").join(file))
        .find(|p| p.is_file())
}

fn native_stage(file: &str, model: &str, field: &str, value: f64) {
    let Some(library) = installed_model(file) else {
        eprintln!("optional library {file} absent");
        return;
    };
    eprintln!("testing {}", library.display());
    let b = Bench::new();
    b.deck(&format!(
        ".options method=trbdf2 reltol=1e-9 abstol=1e-15 vntol=1e-13
.param width=2u length=0.5u vt={value}
Vdd dd 0 1.5
Vin in 0 pwl(0 0.65 1n 0.83)
Rg in g 160
Rd dd out 3k
Cd out 0 100f
N1 out g 0 0 nch w={{width}} l={{length}}
.model nch {model} type=1 {field}={{vt}}
.tran 3.90625p 1n
.sens v(out)"
    ));
    certify(
        &b,
        Some(&library),
        &[
            ("n1.w", "width", 2e-6),
            ("n1.l", "length", 0.5e-6),
            (&format!("nch.{field}"), "vt", value),
        ],
    );
}

fn check_inverter(input: &str, references: [(&str, f64); 3], tolerance: f64) {
    let Some(library) = installed_model("bsim4_ecl.osdi") else {
        eprintln!("optional library bsim4_ecl.osdi absent");
        return;
    };
    let b = Bench::new();
    b.deck(&format!(
        "VDD vdd 0 1.2
VIN in 0 PULSE({input} 0.2n 0.2n 0.2n 1.3n 10n)
RG in g 1k
N1 out g 0 0 nch w=1u l=0.1u
N2 out g vdd vdd pch w=2u l=0.1u
C1 out 0 20f
.model nch bsim4_ecl type=1 vth0=0.4 toxe=2n k1=0.5 k2=0.01
.model pch bsim4_ecl type=-1 vth0=-0.4 u0=0.015 toxe=2n k1=0.5 k2=0.01
.options reltol=1e-6
.tran 5p 0.4n
.sens v(out)"
    ));
    let report = table(
        &b,
        &[
            "--compact",
            "osdi",
            "--osdi",
            library.to_str().unwrap(),
            "--param",
            &references.map(|(name, _)| name).join(","),
        ],
    );
    // Independent centered transients at reltol=1e-10 and h/|p|=5e-5.
    for (name, reference) in references {
        let row = report.table()["rows"]
            .array()
            .iter()
            .find(|r| r.array()[0].string() == name)
            .unwrap();
        let gradient = row.at(2);
        assert!(
            (gradient / reference - 1.).abs() < tolerance,
            "{name}: {gradient}"
        );
    }
}

#[test]
fn sens_osdi_conducting_pmos_at_the_supply_rail() {
    check_inverter(
        "0 1.2",
        [
            ("n2.w", 105034.18),
            ("n2.l", 258874.18),
            ("pch.vth0", -0.129123),
        ],
        1e-3,
    );
}

#[test]
fn sens_osdi_conducting_nmos_at_ground() {
    check_inverter(
        "1.2 0",
        [
            ("n1.w", -67211.51),
            ("n1.l", -48435.84),
            ("nch.vth0", -0.161848),
        ],
        3e-3,
    );
}

#[test]
fn bsim4_ecl_stage() {
    native_stage(
        "bsim4_ecl.osdi",
        "bsim4_ecl k1=0.53 k2=-0.0186",
        "vth0",
        0.45,
    );
}

#[test]
fn psp103_stage() {
    native_stage("psp103.osdi", "psp103va", "vfbo", -0.94);
}

#[test]
fn reject_invalid_axes_probes_and_modes_without_partial_output() {
    let b = native_fixture("mos4", MOS);
    let reject = |args: &[&str]| {
        let mut flags = vec!["sens", "case.sp", "--json"];
        flags.extend(args);
        let out = b.run(&flags, false);
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert!(doc["runs"].array().is_empty(), "{out:?}");
        let msg = String::from_utf8(out.stderr).unwrap();
        assert!(
            !msg.is_empty() && !msg.contains("panicked"),
            "{flags:?} {msg}"
        );
    };
    for arg in [
        ["--param", "n1.w,n1.bad"],
        ["--param", "n1.stateful_mode"],
        ["--param", "nch.bad"],
        ["--param", "n1.w,N1.W"],
        ["--param", "n1.w,"],
        ["--probe", "v(absent)"],
        ["--probe", "i(vdd)"],
        ["--probe", "v(out,out)"],
        ["--analysis", "dc"],
        ["--preset", "mx"],
        ["--emit-ngspice", "."],
        ["--checkpoints", "0"],
    ] {
        reject(&["--compact", "osdi", "--osdi", "mos4.osdi", arg[0], arg[1]]);
    }
    b.deck(&MOS.replace("1\n.sens", "1 uic\n.sens"));
    reject(&["--compact", "osdi", "--osdi", "mos4.osdi"]);
    b.deck(BANDGAP);
    for arg in [
        ["--param", "n.is,q2.bf"],
        ["--emit-ngspice", "."],
        ["--probe", "v(bg,absent)"],
        ["--probe", "v(bg,)"],
        ["--analysis", "tran"],
        ["--analysis", "noise"],
        ["--start", "10k"],
        ["--checkpoints", "2"],
    ] {
        reject(&["--compact", "bjt", arg[0], arg[1]]);
    }
    reject(&["--compact", "unknown"]);
    reject(&["--compact", "osdi"]);
    b.deck(&BANDGAP.replace(".sens v(bg)", ".sens v(bg) AC LIN 2 1 10"));
    reject(&["--compact", "bjt"]);
}

#[test]
fn hb_delvto_spread_survives_cancellation_on_both_phase_grids() {
    let Some(library) = installed_model("bsim4_ecl.osdi") else {
        eprintln!("optional BSIM4 library absent");
        return;
    };
    let b = Bench::new();
    for (drive, expected) in [("10m", -2.57115e-4), ("1m", -2.57376e-5)] {
        b.deck(&format!(
            ".model nch bsim4_ecl type=1 vth0=0.4
Vdd dd 0 1.2
Vg g 0 SIN(0.65 {drive} 10meg)
N1 o g 0 0 nch w=5u l=0.2u delvto='agauss(0,5m,1)'
Rl dd o 1k
Cl o 0 100f"
        ));
        for k in ["5", "9", "15"] {
            let result = b.ok(&[
                "mismatch",
                "hb",
                "--netlist",
                "case.sp",
                "--probe",
                "v(o)",
                "--fund",
                "10meg",
                "--osdi",
                library.to_str().unwrap(),
                "--harmonics",
                k,
            ]);
            // Imaginary part of the normalized fundamental per sigma.
            let im: f64 = result
                .lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(7)
                .unwrap()
                .parse()
                .unwrap();
            assert!((im / expected - 1.).abs() < 1e-5, "{drive} K={k}: {im}");
        }
    }
}

#[test]
fn psp103_latch_retains_charge_across_an_independent_switch_event() {
    let Some(library) = installed_model("psp103.osdi") else {
        eprintln!("optional PSP103 library absent");
        return;
    };
    let b = Bench::new();
    b.deck(
        ".subckt inv a y vdd
NN y a 0 0 nm w=0.5u l=0.13u
NP y a vdd vdd pm w=1u l=0.13u
.ends
.subckt tg a b g gb vdd
NN a g b 0 nm w=1u l=0.13u
NP a gb b vdd pm w=2u l=0.13u
.ends
.model nm psp103va type=1
.model pm psp103va type=-1
Vdd vdd 0 1.2
Vd d 0 PWL(0 0 0.4n 0 0.5n 1.2)
Vck ck 0 PWL(0 0 0.2n 0 0.22n 1.2)
X1 ck ckb vdd inv
X2 d x ckb ck vdd tg
X3 x q vdd inv
X4 q y vdd inv
X5 y x ck ckb vdd tg
V9 s 0 PULSE(0 1 .3n .1n .1n 1 2)
V8 v 0 1
S9 v u s 0 sw9
R9 u 0 1k
.model sw9 sw(vt=.5 vh=.1 ron=100 roff=1meg)
.tran 5p 1n
.meas tran vq FIND v(q) AT=1n
.meas tran vu FIND v(u) AT=1n",
    );
    for method in ["trap", "gear", "be", "trbdf2"] {
        let result = b.run(
            &[
                "sim",
                "--netlist",
                "case.sp",
                "--osdi",
                library.to_str().unwrap(),
                "--method",
                method,
            ],
            true,
        );
        let out = String::from_utf8(result.stderr).unwrap();
        for (name, expected) in [("vq = ", 1.2), ("vu = ", 10. / 11.)] {
            let value: f64 = out
                .lines()
                .find_map(|s| s.strip_prefix(name))
                .unwrap()
                .parse()
                .unwrap();
            assert!((value - expected).abs() < 1e-5, "{method}: {out}");
        }
    }
}
