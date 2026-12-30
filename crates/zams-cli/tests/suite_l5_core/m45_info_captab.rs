//! Exercise the public JSON contract and compare against independent charge samples.
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/test_dir.rs"]
mod test_dir;
use json::Json;
use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};
use zams_solve::{linear::Backend, parse_netlist};

struct Case(PathBuf);
impl Case {
    fn new() -> Self {
        Self(test_dir::create("m45"))
    }
    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap();
    }
    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }
    fn ok(&self, args: &[&str]) -> String {
        let o = self.run(args);
        assert!(o.status.success(), "{args:?} {o:?}");
        String::from_utf8(o.stdout).unwrap()
    }
    fn reject(&self, args: &[&str]) {
        let o = self.run(args);
        assert!(!o.status.success(), "{args:?} {o:?}");
    }
    fn table(&self, deck: &str) -> Json {
        self.write("m.sp", deck);
        let t = json::parse(&self.ok(&["op", "m.sp", "--info", "captab"]));
        assert_eq!(t["schema"].string(), "zams.info/1");
        t
    }
    fn ac_cap(&self, source: &str) -> f64 {
        let csv = self.ok(&[
            "ac",
            "m.sp",
            "--probe",
            &format!("i({source})"),
            "--start",
            "10",
        ]);
        let im: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(2)
            .unwrap()
            .parse()
            .unwrap();
        -im / (10. * std::f64::consts::TAU)
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn conserved(row: &Json) {
    let caps = &row["caps"];
    let c = &caps["c"];
    let n = caps["pins"].array().len();
    assert_eq!(n, 4);
    assert_eq!(c.array().len(), 16);
    let scale = c.array().iter().map(|v| v.number().abs()).sum::<f64>();
    let tol = scale
        * if caps["reduction"].string() == "None" {
            64. * f64::EPSILON
        } else {
            1e-12
        };
    for i in 0..n {
        for sum in [
            (0..n).map(|j| c.at(i * n + j)).sum::<f64>(),
            (0..n).map(|j| c.at(j * n + i)).sum(),
        ] {
            assert!(sum.abs() <= tol, "{sum:e} {tol:e} {caps:?}");
        }
    }
}

#[test]
fn captab_diode_and_expression_capacitors_match_low_frequency_ac() {
    let case = Case::new();
    for (device, bias) in [
        ("D1 0 pad junction\n.model junction d cjo=1p vj=1 m=.5", 1.5),
        (
            "D1 pad 0 junction m=2\n.model junction d cjo=1p tt=2n rs=35",
            0.65,
        ),
        (
            "D1 0 pad junction pj=2u\n.model junction d level=3 cjo=1p cjp=1u rs=12",
            0.4,
        ),
        (
            ".options gmin=1u\nD1 0 pad junction area=0 pj=2u\n.model junction d level=3 cjp=1u tt=2n rs=12 rsw=10u",
            0.4,
        ),
        ("Cvar pad 0 C='1p*(1+v(pad))'", 0.6),
        ("Vctrl ctrl 0 0.4\nCvar pad 0 C='1p*(1+v(ctrl))'", 0.6),
        ("Cvar pad 0 Q='1p*x*(1+x)'", 0.6),
        ("Ctab pad 0 TABLE (0 1 2) (300) (0 1p 4p)", 1.5),
    ] {
        let deck = format!("shunt\nVin pad 0 {bias} ac 1\nCfixed pad 0 10f\n{device}\n.end");
        let t = case.table(&deck);
        assert!(t["omitted"].array().is_empty());
        let pairs = t["pairs"].array();
        assert_eq!(pairs.len(), 1);
        let p = &pairs[0];
        assert_eq!((p["i"].string(), p["j"].string()), ("pad", "0"));
        let ac = case.ac_cap("vin");
        assert!(ac > 10e-15, "{device}: {ac:e}");
        for key in ["total", "total_ji"] {
            assert!(
                (p[key].number() - ac).abs() < 1e-8 * ac,
                "{device}: {p:?} vs {ac:e}"
            );
        }
        assert!((p["fixed_C"].number() - 10e-15).abs() < 1e-28);
    }
}

#[test]
fn captab_typed_charge_contributes_its_bias_derivative() {
    let case = Case::new();
    case.write("m.sp", "typed charge\nVin pad 0 0.4\n.end");
    case.write(
        "cap.va",
        "module cap(inout electrical pad);\nanalog I(pad) <+ ddt(1p*V(pad)*V(pad));\nendmodule",
    );
    let t = json::parse(&case.ok(&["op", "m.sp", "--info", "captab", "--typed-vams", "cap.va"]));
    assert!(t["omitted"].array().is_empty());
    assert!((t["pairs"].array()[0]["total"].number() - 0.8e-12).abs() < 1e-24);
}

#[test]
fn captab_names_unrepresentable_current_controlled_charge() {
    let case = Case::new();
    case.write(
        "m.sp",
        "charge control
Vsense ctrl 0 1
R1 ctrl 0 1k
Vin pad 0 0.5
Cfixed pad 0 10f
Ccontrolled pad 0 Q='1p*(x+i(vsense))'
.end",
    );
    let output = case.run(&["op", "m.sp", "--info", "captab"]);
    assert!(output.status.success(), "{output:?}");
    let t = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    assert_eq!(t["omitted"].array()[0].string(), "ccontrolled");
    assert!((t["pairs"].array()[0]["total"].number() - 10e-15).abs() < 1e-28);
    let warning = String::from_utf8_lossy(&output.stderr);
    assert!(
        warning.contains("warning") && warning.contains("ccontrolled"),
        "{warning}"
    );
}

#[test]
fn issue_1339_jfet_oppoint_reports_the_worst_margin_before_the_mos_stage() {
    let case = Case::new();
    case.write(
        "jm.sp",
        include_str!("../../../../tests/fixtures/issues/1339/jm.sp"),
    );
    let args = ["op", "jm.sp", "--info", "oppoint", "--headroom-min", "0.2"];
    let report = json::parse(&case.ok(&args));
    let rows = report["rows"].array();
    assert_eq!(rows.len(), 2);
    let j = &rows[0];
    assert_eq!(j["path"].string(), "j1");
    assert_eq!(j["kind"].string(), "jfet");
    assert_eq!(j["region"].number(), 1.);
    assert!(matches!(j["reversed"], Json::False));
    assert_eq!(j["vov"].number(), 2.);
    assert!((j["headroom"].number() + 1.93734033).abs() < 1e-8);
    assert!(j["status"].string().contains("below minimum"));
    // Independent ngspice-47 operating point at the same bias.
    assert!((j["gm"].number() - 0.000125398).abs() < 1e-9);
    assert!((j["gds"].number() - 0.00387958).abs() < 1e-8);
    assert_eq!(rows[1]["path"].string(), "m1");
    let limited = json::parse(&case.ok(&[&args[..], &["--top-k", "1"]].concat()));
    assert_eq!(limited["rows"].array().len(), 1);
    assert_eq!(limited["rows"].array()[0]["path"].string(), "j1");
}

#[test]
fn issue_1339_pjf_reverse_bias_temperature_and_cutoff_use_active_source() {
    let case = Case::new();
    case.write(
        "j.sp",
        "PJF with the drain and source interchanged
Vd d 0 -0.5
Voff off 0 3
.model jp pjf vto=-2 vtotc=1m beta=1m cgd=1p cgs=2p tnom=27
.subckt stage d
J1 0 0 d jp area=2 m=3 temp=77
.ends
X1 d stage
Joff d off 0 jp
.end",
    );
    let report =
        json::parse(&case.ok(&["op", "j.sp", "--info", "oppoint", "--headroom-min", "0.2"]));
    let rows = report["rows"].array();
    assert_eq!(rows.len(), 1);
    let j = &rows[0];
    assert_eq!(j["path"].string(), "x1.j1");
    assert!(matches!(j["reversed"], Json::True));
    assert!((j["vov"].number() - 1.95).abs() < 1e-12);
    assert!((j["headroom"].number() + 1.45).abs() < 1e-12);
    assert!((j["gm"].number() - 6e-3).abs() < 1e-12);
    assert!((j["gds"].number() - 17.4e-3).abs() < 1e-12);
    assert!(j["ft"].number() > 0.);
    assert_eq!(j["caps"]["pins"].array().len(), 3);
    assert_eq!(report["hierarchy"].array()[0]["worst"].string(), "x1.j1");
    assert_eq!(report["cutoff"].array()[0]["path"].string(), "joff");
}

#[test]
fn issue_1339_jfet_with_private_terminals_keeps_a_ranked_status_row() {
    let case = Case::new();
    case.write(
        "series.sp",
        "JFET terminal visibility
Vd d 0 3
.model j njf vto=-2
.model js njf vto=-2 rd=30 rs=15
J1 d 0 0 j
J2 d 0 0 js
.end",
    );
    let report = json::parse(&case.ok(&["op", "series.sp", "--info", "oppoint"]));
    let rows = report["rows"].array();
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0]["path"].string(), "j2");
    assert!(matches!(rows[0]["headroom"], Json::Null));
    assert!(rows[0]["status"].string().contains("RD/RS"));
    assert_eq!(rows[1]["region"].number(), 2.);
    assert_eq!(rows[1]["headroom"].number(), 1.);
}

#[test]
fn captab_jfet_pairs_match_low_frequency_ac_in_both_directions() {
    let case = Case::new();
    for series in ["", "rd=30 rs=15"] {
        for drive in ["d", "g", "s"] {
            let mut deck = format!("jfet\n.model j njf cgd=1p cgs=2p {series}\nJ1 d g s j m=2\n");
            for (pin, v) in [("d", 1.), ("g", -0.5), ("s", 0.)] {
                let ac = u8::from(pin == drive);
                deck.push_str(&format!("V{pin} {pin} 0 {v} ac {ac}\n"));
            }
            let t = case.table(&deck);
            for sense in ["d", "g", "s"].into_iter().filter(|pin| *pin != drive) {
                let (i, j, key) = if sense < drive {
                    (sense, drive, "total")
                } else {
                    (drive, sense, "total_ji")
                };
                let pair = t["pairs"]
                    .array()
                    .iter()
                    .find(|p| p["i"].string() == i && p["j"].string() == j);
                let cap = pair.map_or(0., |p| p[key].number());
                let ac = -case.ac_cap(&format!("v{sense}"));
                assert!(
                    (cap - ac).abs() < 1e-20,
                    "{series} {sense}/{drive}: {cap:e} vs {ac:e}"
                );
            }
        }
    }
}

#[test]
fn captab_ward_dutton_is_nonreciprocal_and_matches_fd() {
    let case = Case::new();
    for (model, sign) in [("nmos", 1.), ("pmos", -1.)] {
        for reverse in [false, true] {
            let (d, s) = if reverse { (0., sign) } else { (sign, 0.) };
            let deck=format!("* physical\n.model n {model} level=1 vto={} cox=0.004\nVd d 0 {d}\nVg g 0 {sign}\nVs s 0 {s}\nVb b 0 {s}\nM1 d g s b n w=3u l=1u m=2\n.end",0.4*sign);
            let report = case.table(&deck.replace("g s b n", "g s s n"));
            let row = &report["rows"].array()[0];
            conserved(row);
            assert_eq!(row["caps"]["law"].string(), "Charge");
            assert_eq!(row["caps"]["nets"].array()[3].string(), "s");
            assert_eq!(matches!(row["reversed"], Json::True), reverse);
            assert!((row["cgd_F"].number() - row["cdg_F"].number()).abs() > 1e-15);
            // Give S and B independent coordinates at the same voltage for FD.
            let c = parse_netlist(&deck).unwrap();
            let x = c.dc(0., &Backend::Auto).unwrap();
            let pins = ["d", "g", "s", "b"].map(|p| c.node(p).unwrap().0);
            for (j, &col) in pins.iter().enumerate() {
                let at = |dv| {
                    let mut bias = x.clone();
                    bias[col] += dv;
                    c.charges(&bias).unwrap()
                };
                let h = 1e-6;
                let (hi, lo) = (at(h), at(-h));
                for (i, &r) in pins.iter().enumerate() {
                    let fd = (hi[r] - lo[r]) / (2. * h);
                    let actual = row["caps"]["c"].at(4 * i + j);
                    assert!(
                        (fd - actual).abs() < 2e-21,
                        "{model} {reverse} {i} {j} {fd:e} {actual:e}"
                    );
                }
            }
        }
    }
}

#[test]
fn captab_meyer_gate_reports_simulated_law_not_probe_law() {
    let case = Case::new();
    for oxide in ["tox=5n", "cox=.004 xqc=1"] {
        let t=case.table(&format!("meyer\n.model n nmos level=1 {oxide} vto=.4 cgdo=1e-10 cj=.001 cjsw=1e-10 mj=0 mjsw=0\nVd d 0 1\nVg g 0 1\nM1 d g 0 0 n w=4u l=1u ad=1p pd=4u m=2\n.end"));
        let row = &t["rows"].array()[0];
        conserved(row);
        assert_eq!(row["caps"]["law"].string(), "Meyer");
        assert_eq!(
            row["cgd_F"].number().to_bits(),
            row["cdg_F"].number().to_bits()
        );
        assert!((row["cgd_F"].number() - 8e-16).abs() < 1e-26);
        assert!((row["cdb_F"].number() - 2.8e-15).abs() < 1e-25);
        assert!(!format!("{t:?}").contains("row["));
    }
}

#[test]
fn vbic_deck_names_survive_selection_noise_and_raw_output() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if !lib.is_file() {
        return;
    }
    let case = Case::new();
    case.write(
        "devices.sp",
        &format!(
            "devices
pre_osdi \"{}\"
Vc supply 0 2
Rc supply c 1k
Vb b 0 0.75 ac 1
Q2 c b 0 0 mm
NQ3 c b 0 0 mm
X1 c b cell
.subckt cell c b
Q1 c b 0 0 mm
.ends
.model mm npn level=9 is=1e-17 ibei=1e-19 vef=50 rcx=1 rci=1 rbx=1 rbi=1 re=1
.dc Vc 1 2 1
.noise v(c) Vb lin 1 1k 1k
.end",
            lib.display()
        ),
    );
    for kind in ["oppoint", "captab"] {
        let report = json::parse(&case.ok(&["op", "devices.sp", "--info", kind]));
        let mut paths: Vec<_> = report["rows"]
            .array()
            .iter()
            .map(|r| r["path"].string())
            .collect();
        paths.sort_unstable();
        assert_eq!(paths, ["nq3", "q2", "x1.q1"]);
    }
    let op = case.ok(&["op", "devices.sp", "--instance", "Q2"]);
    assert!(op.lines().nth(1).unwrap().starts_with("\"q2\","));
    let dc = case.ok(&["dc", "devices.sp", "--instance", "x1.q1"]);
    assert_eq!(dc.matches("\"x1.q1\",").count(), 2);
    let groups = case.ok(&["noise", "devices.sp", "--group-by", "instance"]);
    assert!(
        groups.contains(",\"q2\",") && groups.contains(",\"nq3\","),
        "{groups}"
    );
    case.ok(&["op", "devices.sp", "--raw-out", "op.raw", "--raw-ascii"]);
    let raw = fs::read_to_string(case.0.join("op.raw")).unwrap();
    for label in ["@q2[gm]", "@q.x1.q1[gm]", "@nq3[gm]"] {
        assert!(raw.contains(label), "{raw}");
    }
}

#[test]
fn vbic_output_conductance_matches_collector_sweep_and_preserves_native_go() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if !lib.is_file() {
        return;
    }
    let case = Case::new();
    case.write(
        "bias.sp",
        &format!(
            "forward active
pre_osdi \"{}\"
Vc c 0 1
Vb b 0 0.75
Q1 c b 0 0 mm
.model mm npn level=9 is=1e-17 ibei=1e-19 vef=50 rcx=1 rci=1 rbx=1 rbi=1 re=1
.dc Vc 0.99 1.01 0.02
.end",
            lib.display()
        ),
    );
    let report = json::parse(&case.ok(&["op", "bias.sp", "--info", "oppoint"]));
    let row = &report["rows"].array()[0];
    let gds = row["gds"].number();
    let raw = case.ok(&["op", "bias.sp", "--probe", "@q1[go]", "--raw-out", "q.raw"]);
    let go: f64 = raw.lines().nth(1).unwrap().parse().unwrap();
    assert_eq!(gds, -go);
    assert_eq!(row["gm_over_gds"].number(), row["gm"].number() / gds);
    assert_eq!(row["status"].string(), "fT unavailable");
    let dc = case.ok(&["dc", "bias.sp", "--probe", "i(vc)"]);
    let currents: Vec<f64> = dc
        .lines()
        .skip(1)
        .map(|s| s.split_once(',').unwrap().1.parse().unwrap())
        .collect();
    // The external slope includes small series resistance drops.
    let slope = (currents[0] - currents[1]) / 0.02;
    assert!(slope > 0. && (gds - slope).abs() < 0.01 * slope);
}

#[test]
fn spectre_info_and_capacitor_warning_keep_public_names() {
    let case = Case::new();
    let circuit = "simulator lang=spectre
model n mos1 type=n vto=0.5 kp=200u tox=10n
subckt stage (d g)
fet (d g 0 0) n w=10u l=1u
ends stage
supply (d 0) vsource dc=1
gate (g 0) vsource dc=1
x1 (d g) stage
switch1 (d g 0 0) n w=10u l=1u
hold (d 0) capacitor c=1p ic=0";
    case.write("info.scs", &format!("{circuit}\nop1 dc"));
    for kind in ["oppoint", "captab"] {
        let out = case.run(&["op", "info.scs", "--info", kind]);
        assert!(out.status.success(), "{out:?}");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            err.lines().any(|s| s.starts_with("hold: capacitor ic=")),
            "{err}"
        );
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let paths: Vec<_> = doc["rows"]
            .array()
            .iter()
            .map(|r| r["path"].string())
            .collect();
        assert_eq!(paths, ["x1.fet", "switch1"]);
        if kind == "oppoint" {
            assert_eq!(doc["hierarchy"].array()[0]["worst"].string(), "x1.fet");
        }
    }
    case.write("t.scs", &format!("{circuit}\ntr tran step=1n stop=2n infotimes=[0 1n] infoname=sample\nsample info what=oppoint where=rawfile"));
    case.ok(&["sim", "t.scs", "--probe", "v(d)", "--info-out", "info.json"]);
    let doc = json::parse(&fs::read_to_string(case.0.join("info.json")).unwrap());
    assert_eq!(doc["hierarchy"].array()[0]["worst"].string(), "x1.fet");
}

#[test]
fn psp_nqs_inactive_integrals_preserve_both_device_rows() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/psp103_nqs.osdi");
    if !lib.is_file() {
        eprintln!("skipping NQS sweep, missing {}", lib.display());
        return;
    }
    let case = Case::new();
    case.write(
        "nqs.sp",
        "NQS and MOS1
.param count=5
.step param count list 0 1 2 3 4 5 6 7 8 9
Vd d 0 1.2
Vg g 0 0.6
N1 d g 0 0 q w=2u l=130n
N2 d g 0 0 q w=2u l=130n m=2
M1 d g 0 0 nm w=2u l=1u
.model q pspnqs103va type=1 swnqs={count}
.model nm nmos level=1 vto=0.4 kp=100u
.op
.end",
    );
    for kind in ["oppoint", "captab"] {
        let run = |threads| {
            case.ok(&[
                "op",
                "nqs.sp",
                "--osdi",
                lib.to_str().unwrap(),
                "--info",
                kind,
                "--threads",
                threads,
            ])
        };
        let serial = run("1");
        assert_eq!(serial, run("4"));
        let report = json::parse(&serial);
        let rows = report["rows"].array();
        assert_eq!(rows.len(), 30);
        for point in 0..10 {
            let device = |path: &str| {
                rows.iter()
                    .find(|r| r["point"].number() == f64::from(point) && r["path"].string() == path)
                    .unwrap()
            };
            conserved(device("m1"));
            let single = device("n1");
            let double = device("n2");
            for row in [single, double] {
                conserved(row);
                assert_eq!(row["caps"]["reduction"].string(), "Schur1");
                assert!(row["cgg_F"].number() > 0.);
                assert!(row["gm"].number() > 0.);
            }
            for field in ["gm", "cgg_F"] {
                let expected = 2. * single[field].number();
                assert!(
                    (double[field].number() - expected).abs() <= 1e-10 * expected,
                    "{kind} {point} {field}"
                );
            }
        }
        eprintln!(
            "verified {kind} for {} NQS sweep rows with {}",
            rows.len(),
            lib.display()
        );
    }
}

#[test]
fn osdi_oppoint_parallel_copies_preserve_gm_id_and_ft() {
    let case = Case::new();
    for (model, card, device) in [
        ("bsim4_ecl", "nmos level=54", "M1 d g 0 0 dut l=1u w=3u"),
        ("psp103", "nmos level=103.6", "M1 d g 0 0 dut l=1u w=3u"),
        ("bsimbulk", "nmos level=77", "M1 d g 0 0 dut l=1u w=3u"),
        ("bsimsoi", "nmos level=70", "M1 d g 0 0 dut l=1u w=3u"),
        ("bsimcmg", "bsimcmg_va", "N1 d g 0 0 0 dut"),
        ("mextram505", "bjt505_va", "N1 d g 0 0 dut"),
        ("vbic_1p3", "vbic13_4t cje=1p", "N1 d g 0 0 dut"),
    ] {
        let lib = crate::osdi_dir::osdi_dir().join(format!("osdi/{model}.osdi"));
        if !lib.is_file() {
            assert_ne!(
                std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref(),
                Ok("1")
            );
            continue;
        }
        let bipolar = matches!(model, "mextram505" | "vbic_1p3");
        let vg = if bipolar { 0.75 } else { 1.1 };
        let mut reference = None;
        for (copies, instance) in [
            (1., device.to_owned()),
            (1., format!("{device} m=1")),
            (3., format!("{device} m=3")),
            (
                3.,
                format!(".subckt cell d g\n{device}\n.ends\nX1 d g cell m=3"),
            ),
        ] {
            case.write(
                "m.sp",
                &format!(
                    "copies\npre_osdi \"{}\"\n.model dut {card}\nVD d 0 1\nVG g 0 {vg}\n{instance}\n.dc VD 1 1 .1\n.end",
                    lib.display()
                ),
            );
            let dc = case.ok(&["dc", "--gm-id", "m.sp"]);
            let info = case.ok(&["op", "m.sp", "--info", "oppoint"]);
            let op = json::parse(&info);
            let fields: Vec<_> = dc.lines().nth(1).unwrap().split(',').skip(1).collect();
            let field = |i: usize| fields[i].parse::<f64>().unwrap();
            let row = &op["rows"].array()[0];
            let mut values = vec![field(1) / copies, row["gm"].number() / copies];
            if !bipolar {
                values.extend([
                    field(2) / copies,
                    field(5) / copies,
                    field(7) / copies,
                    field(8),
                    row["gds"].number() / copies,
                    row["cgg_F"].number() / copies,
                ]);
            }
            if model != "mextram505" {
                values.push(row["ft"].number());
            }
            let expected = reference.get_or_insert_with(|| values.clone());
            for (a, b) in expected.iter().zip(&values) {
                assert!(
                    a.abs() > 0. && (a - b).abs() <= 1e-7 * a.abs(),
                    "{model} {instance}: {a} vs {b}\n{dc}\n{info}"
                );
            }
        }
    }
}

#[test]
fn oppoint_margin_sort_worst_corner_all_families_1_to_20_threads() {
    let case = Case::new();
    let fixture =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    let library = native::build_dir().join("mos.osdi");
    native::compile(&fixture, &library, &[]);
    fs::copy(library, case.0.join("mos.osdi")).unwrap();
    case.write(
        "mix.sp",
        "mixed
.model bin mos4
.model n nmos level=1 vto=.4 cox=.004
.model p pmos level=1 vto=-.4 cox=.004
.model np npn cje=1p cjc=1p tf=1n rb=2 xcjc=.3
.model pn pnp cje=1p cjc=1p tf=1n
.subckt cell d g
Ma d g 0 0 n
Mb d g 0 0 n
.ends
.param bias=.6
.step param bias list .6 1.2
Vd d 0 1
Vg g 0 {bias}
Vb b 0 .65
Vn neg 0 -1
Vp pb 0 -.65
Mnative d g 0 0 bin rd=10
X1 d g cell
Mp neg neg 0 0 p
Moff d 0 0 0 n
Qn d b 0 np
Qp neg pb 0 pn
.end",
    );
    let run = |n| {
        case.ok(&[
            "op",
            "mix.sp",
            "--info",
            "oppoint",
            "--osdi",
            "mos.osdi",
            "--headroom-min",
            "0.25",
            "--threads",
            n,
        ])
    };
    let first = run("1");
    for n in ["2", "4", "8", "16", "20"] {
        assert_eq!(first, run(n));
    }
    let t = json::parse(&first);
    let rows = t["rows"].array();
    assert_eq!(rows.len(), 12);
    for r in rows {
        conserved(r);
    }
    for (point, r) in rows[..2].iter().enumerate() {
        assert_eq!(r["path"].string(), "mnative");
        assert_eq!(r["point"].number(), point as f64);
        assert_eq!(r["caps"]["reduction"].string(), "Schur1");
        assert!(matches!(r["headroom"], Json::Null));
        assert!(r["status"].string().contains("missing"));
    }
    assert!(rows[2..]
        .windows(2)
        .all(|p| p[0]["headroom"].number() <= p[1]["headroom"].number()));
    assert_eq!(rows[2]["path"].string(), "x1.ma");
    assert_eq!(rows[3]["path"].string(), "x1.mb");
    assert!(rows[2]["status"].string().contains("below"));
    for r in rows.iter().filter(|r| r["kind"].string() == "bjt") {
        assert_eq!(r["headroom_kind"].string(), "vbc");
        assert!((r["headroom"].number() - 0.35).abs() < 0.01);
        assert!(r["ft"].number() > 0.);
    }
    let p = rows.iter().find(|r| r["path"].string() == "mp").unwrap();
    assert!((p["headroom"].number() - 0.4).abs() < 1e-12);
    assert_eq!(t["cutoff"].array().len(), 2);
    assert_eq!(t["hierarchy"].array()[0]["point"].number(), 1.);
    let limited = json::parse(&case.ok(&[
        "op", "mix.sp", "--info", "oppoint", "--osdi", "mos.osdi", "--top-k", "1",
    ]));
    assert_eq!(limited["rows"].array().len(), 1);
    assert_eq!(limited["cutoff"].array().len(), 2);
    assert_eq!(limited["hierarchy"].array()[0]["point"].number(), 1.);
}

#[test]
fn infotimes_exact_landing_leaves_waveform_and_hash_bit_identical() {
    let case = Case::new();
    let deck = "simulator lang=spectre
V1 (in 0) vsource type=pulse val0=0 val1=1 delay=1n rise=1n fall=1n width=2n period=8n
V2 (supply 0) vsource dc=1
R1 (supply d) resistor r=1k
model n mos1 type=n vto=0.4 kp=1m lambda=0 cox=0 cgdo=0 cgso=0 cgbo=0 cj=0
M1 (d in 0 0) n w=2u l=1u
tr tran step=1n stop=4n";
    let args = [
        "sim",
        "--netlist",
        "t.scs",
        "--probe",
        "v(in)",
        "--profile",
        "--wave-grid",
        "accepted",
        "--wave-out",
        "t.zwf",
    ];
    let run = |args: &[&str]| {
        let o = case.run(args);
        assert!(o.status.success(), "{o:?}");
        let stderr = String::from_utf8(o.stderr).unwrap();
        let hash = stderr
            .split("trajectory_hash=")
            .nth(1)
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap();
        (fs::read(case.0.join("t.zwf")).unwrap(), hash.to_owned())
    };
    case.write("t.scs", deck);
    let expected = run(&args);
    assert_eq!(expected.1.len(), 16);
    let timed=format!("{deck} infotimes=[0 1n 1.675321n 4n] infoname=sample\nsample info what=oppoint where=rawfile\n");
    case.write("t.scs", &timed);
    let mut args = args.to_vec();
    args.extend(["--info-out", "i.json"]);
    assert_eq!(run(&args), expected);
    let t = json::parse(&fs::read_to_string(case.0.join("i.json")).unwrap());
    let rows: Vec<_> = t["rows"]
        .array()
        .iter()
        .chain(t["cutoff"].array())
        .collect();
    assert_eq!(rows.len(), 4);
    for time in [0_f64, 1e-9, 1.675321e-9, 4e-9] {
        let r = rows
            .iter()
            .find(|r| r["time"].number().to_bits() == time.to_bits())
            .unwrap();
        if time == 1.675321e-9 {
            assert!((r["volts"].at(1) - 0.675321).abs() < 1e-12);
            // The drain follows a parabola during the ramp. Interpolating
            // correct gate samples still misses this algebraic constraint.
            let expected = 1. - 0.275321_f64.powi(2);
            assert!((r["volts"].at(0) - expected).abs() < 1e-8, "{r:?}");
        }
    }
    for bad in [
        timed.replace("4n]", "5n]"),
        timed.replace("infoname=sample", "infoname=unknown"),
    ] {
        case.write("t.scs", &bad);
        case.reject(&args);
    }
    let (circuit, _) = deck.split_once("tr tran").unwrap();
    case.write("op.scs", &format!("{circuit}report info what=oppoint\n"));
    let dc = json::parse(&case.ok(&["op", "op.scs"]));
    assert_eq!(dc["cutoff"].array()[0]["path"].string(), "m1");
    case.reject(&["dc", "op.scs"]);
    case.write("t.scs", &timed.replace("oppoint", "captab"));
    assert_eq!(run(&args), expected);
    let tab = json::parse(&fs::read_to_string(case.0.join("i.json")).unwrap());
    assert_eq!(tab["rows"].array().len(), 4);
    for extra in [["--preset", "mx"], ["--rc-fmax", "1G"]] {
        let out = case.run(&[args.as_slice(), &extra].concat());
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("captab cannot use"));
    }
}

#[test]
fn captab_pex_delta_reconstructs_total_and_rejects_reduced_cc() {
    let case = Case::new();
    case.write(
        "p.sp",
        "pex\nVa a 0 1\nVb b 0 .5\nVc c 0 .25\nC1 a b 2f\n.end",
    );
    case.write(
        "w.spef",
        "*C_UNIT 1 FF *R_UNIT 1 OHM
*D_NET a 10 *CAP 1 a:1 b:1 3 2 a:1 4 3 a:1 c 3 *RES 1 a a:1 10 *END
*D_NET b 3 *CAP 1 b:1 a:1 3 *RES 1 b b:1 15 *END
*D_NET c 3 *CAP 1 c a:1 3 *END",
    );
    let args = ["op", "p.sp", "--info", "captab", "--parasitics", "w.spef"];
    let t = json::parse(&case.ok(&args));
    for n in ["1", "2", "4", "8", "16", "20"] {
        assert_eq!(
            case.ok(&args),
            case.ok(&[args.as_slice(), &["--threads", n]].concat())
        );
    }
    let pairs = t["pairs"].array();
    assert_eq!(pairs.len(), 3);
    for (p, (j, cc, cg, total)) in
        pairs
            .iter()
            .zip([("0", 0., 4., 4.), ("b", 3., 0., 5.), ("c", 3., 0., 3.)])
    {
        assert_eq!((p["i"].string(), p["j"].string()), ("a", j));
        for (key, value) in [("pex_Cc", cc), ("pex_Cg", cg), ("total", total)] {
            assert!((p[key].number() - value * 1e-15).abs() < 1e-27);
        }
        let delta = p["device_bias_shift"].number() + p["pex_Cc"].number() + p["pex_Cg"].number();
        assert!(
            (p["schematic"].number() + delta - p["total"].number()).abs()
                < 1e-12 * p["total"].number()
        );
    }
    // Collapse the same taps in an independently assembled charge Jacobian.
    let circuit = parse_netlist("* collapsed\nC1 a b 2f\nC2 a b 3f\nC3 a c 3f\nC4 a 0 4f").unwrap();
    let (_, q) = circuit.ac_jacobians(0., &[0.; 3]).unwrap();
    let a = circuit.node("a").unwrap().0;
    let sum = pairs.iter().map(|p| p["total"].number()).sum::<f64>();
    assert!((q.get(a, a) - sum).abs() <= 1e-12 * sum);
    for p in &pairs[1..] {
        let b = circuit.node(p["j"].string()).unwrap().0;
        assert!((q.get(a, b) + p["total"].number()).abs() <= 1e-12 * sum);
    }
    for extra in [["--preset", "mx"], ["--rc-fmax", "1G"]] {
        case.reject(&[args.as_slice(), &extra].concat());
    }
    case.write("w.spef", "*R_UNIT 1 OHM *D_NET a 0 *RES 1 a b 5 *END");
    case.reject(&args);

    // A real pin binding moves the transistor out of saturation. Verify
    // both directions against a second solve with the wire made explicit.
    let model = ".model n nmos level=1 vto=0.4 kp=100u cox=0.004";
    let load = "Rterm din 0 1k\nVg g 0 1.2\nM1 din g 0 0 n w=3u l=1u";
    case.write(
        "p.sp",
        &format!(
            "* bias\n{model}
Vsrc in 0 1
Xbank in cell
.subckt cell entry
Xlane entry load
.ends
.subckt load din
{load}
.ends
.end"
        ),
    );
    case.write("w.spef", include_str!("../../examples/route.spef"));
    let report = json::parse(&case.ok(&args));
    let worst = &report["pairs"].array()[0];
    assert_eq!(worst["i"].string(), "in");
    assert_eq!(worst["j"].string(), "xbank.xlane.g");
    assert!(worst["device_bias_shift"].number() > 2e-15);
    let c = parse_netlist(&format!(
        "* explicit\n{model}\nVsrc in 0 1\nRwire in din 1k\n{load}"
    ))
    .unwrap();
    let x = c.dc(0., &Backend::Auto).unwrap();
    let (_, q) = c.ac_jacobians(0., &x).unwrap();
    let [d, g] = ["din", "g"].map(|pin| c.node(pin).unwrap().0);
    let scale = q.get(d, g).abs() + q.get(g, d).abs();
    assert!((worst["device_ij"].number() - q.get(d, g)).abs() <= 1e-12 * scale);
    assert!((worst["device_ji"].number() - q.get(g, d)).abs() <= 1e-12 * scale);
    assert!(
        (worst["schematic"].number() + worst["delta"].number() + q.get(d, g)).abs()
            <= 1e-12 * scale
    );
}

#[test]
fn issue_1270_off_psp_internal_conductance_retains_gate_capacitance() {
    let path = crate::osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    if !path.is_file() {
        return;
    }
    let case = Case::new();
    let source = include_str!("../../../../tests/fixtures/issues/1270/psp.sp");
    // Include a conducting instance without sharing the driven gate.
    case.write(
        "off.sp",
        &source.replace(".op", "N2 d d 0 b nm w=1u l=0.13u\n.op"),
    );
    let run = |cmd, args: &[&str]| {
        let solve = |threads| {
            let mut options = vec![
                cmd,
                "off.sp",
                "--osdi",
                path.to_str().unwrap(),
                "--threads",
                threads,
            ];
            options.extend(args);
            case.ok(&options)
        };
        let single = solve("1");
        assert_eq!(single, solve("4"));
        single
    };
    let ac = run("ac", &["--probe", "i(vg)"]);
    assert_eq!(ac.lines().count(), 8);
    for mode in ["captab", "oppoint"] {
        let doc = json::parse(&run("op", &["--info", mode]));
        let rows = doc["rows"]
            .array()
            .iter()
            .chain(doc["cutoff"].array())
            .collect::<Vec<_>>();
        assert_eq!(rows.len(), 2);
        let off = rows.iter().find(|r| r["path"].string() == "n1").unwrap();
        conserved(off);
        let cgg = off["caps"]["c"].at(5);
        assert!((cgg - 3.024871879828185e-16).abs() < 1e-25);
        for row in ac.lines().skip(1) {
            let mut fields = row.split(',');
            let f = fields.next().unwrap().parse::<f64>().unwrap();
            let im = fields.nth(1).unwrap().parse::<f64>().unwrap();
            assert!((cgg + im / (std::f64::consts::TAU * f)).abs() < 1e-27);
        }
    }
}

#[test]
fn two_terminal_osdi_load_does_not_displace_transistor_margins() {
    let case = Case::new();
    let fixture =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    native::compile(&fixture, &case.0.join("res.osdi"), &[]);
    case.write(
        "stage.sp",
        "common source
Vdd vdd 0 1.8
Vg g 0 .8
N1 vdd out load
M1 out g 0 0 nch w=2u l=1u
.model load resistor r=10k
.model nch nmos level=1 vto=.5 kp=200u lambda=.05
.end",
    );
    let info = |kind, k| {
        json::parse(&case.ok(&[
            "op", "stage.sp", "--osdi", "res.osdi", "--info", kind, "--top-k", k,
        ]))
    };
    for k in ["1", "2"] {
        let report = info("oppoint", k);
        let rows = report["rows"].array();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0]["path"].string(), "m1");
        assert!(rows[0]["headroom"].number() > 1.);
    }
    let caps = info("captab", "2");
    assert!(caps["rows"]
        .array()
        .iter()
        .any(|r| r["path"].string() == "n1"));
}

#[test]
fn issue_1709_ft_uses_the_same_intrinsic_ports_with_series_resistance() {
    let case = Case::new();
    let ft = |deck: &str| {
        case.write("m.sp", deck);
        let doc = json::parse(&case.ok(&["op", "m.sp", "--info", "oppoint"]));
        doc["rows"].array()[0]["ft"].number()
    };
    for (param, pins, resistor, model, tolerance) in [
        ("rb=100", "c bi 0", "Rb b bi 100", "", 1e-5),
        ("rb=100", "c bi 0", "Rb b bi 100", "xcjc=0.5", 1e-5),
        // Constant CJC removes the bias dependence of the external
        // depletion capacitance on the DC drop across RB.
        ("rb=100", "c bi 0", "Rb b bi 100", "xcjc=0.5 mjc=0", 1e-12),
        ("re=5", "c b ei", "Re ei 0 5", "", 1e-5),
        ("rc=10", "ci b 0", "Rc c ci 10", "", 1e-5),
    ] {
        let bjt = |extra, nodes, card| {
            format!(
                "current driven BJT\n.model qm npn(is=1e-16 bf=100 vaf=50 cje=100f cjc=50f tf=10p {extra} {model})\n\
                 Q1 {nodes} qm\n{card}\nVc c 0 2\nIb 0 b dc 100u ac 1\n.end"
            )
        };
        let external = ft(&bjt("", pins, resistor));
        let internal = ft(&bjt(param, "c b 0", ""));
        assert!((external / 15.1e9 - 1.).abs() < 0.01);
        assert!(
            (internal / external - 1.).abs() < tolerance,
            "{param} {model}: {internal} vs {external}"
        );
    }
    let mos = |extra, source, card| {
        format!(
            "source degeneration\n.model nm nmos level=1 vto=0.5 kp=200u lambda=0.02 cgso=0.3n cgdo=0.3n {extra}\n\
             M1 d g {source} 0 nm w=20u l=1u\n{card}\nVd d 0 1.8\nVg g 0 1.5\n.end"
        )
    };
    let external = ft(&mos("", "si", "Rs si 0 500"));
    let internal = ft(&mos("rs=500", "0", ""));
    assert!((external / 33.5e9 - 1.).abs() < 0.01);
    assert!((internal / external - 1.).abs() < 1e-5);
}

#[test]
fn issue_1709_vbic_ft_matches_the_native_junction_estimate() {
    let lib = crate::osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if !lib.is_file() {
        return;
    }
    let case = Case::new();
    case.write(
        "bias.sp",
        &format!(
            "forward active\npre_osdi \"{}\"\nVc c 0 1\nVb b 0 0.75\nQ1 c b 0 0 mm\n\
             .model mm npn level=9 is=1e-17 ibei=1e-19 vef=50 rcx=1 rci=1 rbx=50 rbi=1 re=5 cje=1p cjc=0.1p\n.end",
            lib.display()
        ),
    );
    let report = json::parse(&case.ok(&["op", "bias.sp", "--info", "oppoint"]));
    let raw = case.ok(&["op", "bias.sp", "--probe", "@q1[ft]", "--raw-out", "q.raw"]);
    let native: f64 = raw.lines().nth(1).unwrap().parse().unwrap();
    assert!(native > 0.);
    assert_eq!(report["rows"].array()[0]["ft"].number(), native);
}
