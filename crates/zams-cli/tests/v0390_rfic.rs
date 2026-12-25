//! Exercise the public study command with and without installed SG13G2 engines.
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        Self(test_dir::create("rfic"))
    }

    fn file(&self, name: &str, body: &str) -> PathBuf {
        let path = self.0.join(name);
        fs::write(&path, body).unwrap();
        path
    }

    fn study(&self, tests: &str, code: i32) -> Json {
        let path = self.file(
            "plan.json",
            &format!(r#"{{"schema":"zams.rfic/1","tests":[{tests}]}}"#),
        );
        run(&path, &[], code)
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn invoke(path: &Path, args: &[&str], threads: &str, json: bool) -> Output {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.args(["study", "rfic"])
        .arg(path)
        .args(args)
        .args(["--threads", threads]);
    if json {
        cmd.arg("--json");
    }
    cmd.output().unwrap()
}

fn run(path: &Path, args: &[&str], code: i32) -> Json {
    let one = invoke(path, args, "1", true);
    let four = invoke(path, args, "4", true);
    for output in [&one, &four] {
        assert_eq!(output.status.code(), Some(code), "{output:?}");
        assert!(
            !String::from_utf8_lossy(&output.stderr).contains("panicked"),
            "{output:?}"
        );
    }
    // Include provenance, the entire ordered table, checks and diagnostics.
    let text = std::str::from_utf8(&one.stdout).unwrap();
    assert_eq!(text, std::str::from_utf8(&four.stdout).unwrap());
    let doc = json::parse(text);
    assert_eq!(doc["schema"].string(), "zams.result/2");
    assert_eq!(doc["exit_code"].number(), f64::from(code));
    doc
}

fn cell<'a>(run: &'a Json, row: usize, column: &str) -> &'a Json {
    let table = &run["table"];
    let i = table["columns"]
        .array()
        .iter()
        .position(|c| c["name"].string() == column)
        .unwrap();
    &table["rows"].array()[row].array()[i]
}

fn close(got: f64, expected: f64, tol: f64) {
    assert!(
        (got - expected).abs() <= tol,
        "{got} vs {expected} +/- {tol}"
    );
}

#[test]
fn rfic_native_pair_grades_nominal_and_hot_corners_in_manifest_order() {
    let plan = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/rfic/native.json");
    let doc = run(&plan, &[], 0);
    assert_eq!(doc["status"].string(), "PASS");
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 6);
    assert_eq!(doc["checks"].array().len(), 16);
    for check in doc["checks"].array() {
        let row = check["point"].number() as usize;
        assert!(check["object"]
            .string()
            .starts_with(&format!("row {row} at ")));
    }
    for (i, run) in runs.iter().enumerate() {
        let at = &run["coordinates"];
        assert_eq!(run["index"].number(), i as f64);
        assert_eq!(
            at["corner"].string(),
            if i < 3 { "typ" } else { "slow_hot" }
        );
        assert_eq!(at["temp_c"].number(), if i < 3 { 27. } else { 65. });
        assert_eq!(at["set"]["vcc"].number(), if i < 3 { 1.8 } else { 1.71 });
        assert_eq!(run["analysis"].string(), ["lna", "linearity", "pa"][i % 3]);
    }
    // Compare matched S21 and the HB sweep's independent Norton AC reference.
    for corner in runs.as_chunks::<3>().0 {
        assert_eq!(corner[0]["table"]["rows"].array()[1].at(0), 1e9);
        let gain = cell(&corner[0], 1, "gain_db").number();
        close(cell(&corner[1], 0, "gain_db").number(), gain, 1e-9);
        let linear = |metric| cell(&corner[1], 0, metric).number();
        close(linear("oip3_dbm") - linear("iip3_dbm"), gain, 1e-9);
        close(
            linear("output_p1db_dbm") - linear("input_p1db_dbm"),
            gain - 1.,
            0.02,
        );
        assert_eq!(corner[2]["table"]["rows"].array().len(), 3);
    }
    let nominal = |name| cell(&runs[0], 1, name).number();
    close(nominal("gain_db"), 8.18822, 1e-4);
    close(nominal("nf_db"), 2.45814, 1e-4);
    close(nominal("k"), 0.978794, 1e-5);
    close(nominal("b1f"), 1.059152, 1e-5);
    assert_eq!(nominal("stable"), 0.);
    assert_eq!(cell(&runs[3], 1, "stable").number(), 1.);
    assert!(cell(&runs[3], 1, "gain_db").number() < nominal("gain_db") - 0.5);
    close(cell(&runs[1], 0, "input_p1db_dbm").number(), -21.97, 0.02);
    close(cell(&runs[1], 0, "iip3_dbm").number(), -12.78, 0.02);
}

#[test]
fn rfic_cubic_intercepts_and_unbracketed_compression() {
    let f = Fixture::new();
    f.file("cubic.sp", include_str!("sp/cubic.sp"));
    let test = r#"{"name":"cubic","kind":"linearity","netlist":"cubic.sp",
        "f1_hz":"1meg","f2_hz":"1.25meg","p1db":true,"rs_ohm":40,"rl_ohm":80,
        "harmonics":5,"limits":{"min_input_p1db_dbm":-10,"min_iip3_dbm":0}}"#;
    let doc = f.study(test, 0);
    let row = &doc["runs"].array()[0];
    // Output peak = (4x - 9x^3)/2. Extrapolated equal-tone IM3 peak = 9x^3/2.
    let iip3 = 10. * (1000_f64 / 80. * 4. / 9.).log10();
    let p1db = iip3 + 10. * (1. - 10_f64.powf(-0.05)).log10();
    close(cell(row, 0, "input_p1db_dbm").number(), p1db, 0.02);
    close(cell(row, 0, "iip3_dbm").number(), iip3, 0.15);
    let shooting = test.replace(r#""harmonics":5"#, r#""engine":"shooting","samples":64"#);
    let doc = f.study(&shooting, 0);
    let row = &doc["runs"].array()[0];
    assert_eq!(row["coordinates"]["samples"].number(), 64.);
    close(cell(row, 0, "input_p1db_dbm").number(), p1db, 0.02);
    close(cell(row, 0, "iip3_dbm").number(), iip3, 0.15);
    f.study(&shooting.replace("1.25meg", "1.5meg"), 3);
    f.study(&shooting.replace("64", "19"), 3);
    let short = test.replace(r#""harmonics":5"#, r#""stop_dbm":-30,"harmonics":5"#);
    let doc = f.study(&short, 5);
    assert_eq!(doc["status"].string(), "INCONCLUSIVE");
    let row = &doc["runs"].array()[0];
    assert!(matches!(cell(row, 0, "input_p1db_dbm"), Json::Null));
    close(cell(row, 0, "iip3_dbm").number(), iip3, 0.15);
    assert!(doc["checks"].array().iter().any(
        |c| c["status"].string() == "INCONCLUSIVE" && c["reason"].string().contains("bracket")
    ));
}

const PA: &str = "Thevenin PA with independent collector and bias supplies
P1 in 0 port=1 z0=50
Rin in 0 150
Ebuf src 0 in 0 4
Rout src out 70
P2 out 0 port=2 z0=50
Vdd rail 0 2
Rdd rail 0 100
Vaux aux 0 1
Raux aux 0 200
.end
";

#[test]
fn rfic_load_planes_and_supply_accounting_match_thevenin() {
    let f = Fixture::new();
    f.file("pa.sp", PA);
    let tests = r#"{"name":"rlc","netlist":"pa.sp","kind":"pa","f1_hz":"1g","pin_dbm":0,
        "supply":"Vdd","loads_ohm":[[50,0],[75,25],[25,-30]],"limits":{"min_pae_pct":1}},
        {"name":"gamma","netlist":"pa.sp","kind":"pa","f1_hz":"1g","pin_dbm":0,
        "supply":"vDD","gamma":[[0,0],[0.2,0.3],[0,-0.5]],"harmonic_loads":"2:-1;3:1"}"#;
    let doc = f.study(tests, 0);
    let vin2 = 8. * 50. * 1e-3 * 0.75 * 0.75;
    let pin = vin2 / 300.;
    for run in doc["runs"].array() {
        assert_eq!(run["table"]["rows"].array().len(), 3);
        for i in 0..3 {
            let at = |s| cell(run, i, s).number();
            let (r, x) = (at("load_r_ohm"), at("load_x_ohm"));
            let denom = (r + 50.).powi(2) + x * x;
            close(at("gamma_re"), (r * r + x * x - 2500.) / denom, 1e-12);
            close(at("gamma_im"), 100. * x / denom, 1e-12);
            let pout = 16. * vin2 * r / (2. * ((70. + r).powi(2) + x * x));
            close(at("p_out_w"), pout, 1e-11);
            close(at("p_in_w"), pin, 1e-12);
            close(at("p_avail_w"), 0.001, 1e-12);
            close(at("p_supply_w"), 0.04, 1e-12);
            close(at("p_dc_w"), 0.045, 1e-12);
            close(at("efficiency_pct"), 100. * pout / 0.04, 1e-8);
            close(at("pae_pct"), 100. * (pout - pin) / 0.045, 1e-8);
            close(at("pae_available_pct"), 100. * (pout - 0.001) / 0.045, 1e-8);
        }
    }
}

#[test]
fn rfic_undecidable_harmonic_tuner_does_not_publish_a_partial_sweep() {
    let f = Fixture::new();
    f.file("native.inc", include_str!("rfic/native.inc"));
    f.file("pair.sp", include_str!("rfic/pair.sp"));
    let plan = f.file(
        "tuner.json",
        r#"{"schema":"zams.rfic/1","corners":[{"name":"tt","include":"native.inc"}],
        "tests":[{"name":"tuner","kind":"pa","netlist":"pair.sp","f1_hz":"1g",
        "pin_dbm":-24,"harmonics":13,"supply":"Vdd","gamma":[[0,0],[0.2,0.1]]}]}"#,
    );
    let doc = run(&plan, &[], 5);
    assert_eq!(doc["status"].string(), "INCONCLUSIVE");
    assert_eq!(
        doc["summary"]["reason_code"].string(),
        "StabilityUndecidable"
    );
    assert!(doc["runs"].array().is_empty());
}

#[test]
fn rfic_nonpositive_dc_is_inconclusive_and_bad_rail_is_input() {
    let f = Fixture::new();
    f.file(
        "pa.sp",
        &PA.replace("rail 0 2", "rail 0 0")
            .replace("Vaux aux 0 1", "Vaux aux 0 0"),
    );
    let test = r#"{"name":"tx","netlist":"pa.sp","kind":"pa","f1_hz":"1g",
        "pin_dbm":-15,"supply":"Vdd","limits":{"min_pae_pct":-10}}"#;
    let doc = f.study(test, 5);
    for check in doc["checks"].array() {
        assert_eq!(check["point"].number(), 0.);
    }
    for metric in ["efficiency_pct", "pae_pct", "pae_available_pct"] {
        assert!(matches!(
            cell(&doc["runs"].array()[0], 0, metric),
            Json::Null
        ));
    }
    let doc = f.study(&test.replace("Vdd", "bad"), 3);
    assert!(doc["diagnostics"].array()[0]["message"]
        .string()
        .contains("supply"));
}

#[test]
fn rfic_limits_include_late_rows_and_report_the_worst_frequency() {
    let f = Fixture::new();
    f.file("pair.sp", include_str!("rfic/pair.sp"));
    f.file("native.inc", include_str!("rfic/native.inc"));
    let grid = (1..=20)
        .map(|i| (i * 25_000_000).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let plan = f.file(
        "plan.json",
        &format!(
            r#"{{
        "schema":"zams.rfic/1","corners":[{{"name":"tt","include":"native.inc"}}],
        "tests":[{{"name":"lna","netlist":"pair.sp","kind":"lna",
        "frequencies_hz":[{grid},2000000000],"limits":{{"min_k":1,"min_stable":1}}}}]}}"#
        ),
    );
    let doc = run(&plan, &[], 1);
    let table = &doc["runs"].array()[0]["table"];
    assert_eq!(doc["status"].string(), "FAIL");
    assert_eq!(table["total_rows"].number(), 21.);
    assert_eq!(table["rows"].array().len(), 20);
    assert!(matches!(table["truncated"], Json::True));
    assert_eq!(
        cell(&doc["runs"].array()[0], 0, "frequency_hz").number(),
        2e9
    );
    for check in doc["checks"].array() {
        assert_eq!(check["status"].string(), "FAIL");
        assert_eq!(check["point"].number(), 20.);
        assert!(check["margin"].number() < 0.);
        assert!(check["object"].string().contains("row 20 at 2000000000 Hz"));
    }
    let full = |threads| {
        let dest = f.0.join(format!("report-{threads}.json"));
        let output = invoke(&plan, &["-o", dest.to_str().unwrap()], threads, false);
        assert_eq!(output.status.code(), Some(1), "{output:?}");
        fs::read_to_string(dest).unwrap()
    };
    let all = full("1");
    assert_eq!(all, full("4"));
    let doc = json::parse(&all);
    let run = &doc["runs"].array()[0];
    assert_eq!(run["table"]["rows"].array().len(), 21);
    assert_eq!(cell(run, 20, "frequency_hz").number(), 2e9);
    assert_eq!(cell(run, 20, "stable").number(), 0.);
    let one = invoke(&plan, &[], "1", false);
    let four = invoke(&plan, &[], "4", false);
    assert_eq!(one.stdout, four.stdout);
    assert!(String::from_utf8(one.stdout)
        .unwrap()
        .contains("FAIL tt.lna.min_k"));
}

#[test]
fn rfic_missing_model_is_never_an_offline_fallback() {
    let f = Fixture::new();
    f.file("pa.sp", PA);
    let spec = r#"{"schema":"zams.rfic/1","tests":[{"name":"sg13","netlist":"pa.sp",
        "kind":"pa","supply":"Vdd","f1_hz":"1g","pin_dbm":-20}]}"#;
    let path = f.file("plan.json", spec);
    let absent = f.0.join("missing-vbic.osdi");
    let cli = run(&path, &["--osdi", absent.to_str().unwrap()], 5);
    let path = f.file(
        "plan.json",
        &spec.replace(r#""tests":"#, r#""osdi":["missing-vbic.osdi"],"tests":"#),
    );
    let manifest = run(&path, &[], 5);
    for doc in [cli, manifest] {
        assert_eq!(doc["status"].string(), "INCONCLUSIVE");
        assert!(doc["runs"].array().is_empty());
        assert!(doc["checks"].array().is_empty());
        let message = doc["diagnostics"].array()[0]["message"].string();
        assert!(message.contains("MODEL_UNAVAILABLE") && message.contains("missing-vbic.osdi"));
    }
    // Even when the plan omits the library entirely, a VBIC card must
    // require its descriptor. No native BJT may stand in for level 9.
    f.file(
        "bare.sp",
        "Unbound HBT
P1 b 0 port=1 z0=50 dc=0.82
P2 c 0 port=2 z0=50 dc=1.5
Q1 c b 0 0 fast
.model fast npn level=9
.end
",
    );
    let doc = f.study(
        r#"{"name":"hbt","netlist":"bare.sp","kind":"lna","frequencies_hz":[1e9]}"#,
        3,
    );
    assert!(doc["runs"].array().is_empty());
    assert!(doc["diagnostics"].array()[0]["message"]
        .string()
        .contains("requires loaded OSDI descriptor vbic13_4t"));
}

#[test]
fn rfic_rejects_bad_plans_and_stages_late_deck_errors() {
    let f = Fixture::new();
    f.file("pa.sp", PA);
    let test =
        r#"{"name":"x","netlist":"pa.sp","kind":"pa","f1_hz":1e9,"pin_dbm":-20,"supply":"Vdd"}"#;
    for fields in [
        r#""gamma":[[1,0]]"#,
        r#""loads_ohm":[[0,50]]"#,
        r#""loads_ohm":[[50,0]],"gamma":[[0,0]]"#,
        r#""loads_ohm":[[50,0]],"harmonic_loads":"2:0""#,
        r#""harmonics":0"#,
        r#""f2_hz":1e9"#,
        r#""f1_hz":1e9"#,
        r#""spurious":true"#,
        r#""limits":{"min_k":1}"#,
        r#""limits":{"min_gain_db":2,"max_gain_db":1}"#,
    ] {
        f.study(&format!("{},{fields}}}", test.trim_end_matches('}')), 3);
    }
    f.study(&format!("{test},{test}"), 3);
    let second = test
        .replace("\"x\"", "\"late\"")
        .replace("pa.sp", "missing.sp");
    let doc = f.study(&format!("{test},{second}"), 3);
    assert!(doc["runs"].array().is_empty());
    assert!(doc["diagnostics"].array()[0]["message"]
        .string()
        .contains("late"));
    let path = f.file("plan.json", r#"{"schema":"zams.rfic/2","tests":[]}"#);
    run(&path, &[], 3);
    run(&path, &["--bogus"], 2);
    let help = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["study", "rfic", "--help"])
        .output()
        .unwrap();
    assert!(help.status.success());
    assert!(String::from_utf8(help.stdout)
        .unwrap()
        .contains("zams.rfic/1"));
}

fn sg13g2(engine: &str, card: &str) -> Option<(PathBuf, PathBuf)> {
    let Ok(bundle) = zams_cli::env_compat::osdi_dir(None) else {
        eprintln!("optional SG13G2 test skipped, no model store");
        return None;
    };
    // Plan paths are relative to the temporary copy of the fixture.
    let bundle = std::env::current_dir().unwrap().join(bundle);
    let lib = bundle.join("osdi").join(engine);
    let model = bundle
        .join("pdk_models/ihp-sg13g2-models/models")
        .join(card);
    if lib.is_file() && model.is_file() {
        eprintln!("using {} and {}", lib.display(), model.display());
        Some((lib, model))
    } else {
        eprintln!("optional SG13G2 test skipped, missing {engine} or {card}");
        None
    }
}

#[test]
fn rfic_optional_sg13g2_vbic_lna_and_pa() {
    let Some((lib, model)) = sg13g2("vbic_1p3.osdi", "cornerHBT.lib") else {
        return;
    };
    let f = Fixture::new();
    f.file("pair.sp", include_str!("rfic/pair.sp"));
    f.file("hbt.sp", include_str!("rfic/hbt.sp"));
    f.file(
        "hbt_typ.inc",
        &include_str!("rfic/hbt_typ.inc").replace(
            "bundle/pdk_models/ihp-sg13g2-models/models/cornerHBT.lib",
            model.to_str().unwrap(),
        ),
    );
    let path = f.file(
        "sg13g2.json",
        &include_str!("rfic/sg13g2.json").replace(
            r#""bundle/osdi/vbic_1p3.osdi""#,
            &zams_cli::quote_json(lib.to_str().unwrap()),
        ),
    );
    let doc = run(&path, &[], 0);
    let runs = doc["runs"].array();
    assert_eq!(runs[2]["coordinates"]["engine"].string(), "shooting");
    // Independent ngspice 47 transients of pair.sp at 512 samples/ns.
    // Use 50 ohm Thevenin drive and differential load. After 8 ns settling,
    // the -60 dBm reference gives a 1 dB crossing between -16.74 and -16.72.
    // At -44 dBm/tone the 100 ns DFT gives -39.71159 dBm at 1 GHz and
    // -113.74924 dBm at 990 MHz. The full two-tone IIP3 checks shooting PAC.
    close(
        cell(&runs[2], 0, "input_p1db_dbm").number(),
        -16.73048,
        0.05,
    );
    close(cell(&runs[2], 0, "iip3_dbm").number(), -6.98117, 0.05);
    close(cell(&runs[0], 0, "nf_db").number(), 3.93, 0.1);
    close(cell(&runs[1], 0, "p_out_w").number(), 16e-6, 1e-6);
    assert_ne!(
        cell(&runs[1], 0, "pae_pct").number(),
        cell(&runs[1], 1, "pae_pct").number()
    );
}

#[test]
fn rfic_optional_sg13g2_psp103_lna() {
    let Some((lib, model)) = sg13g2("psp103.osdi", "cornerMOSlv.lib") else {
        return;
    };
    let f = Fixture::new();
    f.file(
        "mos.sp",
        &include_str!("sp/sg13g2_lna.sp").replace(
            "bundle/pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib",
            &format!("\"{}\"", model.display()),
        ),
    );
    let path = f.file(
        "mos.json",
        r#"{"schema":"zams.rfic/1","tests":[
        {"name":"mos","netlist":"mos.sp","kind":"lna","frequencies_hz":[1e9,2e9,3e9],
         "limits":{"min_gain_db":12,"max_nf_db":2}}]}"#,
    );
    let doc = run(&path, &["--osdi", lib.to_str().unwrap()], 0);
    let run = &doc["runs"].array()[0];
    assert_eq!(run["coordinates"]["temp_c"].number(), 16.85);
    close(cell(run, 1, "gain_db").number(), 15.31, 0.2);
}

#[test]
fn rfic_optional_sg13g2_psp103_drain_efficiency_matches_transient_dft() {
    let Some((lib, model)) = sg13g2("psp103.osdi", "cornerMOSlv.lib") else {
        return;
    };
    let f = Fixture::new();
    f.file(
        "mospa.sp",
        &include_str!("rfic/mospa.sp").replace(
            "bundle/pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib",
            model.to_str().unwrap(),
        ),
    );
    let path = f.file(
        "mospa.json",
        &include_str!("rfic/mospa.json").replace(
            r#""bundle/osdi/psp103.osdi""#,
            &zams_cli::quote_json(lib.to_str().unwrap()),
        ),
    );
    let doc = run(&path, &[], 0);
    let run = &doc["runs"].array()[0];
    // ngspice 47, mos_tt. Replace P1 with sin(0.6 0.2 100meg) in 50 ohms,
    // P2 with the specified series C-L-R. Linearize the last of 20 periods
    // at 512 samples/period. Pout = 2 Re(Vdrain[1] conj(Iload[1])).
    // Columns are fundamental output (uW), accepted input (uW), PAE and
    // drain efficiency (%), with DC power from time-averaged source currents.
    let oracle = [
        [444.39718, 69.13321, 5.33145, 6.31364],
        [393.15094, 69.03700, 4.57286, 5.54689],
        [452.45322, 69.19872, 5.52852, 6.52672],
    ];
    for (i, [pout, pin, pae, drain]) in oracle.into_iter().enumerate() {
        let at = |s| cell(run, i, s).number();
        close(1e6 * at("p_out_w"), pout, 0.5);
        close(1e6 * at("p_in_w"), pin, 0.1);
        close(at("pae_pct"), pae, 0.02);
        close(at("efficiency_pct"), drain, 0.02);
    }
}
