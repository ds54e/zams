//! Exercise HB and the shared probe binders through the public CLI.

use crate::{
    json::{self, Json},
    test_dir,
};
use std::{fs, path::PathBuf, process::Command};

const DIVIDER: &str = "Driven divider
Vsig in 0 DC 0 AC 1 SIN(0 1 1k)
R1 in out 1k
R2 out 0 1k
.hb 1k 3
.end
";

struct Deck(PathBuf);

impl Deck {
    fn new(text: &str) -> Self {
        let dir = test_dir::create("hb-probe");
        fs::write(dir.join("test.sp"), text).unwrap();
        Self(dir)
    }

    fn run(&self, args: &[&str], threads: &str, code: i32) -> (String, String) {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .args(["--netlist", "test.sp", "--threads", threads])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(!err.contains("panicked"), "{args:?} {err}");
        let text = if args.ends_with(&["-o", "full.json"]) {
            std::fs::read_to_string(self.0.join("full.json")).unwrap()
        } else {
            String::from_utf8(out.stdout).unwrap()
        };
        let text = if args.contains(&"--json") || args.ends_with(&["-o", "full.json"]) {
            crate::wave_a::result::serial_provenance(&text)
        } else {
            text
        };
        (text, err)
    }

    fn report(&self, args: &[&str], code: i32) -> Json {
        let args = [args, &["--json"]].concat();
        let (one, err) = self.run(&args, "1", code);
        let (four, other) = self.run(&args, "4", code);
        assert_eq!(err, other);
        if code != 0 {
            assert_eq!(err.lines().count(), 1, "{err}");
        }
        // The result envelope records the requested thread count.
        assert_eq!(one, four);
        let doc = json::parse(&one);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["exit_code"].number(), f64::from(code));
        doc
    }

    fn reject(&self, args: &[&str], code: i32, reason: &str) {
        let doc = self.report(args, code);
        assert!(doc["runs"].array().is_empty(), "{doc:?}");
        assert!(doc["artifacts"].array().is_empty(), "{doc:?}");
        let message = doc["diagnostics"].array()[0]["message"].string();
        assert!(message.contains(reason), "{args:?} {message}");
    }

    fn parity(&self, options: &[&str]) -> (String, Json) {
        let table = |format| {
            let args = [&["hb"][..], options, format].concat();
            let one = self.run(&args, "1", 0);
            assert_eq!(one, self.run(&args, "4", 0), "{args:?}");
            one.0
        };
        let csv = table(&["--format", "csv"]);
        let doc = json::sweep_table(&table(&["-o", "full.json"]));
        let rows = doc["rows"].array();
        assert!(!rows.is_empty());
        assert_eq!(csv.lines().count(), rows.len() + 1);
        for row in rows {
            assert_eq!(row.array().len(), doc["columns"].array().len());
            for value in row.array() {
                if let Json::Number(v) = value {
                    assert!(v.is_finite(), "{row:?}");
                }
            }
        }
        (csv, doc)
    }
}

impl Drop for Deck {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn malformed_grids_are_input_errors_even_when_only_the_solver_knows_the_limit() {
    let d = Deck::new(DIVIDER);
    let base = ["hb", "--probe", "v(out)"];
    for hz in ["0", "-0", "-1", "1e-999"] {
        d.reject(&[&base[..], &["--fund", hz]].concat(), 3, "positive --fund");
    }
    // Driven decks parse the scalar while checking source periodicity.
    for hz in ["NaN", "inf", "-Inf", "1e999"] {
        d.reject(
            &[&base[..], &["--fund", hz]].concat(),
            3,
            "non-finite scalar",
        );
    }
    d.reject(
        &[&base[..], &["--fund", "1λ"]].concat(),
        3,
        "invalid scalar",
    );
    for k in [
        "0",
        "-1",
        "1.5",
        "32",
        "1,2",
        "18446744073709551616",
        "1e999",
    ] {
        d.reject(&[&base[..], &["--harmonics", k]].concat(), 3, "harmonics");
    }
    for (options, reason) in [
        (vec!["--fund", "1e308"], "grid overflow"),
        (
            vec!["--fund", "1e307", "--harmonics", "1"],
            "InvalidFrequency",
        ),
        (vec!["--tones", "0,1.1k"], "InvalidFrequency"),
        (vec!["--fund2", "-1"], "InvalidFrequency"),
        (vec!["--tones", "1k,NaN"], "--tones"),
        (vec!["--tones", "1k,2k,3k"], "ToneCount"),
        (
            vec!["--tones", "1k,1.1k", "--harmonics", "8"],
            "SampleLimit",
        ),
    ] {
        d.reject(&[&base[..], &options].concat(), 3, reason);
    }
    for k in ["0", "0,2", "1,0", &format!("{},1", usize::MAX)] {
        d.reject(
            &[&base[..], &["--tones", "1k,1.1k", "--harmonics", k]].concat(),
            3,
            "InvalidHarmonics",
        );
    }
    // Oversampling is a solver API option, outside the CLI flag set.
    for factor in ["0", "999999999"] {
        d.reject(
            &[&base[..], &["--oversampling", factor]].concat(),
            2,
            "unknown option",
        );
    }
}

#[test]
fn malformed_hb_cards_cannot_supply_a_default_grid() {
    for (card, reason) in [
        ("0 1", "positive fundamental"),
        ("1e999 1", "non-finite"),
        ("1k 0", "positive integer"),
        ("1k 1.5", "positive integer"),
        ("1k 32", "1 through 31"),
    ] {
        let d = Deck::new(&DIVIDER.replace(".hb 1k 3", &format!(".hb {card}")));
        d.reject(&["hb", "--probe", "v(out)"], 3, reason);
    }
}

#[test]
fn bad_noise_offsets_never_publish_an_orbit_or_partial_table() {
    let d = Deck::new(
        "Autonomous oscillator
L1 tank 0 50n
C1 tank 0 200p
Rloss tank 0 1meg
Blimit tank 0 I=-2u*v(tank)+1.3333333333333333u*v(tank)*v(tank)*v(tank)
.hb auto 50meg 15 v(tank)
.end",
    );
    let path = d.0.join("keep.csv");
    fs::write(&path, "original").unwrap();
    d.reject(
        &["hb", "--fund", "NaN"],
        3,
        "--fund requires a finite number",
    );
    for (grid, reason) in [
        (vec!["1k,-1"], "nonnegative"),
        (vec!["0", "--flicker"], "positive"),
        (vec!["1k,NaN"], "finite"),
        (vec!["--frequency", "1k,Inf"], "finite"),
        (vec!["1k,,2k"], "--pnoise"),
        (vec!["1k", "--start", "20"], "only one"),
        (vec!["1k", "--jitter-band", "2,1"], "--jitter-band"),
        (vec!["1k", "--flicker", "--jitter-band", "0,1"], "LO > 0"),
        (
            vec!["--start", "2", "--stop", "1", "--points", "2"],
            "endpoints",
        ),
        (
            vec!["--start", "1", "--stop", "2", "--points", "0"],
            "count",
        ),
        (
            vec!["--start", "1", "--stop", "2", "--points", "1000001"],
            "limit",
        ),
    ] {
        let args = [&["hb", "--ppv-out", "keep.csv", "--pnoise"][..], &grid].concat();
        d.reject(&args, 3, reason);
        assert_eq!(fs::read_to_string(&path).unwrap(), "original");
    }
    // White diffusion permits a zero offset. Both runs must publish the same PPV digest.
    let doc = d.report(&["hb", "--ppv-out", "keep.csv", "--pnoise", "0,1k"], 0);
    assert_eq!(doc["artifacts"].array().len(), 1);
    assert!(fs::read_to_string(path)
        .unwrap()
        .starts_with("theta_rad,row,ppv,omega0_ppv\n"));
}

#[test]
fn forced_noise_rejects_the_entire_offset_list() {
    let forced = Deck::new(DIVIDER);
    for (offset, reason) in [
        ("-1", "nonnegative"),
        ("1,-1", "nonnegative"),
        ("NaN", "--pnoise"),
        ("1,inf", "--pnoise"),
        (",1", "--pnoise"),
        ("1,", "--pnoise"),
    ] {
        let args = ["hb", "--probe", "v(out)", "--pnoise", offset];
        forced.reject(&args, 3, reason);
        assert!(forced.run(&args, "1", 3).0.is_empty());
    }
}

#[test]
fn invalid_probes_are_diagnosed_in_terminal_order_after_syntax_checks() {
    let d = Deck::new(DIVIDER);
    d.reject(&["hb", "--probe", ""], 2, "empty argument");
    for (probe, reason) in [
        ("v()", "nonempty"),
        ("i( )", "branch"),
        ("v(,in)", "node"),
        ("v(out, )", "reference node"),
        ("v(out,in,0)", "one or two"),
        ("i(vsig,r1)", "one branch"),
        ("v(v(in))", "unexpected character"),
        ("v(out,i(vsig))", "reference node"),
        ("v(out", "expected"),
        ("i(vsig))", "unexpected character"),
        ("v(out),v(in)", "invalid measurement"),
        ("v(λ)", "λ"),
        ("i(🪐)", "🪐"),
        ("λ\nv(out)", r"λ\nv"),
        ("v(missing,x..y)", "reference node"),
        ("v(first,last)", "unknown probe v(first)"),
        ("v(out,last)", "unknown measurement node last"),
        ("i(missing)", "unknown probe i(missing)"),
        ("i(r1)", "unknown probe i(r1)"),
    ] {
        d.reject(&["hb", "--probe", probe], 3, reason);
    }
    d.reject(
        &["hb", "--probe", "i(missing)", "--pnoise", "3"],
        3,
        "unknown probe i(missing)",
    );
    for list in ["v(in),", ",v(in)", "v(in),,v(out)", "v(in),i(vsig"] {
        d.reject(&["dc", "--probe", list], 3, "invalid --probe");
    }
    d.reject(
        &["dc", "--probe", "v(out),V(OUT)", "--raw-out", "bad.raw"],
        3,
        "ambiguous RAW",
    );
    assert!(!d.0.join("bad.raw").exists());
}

#[test]
fn ambiguous_dotted_names_require_escapes_and_branch_aliases_keep_their_labels() {
    let d = Deck::new(
        "Dotted names
.subckt cell p
Vs a p SIN(0 1 1k)
R1 a p 1k
.ends
X1 0 cell
X.1 0 cell
Vtop x.1.a 0 SIN(0 2 1k)
.hb 1k 1
.end",
    );
    d.reject(&["hb", "--probe", "v(x.1.a)"], 3, "ambiguous SPICE name");
    for (probe, peak) in [
        ("v(x%2e1.a)", 1.),
        ("v(x%2e1%2ea)", 2.),
        ("i(x1.vs)", 0.001),
        ("i(v.x1.vs)", 0.001),
    ] {
        let (_, doc) = d.parity(&["--probe", probe]);
        let h1 = &doc["rows"].array()[1];
        assert_eq!(h1.array()[0].string(), probe);
        assert_eq!(h1.at(4), peak);
    }
}

#[test]
fn divider_preserves_release_bytes_and_harmonic_limits() {
    let d = Deck::new(DIVIDER);
    let (csv, doc) = d.parity(&["--probe", "V(OUT, IN)"]);
    assert_eq!(
        csv,
        "probe,fundamental_hz,harmonic,frequency_hz,amplitude,phase_deg,thd_percent\n\
         \"v(out, in)\",1000,0,0,0,0,0\n\
         \"v(out, in)\",1000,1,1000,0.5,90,0\n\
         \"v(out, in)\",1000,2,2000,0,0,0\n\
         \"v(out, in)\",1000,3,3000,0,0,0\n"
    );
    assert_eq!(doc["rows"].array()[1].array()[0].string(), "v(out, in)");
    for k in [1, 31] {
        let (_, doc) = d.parity(&["--probe", "I(Vsig)", "--harmonics", &k.to_string()]);
        let rows = doc["rows"].array();
        assert_eq!(rows.len(), k + 1);
        assert_eq!(rows[1].at(4), 0.0005);
        assert_eq!(rows[k].at(3), 1000. * k as f64);
    }
    let (_, summary) = d.parity(&["--probe", "v(out)", "--report", "summary"]);
    assert!(matches!(
        &summary["rows"].array()[0].array()[6..],
        [Json::Null, Json::Null]
    ));
}

#[test]
fn stepped_spectra_and_noise_retain_request_order_at_one_and_four_threads() {
    let sweep = Deck::new(&DIVIDER.replace(
        "R2 out 0 1k",
        ".step param load list 1k 3k 250 4k\nR2 out 0 {load}",
    ));
    let (csv, doc) = sweep.parity(&["--probe", "v(out)"]);
    let rows = doc["rows"].array();
    assert_eq!(rows.len(), 16);
    let result = sweep.report(&["hb", "--probe", "v(out)"], 0);
    assert_eq!(
        result["runs"].array()[0]["table"]["rows"].array().len(),
        rows.len()
    );
    for (i, (line, row)) in csv.lines().skip(1).zip(rows).enumerate() {
        let load = [1000, 3000, 250, 4000][i / 4];
        let h = i % 4;
        assert!(line.starts_with(&format!(r#"{load},"v(out)",1000,{h},"#)));
        assert_eq!(row.at(0), f64::from(load));
        assert_eq!(row.at(3), h as f64);
    }
    let d = Deck::new(DIVIDER);
    // Total noise permits DC and half harmonics, including repeated requests.
    let (csv, doc) = d.parity(&["--probe", "v(out)", "--pnoise", "500,3,3,0"]);
    let offsets = [500, 3, 3, 0];
    assert_eq!(doc["rows"].array().len(), offsets.len());
    for ((line, row), hz) in csv.lines().skip(1).zip(doc["rows"].array()).zip(offsets) {
        assert!(line.starts_with(&format!("{hz},")));
        assert_eq!(row.at(0), f64::from(hz));
        assert!(row.at(1) > 0.);
    }
}

#[test]
fn two_tone_lattice_and_pxf_sources_are_stably_ordered() {
    let d = Deck::new(
        "Two tones in reverse source order
Vz in 0 AC 1 SIN(0 1 1k)
Va ref 0 SIN(0 0.1 1.1k)
Rin in out 1k
Rref out ref 1k
.end",
    );
    let base = [
        "--probe",
        "v(out)",
        "--tones",
        "1k,1.1k",
        "--harmonics",
        "2",
    ];
    let (_, doc) = d.parity(&base);
    let bins = doc["rows"]
        .array()
        .iter()
        .map(|r| (r.at(1), r.at(2), r.at(3)))
        .collect::<Vec<_>>();
    assert_eq!(
        bins,
        [
            (0., 0., 0.),
            (0., 1., 1100.),
            (0., 2., 2200.),
            (1., -1., -100.),
            (1., 0., 1000.),
            (1., 1., 2100.),
            (2., 0., 2000.)
        ]
    );
    let (_, doc) = d.parity(&[&base[..], &["--pxf", "10", "--sideband", "0,0"]].concat());
    let sources: Vec<_> = doc["rows"]
        .array()
        .iter()
        .map(|row| row.array()[4].string())
        .collect();
    assert_eq!(sources, ["va", "vz"]);
}

const MIXER: &str = include_str!("../../examples/rf_imd3.sp");
const MOS1: &str = include_str!("../../examples/rf_imd3_mos.sp");

fn field<'a>(table: &'a Json, row: usize, key: &str) -> &'a Json {
    let i = table["columns"]
        .array()
        .iter()
        .position(|v| v.string() == key)
        .unwrap();
    &table["rows"].array()[row].array()[i]
}

// Independent steady-state reference. Solve the Shockley junction KCL at
// uniform times over one 1 MHz beat, then apply the exact buffered RC response
// to five bins of the direct Fourier sum. No HB or simulator calls.
fn mixer_reference(peak: f64, upper: bool) -> [f64; 5] {
    use std::f64::consts::TAU;
    const N: usize = 65536;
    let vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
    let bins = [1000, 1001, 999, 1002, 1];
    let mut sums = [(0_f64, 0_f64); 5];
    for j in 0..N {
        let angle = |k: usize| TAU * ((k * j) % N) as f64 / N as f64;
        let mut drive = 0.55 + peak * (angle(1000) + 15_f64.to_radians()).sin();
        if upper {
            drive += peak * (angle(1001) + 70_f64.to_radians()).sin();
        }
        let mut v = 0.51_f64;
        for _ in 0..6 {
            let current = 1e-12 * (v / vt).exp();
            let kcl = (v - drive) / 50. + v / 1000. + current - 1e-12;
            v -= kcl / (0.021 + current / vt);
        }
        for ((re, im), k) in sums.iter_mut().zip(bins) {
            let (s, c) = angle(k).sin_cos();
            *re += (v - 0.51) * c;
            *im -= (v - 0.51) * s;
        }
    }
    std::array::from_fn(|i| {
        let (re, im) = sums[i];
        let omega = TAU * bins[i] as f64 * 1e6;
        let peak_out = 2. * re.hypot(im) / N as f64 * 3. / 1.75_f64.hypot(omega * 75. * 5e-12);
        10. * (1000. * peak_out.powi(2) / 200.).log10()
    })
}

#[test]
fn hb_imd3_two_tone_diode_matches_beat_dft_and_cubic_slope() {
    let d = Deck::new(MIXER);
    let mut previous = None;
    for delta_db in [0., -3.] {
        let peak = 1e-3 * 10_f64.powf(delta_db / 20.);
        let drive = format!("vpk={peak}");
        let options = [
            "--imd3",
            "--tones",
            "1g,1.001g",
            "--probe",
            "v(out)",
            "--rs",
            "50",
            "--rl",
            "100",
            "--set",
            &drive,
        ];
        let (_, doc) = d.parity(&options);
        let args = [&["hb", "--json"][..], &options].concat();
        let one = d.run(&args, "1", 0);
        assert_eq!(one, d.run(&args, "4", 0));
        let result = json::parse(&one.0);
        assert_eq!(result["status"].string(), "PASS");
        let columns = result["runs"].array()[0]["table"]["columns"].array();
        for (name, unit) in [
            ("im3_hz", "Hz"),
            ("fund_v", "V"),
            ("im3_v", "V"),
            ("fund_dbm", "dBm"),
            ("im3_dbm", "dBm"),
            ("im3_dbc", "dBc"),
            ("worst_im3_dbc", "dBc"),
            ("im2_diff_dbc", "dBc"),
            ("im3_drift_db", "dB"),
        ] {
            let column = columns.iter().find(|c| c["name"].string() == name).unwrap();
            assert_eq!(column["unit"].string(), unit, "{name}");
        }
        assert_eq!(result["runs"].array()[0]["stability"].string(), "STABLE");
        let rows = doc["rows"].array();
        assert_eq!(rows.len(), 2);
        let reference = mixer_reference(peak, true);
        let pin = 10. * (1000. * peak.powi(2) / (8. * 50.)).log10();
        let unblocked = mixer_reference(peak, false)[0];
        let mut levels = [[0.; 3]; 2];
        for (i, side) in ["lower", "upper"].into_iter().enumerate() {
            let val = |key| field(&doc, i, key).number();
            assert_eq!(field(&doc, i, "side").string(), side);
            assert_eq!(val("carrier_hz"), [1e9, 1.001e9][i]);
            assert_eq!(val("im3_hz"), [999e6, 1.002e9][i]);
            assert!(matches!(field(&doc, i, "converged"), Json::True));
            assert!((0. ..=1e-12).contains(&val("residual_inf")));
            assert!((0. ..=1e-6).contains(&val("truncation_defect")));
            assert!((0. ..=0.1).contains(&val("im3_drift_db")));
            let fund = reference[i];
            let im3 = reference[i + 2];
            let half_gap = (fund - im3) / 2.;
            for (key, expected) in [
                ("pin_dbm", pin),
                ("fund_dbm", fund),
                ("im3_dbm", im3),
                ("im3_dbc", im3 - fund),
                ("gain_db", fund - pin),
                ("iip3_dbm", pin + half_gap),
                ("oip3_dbm", fund + half_gap),
                ("im2_diff_dbc", reference[4] - reference[0]),
                (
                    "worst_im3_dbc",
                    (reference[2] - reference[0]).max(reference[3] - reference[1]),
                ),
            ] {
                assert!(
                    (val(key) - expected).abs() <= 1e-4,
                    "{side} {key} {expected} {doc:?}"
                );
            }
            assert!((val("blocker_gain_db") - (reference[0] - unblocked)).abs() < 1e-6);
            levels[i] = [val("fund_dbm"), val("im3_dbm"), val("iip3_dbm")];
        }
        if let Some(stronger) = previous.replace(levels) {
            for ([f, p, ip], [f0, p0, ip0]) in levels.into_iter().zip(stronger) {
                assert!((f - f0 + 3.).abs() < 0.001);
                assert!((p - p0 + 9.).abs() < 0.01);
                assert!((ip - ip0).abs() <= 0.05);
            }
        }
    }
}

#[test]
fn hb_summary_keeps_doubler_and_regular_sweep_points() {
    let deck = Deck::new(
        "Frequency doubler
.param k=0
.step param k list 1 0
V1 in 0 SIN(0 1 1meg)
Ri in 0 1k
B1 out 0 V=v(in)^2+k*v(in)
Ro out 0 1k
.hb 1meg 5
.end",
    );
    let (csv, table) = deck.parity(&["--probe", "v(out)", "--report", "summary"]);
    assert_eq!(table["rows"].array().len(), 2);
    assert!((field(&table, 0, "thd_percent").number() - 50.).abs() < 1e-10);
    assert!((field(&table, 1, "dc").number() - 0.5).abs() < 1e-12);
    assert!(field(&table, 1, "amplitude").number().abs() < 1e-12);
    for column in ["thd_percent", "hd2_dbc", "hd3_dbc"] {
        assert!(matches!(field(&table, 1, column), Json::Null));
    }
    assert!(csv.lines().nth(2).unwrap().ends_with(",,,"));
}

#[test]
fn rf_nf_omits_model_flicker_but_keeps_white_noise() {
    let mixer = "Diode mixer
Vlo lo 0 SIN(0.3 0.5 1g)
Rlo lo a 50
P1 rf 0 port=1 z0=50
Crf rf a 100p
D1 a o q
.model q d(is=1e-14)
P2 o 0 port=2 z0=300
Co o 0 2p
.hb 1g 25
.end";
    let args = [
        "rf",
        "--nf",
        "--engine",
        "hb",
        "--ref-sideband",
        "1",
        "--frequency",
        "50meg",
        "--json",
    ];
    let (reference, _) = Deck::new(mixer).run(&args, "1", 0);
    let deck = Deck::new(&mixer.replace("is=1e-14", "is=1e-14 kf=1e-16"));
    let (result, warning) = deck.run(&args, "1", 0);
    assert!(
        warning.contains("white-only") && !warning.contains("--flicker"),
        "{warning}"
    );
    let (reference, result) = (json::sweep_table(&reference), json::sweep_table(&result));
    assert_eq!(result["rows"].array().len(), 2);
    for i in 0..2 {
        for column in ["output_psd", "half_band_psd", "reference_psd", "nf_db"] {
            let expected = field(&reference, i, column).number();
            let actual = field(&result, i, column).number();
            assert!(
                (actual / expected - 1.).abs() < 1e-10,
                "{column} {actual} vs {expected}"
            );
        }
    }
    let (_, err) = deck.run(&[&args[..], &["--top-k", "1"]].concat(), "1", 3);
    assert!(err.contains("ranking"), "{err}");
    let explicit =
        Deck::new(&mixer.replace(".end", ".hbnoise v(o) lin 2 50meg 51meg flicker=yes\n.end"));
    let (_, err) = explicit.run(&args, "1", 3);
    assert!(
        err.contains("flicker") && err.contains("noise figure"),
        "{err}"
    );
}

#[test]
fn rf_load_pull_with_storage_uses_a_broadband_termination() {
    let deck = Deck::new(
        "Unilateral amplifier
P1 in 0 port=1 z0=50
P2 out 0 port=2 z0=50
G1 out 0 in 0 40m
R2 out 0 150
C2 out 0 0.1p
.end",
    );
    let (help, _) = deck.run(&["rf", "--help"], "1", 0);
    assert!(help.contains("broadband") && help.contains("--harmonic-loads '2:0.4;3:0.4'"));
    let base = [
        "rf",
        "--engine",
        "hb",
        "--fund",
        "1meg",
        "--pin-dbm",
        "0",
        "--harmonics",
    ];
    let sweep = ["--load-pull", "0;0.4;-0.4"];
    let rejected = deck.report(&[&base[..], &["3"], &sweep].concat(), 5);
    assert_eq!(
        rejected["summary"]["reason_code"].string(),
        "StabilityUndecidable"
    );
    assert_eq!(rejected["total_rows"].number(), 0.);
    let run = |order, loads: &[&str]| {
        let args = [&base[..], &[order], loads, &["--json"]].concat();
        json::sweep_table(&deck.run(&args, "1", 0).0)
    };
    // The 0.1 pF shunt changes the resistive powers by less than 1e-8 relative.
    let linear = run("1", &sweep);
    for (i, mw) in [9., 11.8125, 5.25].into_iter().enumerate() {
        let power = field(&linear, i, "p_out_w").number();
        assert!((power * 1000. / mw - 1.).abs() < 1e-8, "{power}");
    }
    let flat = run(
        "3",
        &["--load-pull", "0.4", "--harmonic-loads", "2:0.4;3:0.4"],
    );
    assert!((field(&flat, 0, "p_out_w").number() / 0.0118125 - 1.).abs() < 1e-8);
}

#[test]
fn rf_ip3_summary_keeps_its_original_json_units() {
    let d = Deck::new(include_str!("../sp/cubic.sp"));
    let base = ["rf", "--engine", "hb", "--rs", "40", "--rl", "80"];
    let ip3 = ["--f1", "1.025meg", "--ip3", "1meg", "--report", "summary"];
    let doc = d.report(&[&base[..], &ip3].concat(), 0);
    let columns = doc["runs"].array()[0]["table"]["columns"].array();
    assert_eq!(columns[3]["name"].string(), "im3_hz");
    assert!(matches!(columns[3]["unit"], Json::Null));
}

#[test]
fn hb_imd3_mos1_stage_agrees_with_signed_spectrum() {
    let d = Deck::new(MOS1);
    let base = ["hb", "--probe", "v(out)", "--json"];
    let raw = [&base[..], &["--tones", "2.4g,2.424g"]].concat();
    let spectrum = json::sweep_table(&d.run(&[&raw[..], &["-o", "full.json"]].concat(), "1", 0).0);
    // Reverse the requested axes. The legacy spectrum represents the upper
    // product by its conjugate at a negative signed frequency.
    let args = [
        &base[..],
        &[
            "--fund", "2.424g", "--fund2", "2.4g", "--imd3", "--rl", "75",
        ],
    ]
    .concat();
    let one = d.run(&args, "1", 0);
    assert_eq!(one, d.run(&args, "4", 0));
    let table = json::sweep_table(&one.0);
    let drive = format!("peak={}", 5e-3 * 10_f64.powf(-3. / 20.));
    let reduced = [&args[..], &["--set", &drive]].concat();
    let weak = json::sweep_table(&d.run(&reduced, "1", 0).0);
    for (i, fund, product) in [(0, 2.4e9, 2.376e9), (1, 2.424e9, -2.448e9)] {
        for (key, hz) in [("fund_v", fund), ("im3_v", product)] {
            let row = (0..spectrum["rows"].array().len())
                .find(|&r| field(&spectrum, r, "frequency_hz").number() == hz)
                .unwrap();
            let peak = field(&spectrum, row, "amplitude").number();
            assert!((field(&table, i, key).number() / peak - 1.).abs() < 1e-7);
        }
        assert_eq!(field(&table, i, "im3_hz").number(), product.abs());
        assert!(field(&table, i, "blocker_gain_db").number() < 0.);
        let change = |key| field(&weak, i, key).number() - field(&table, i, key).number();
        assert!((change("fund_dbm") + 3.).abs() < 0.001);
        assert!((change("im3_dbm") + 9.).abs() <= 0.1);
        assert!(change("iip3_dbm").abs() <= 0.05);
    }
}

#[test]
fn hb_imd3_mos1_unresolved_floquet_publishes_neither_intercept() {
    // Match the source to the requested 1 MHz spacing. With the example's
    // original 2.424 GHz source the drive check would reject the deck first.
    let d = Deck::new(&MOS1.replace("2.424g", "2.401g"));
    let args = [
        "hb",
        "--tones",
        "2.4g,2.401g",
        "--probe",
        "v(out)",
        "--imd3",
    ];
    let json_args = [&args[..], &["--json"]].concat();
    let one = d.run(&json_args, "1", 5);
    assert_eq!(one, d.run(&json_args, "4", 5));
    assert!(!one.0.contains(r#""STABLE""#));
    let doc = json::parse(&one.0);
    assert_eq!(doc["exit_code"].number(), 5.);
    assert_eq!(doc["status"].string(), "INCONCLUSIVE");
    assert_eq!(doc["summary"]["stability"].string(), "UNKNOWN");
    assert_eq!(
        doc["summary"]["reason_code"].string(),
        "StabilityUndecidable"
    );
    assert!(doc["diagnostics"].array()[0]["message"]
        .string()
        .contains("common-period mesh budget"));
    assert!(doc["checks"].array().is_empty());
    assert_eq!(doc["runs"].array().len(), 1);
    assert!(doc["runs"].array()[0]["table"]["rows"].array().is_empty());
    assert!(d.run(&args, "1", 5).0.is_empty());
}

#[test]
fn hb_imd3_rejects_an_unstable_muted_tone_reference() {
    // The test capacitor sees +0.5 mS on average with both tones, but
    // -0.5 mS when Vhi is muted. Only the blocker reference grows.
    let d = Deck::new(
        "A mode stabilized by the upper drive
Vlo mix 0 SIN(0 1 1meg)
Vhi in mix SIN(0 1 1.025meg)
Bout out 0 V=v(in)+0.01*v(in)^3
Ctest mode 0 1n
Btest mode 0 I=(2m*v(in,mix)^2-0.5m)*v(mode)
.end",
    );
    let base = ["hb", "--tones", "1meg,1.025meg", "--probe", "v(out)"];
    let full = d.report(&base, 0);
    assert_eq!(full["runs"].array()[0]["stability"].string(), "STABLE");
    let doc = d.report(&[&base[..], &["--imd3"]].concat(), 4);
    assert_eq!(doc["summary"]["stability"].string(), "UNSTABLE");
    assert_eq!(
        doc["summary"]["reason_code"].string(),
        "DRIVEN_ORBIT_UNSTABLE"
    );
    assert!(doc["checks"].array().is_empty());
    assert!(doc["runs"].array()[0]["table"]["rows"].array().is_empty());
}

#[test]
fn hb_imd3_rejects_bad_grids_drives_and_unresolved_products() {
    let d = Deck::new(MIXER);
    let args = ["hb", "--imd3", "--probe", "v(out)", "--tones"];
    for pair in ["0,1.001g", "-1g,1.001g", "1g,0", "1g,-1", "1g,1g"] {
        d.reject(&[&args[..], &[pair]].concat(), 3, "InvalidFrequency");
    }
    for pair in ["1g,2g", "2.1g,1g"] {
        d.reject(&[&args[..], &[pair]].concat(), 3, "positive lower product");
    }
    let valid = [&args[..], &["1g,1.001g"]].concat();
    for order in ["0", "2", "1,3", "3,0"] {
        d.reject(
            &[&valid[..], &["--harmonics", order]].concat(),
            3,
            "InvalidHarmonics",
        );
    }
    for flag in ["--rs", "--rl"] {
        d.reject(&[&valid[..], &[flag, "0"]].concat(), 2, "positive");
        d.reject(&[&valid[..], &[flag, "NaN"]].concat(), 2, "finite number");
    }
    d.reject(
        &[&valid[..], &["--spectrum"]].concat(),
        2,
        "another HB readout",
    );
    for invalid in ["0", "2m"] {
        Deck::new(&MIXER.replace("{vpk} 1.001G", &format!("{invalid} 1.001G"))).reject(
            &valid,
            3,
            "SIN voltage source",
        );
    }
    Deck::new(&MIXER.replace("D1 d 0 DM", "Rd d 0 1k")).reject(&valid, 4, "UnresolvedIm3");
}

#[test]
fn hb_imd3_requires_exclusive_driven_two_tone_voltage_readout() {
    let d = Deck::new(MIXER);
    let base = ["hb", "--tones", "1g,1.001g"];
    d.reject(
        &["hb", "--imd3", "--probe", "v(out)"],
        2,
        "requires --tones",
    );
    for flag in ["--rs", "--rl"] {
        d.reject(
            &[&base[..], &["--probe", "v(out)", flag, "50"]].concat(),
            2,
            "require --imd3",
        );
    }
    for (options, reason) in [
        (["--probe", "i(v1)"], "voltage --probe"),
        (
            ["--sens", "v(out)"],
            "--imd3 cannot be combined with --sens",
        ),
        (
            ["--drive-amplitudes", "1m,2m"],
            "--drive-amplitudes is incompatible with --imd3",
        ),
    ] {
        d.reject(&[&base[..], &["--imd3"], &options].concat(), 2, reason);
    }

    let auto = Deck::new(&DIVIDER.replace(".hb 1k 3", ".hb auto 1k 3 v(out)"));
    for flags in [
        &["--imd3", "--tones", "1k,1.1k"][..],
        &["--rs", "50"],
        &["--rl", "50"],
    ] {
        d.reject(
            &[&["hb", "--autonomous"][..], flags].concat(),
            2,
            "require driven two-tone HB",
        );
        auto.reject(
            &[&["hb"][..], flags].concat(),
            2,
            "require driven two-tone HB",
        );
    }
    let dc = Deck::new("DC only\nV1 out 0 1\nR1 out 0 50\n.end");
    dc.reject(
        &[&base[..], &["--imd3", "--probe", "v(out)"]].concat(),
        3,
        "SIN voltage source",
    );
}

#[test]
fn undefined_distortion_and_zero_conversion_gain_are_json_nulls() {
    let triangle = Deck::new(
        "Only even harmonics
I1 0 out PWL(0 0 250n 1 500n 0) R=0
R1 out 0 1
.hb 1meg 7
.end",
    );
    let (csv, doc) = triangle.parity(&["--probe", "v(out)"]);
    assert!(csv.lines().skip(1).all(|s| s.ends_with(',')));
    assert!(doc["rows"]
        .array()
        .iter()
        .all(|r| matches!(r.array()[6], Json::Null)));
    assert!(doc["rows"].array()[2].at(4) > 0.4);
    let (_, doc) = Deck::new(DIVIDER).parity(&["--probe", "v(out)", "--pac", "10"]);
    let rows = doc["rows"].array();
    assert!(matches!(rows[0].array()[6], Json::Null));
    assert!(rows[3].at(6).is_finite());
}

#[test]
fn finite_drive_components_with_overflowing_norm_cannot_emit_infinite_gain() {
    let d = Deck::new(
        "simulator lang=spectre
carrier (pump 0) vsource type=sine ampl=1 freq=1k
drive (0 out) isource dc=0 mag=1m pacmag=1e308 pacphase=45 m=2
load (out 0) resistor r=0.01
",
    );
    let args = [
        "hb",
        "--probe",
        "v(out)",
        "--fund",
        "1k",
        "--harmonics",
        "1",
        "--pac",
        "10",
    ];
    d.reject(&args, 3, "non-finite HB PAC reference");
    let (out, _) = d.run(&args, "1", 3);
    assert!(out.is_empty());
}
