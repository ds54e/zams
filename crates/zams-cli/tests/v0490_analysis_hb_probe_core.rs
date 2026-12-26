//! Exercise HB and the shared probe binders through the public CLI.
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use json::Json;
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
        (String::from_utf8(out.stdout).unwrap(), err)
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
        assert_eq!(one, four.replacen(r#""threads":4}"#, r#""threads":1}"#, 1));
        let doc = json::parse(&one);
        assert_eq!(doc["schema"].string(), "zams.result/2");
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
            let args = [&["hb"][..], options, &["--format", format]].concat();
            let one = self.run(&args, "1", 0);
            assert_eq!(one, self.run(&args, "4", 0), "{args:?}");
            one.0
        };
        let csv = table("csv");
        let doc = json::parse(&table("json"));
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
    let (out, _) = d.run(&[&args[..], &["--format", "json"]].concat(), "1", 3);
    assert!(out.is_empty());
}
