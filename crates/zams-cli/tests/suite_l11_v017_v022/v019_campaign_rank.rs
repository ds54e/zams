//! Gate C7. Exercise the production CLI, including elaboration and projection.
#[path = "../support/analysis_command.rs"]
mod analysis_command;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, process::Command};

fn run(analysis: &str, deck: &str, probe: &str, options: &[&str]) -> String {
    let dir = test_dir::create("campaign-rank");
    let file = if deck.starts_with("simulator") {
        "dut.scs"
    } else {
        "dut.sp"
    };
    fs::write(dir.join(file), deck).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(analysis_command::args(analysis))
        .args(["--netlist", file, "--probe", probe])
        .args(options)
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

// These fixtures use plain names without embedded quotes or commas.
fn rows(csv: &str) -> Vec<Vec<&str>> {
    csv.lines()
        .skip(1)
        .map(|row| row.split(',').map(|s| s.trim_matches('"')).collect())
        .collect()
}
fn number(s: &str) -> f64 {
    s.parse().unwrap()
}
fn close(x: f64, expected: f64) {
    assert!(
        (x - expected).abs() <= 1e-12 * expected.abs(),
        "{x} vs {expected}"
    );
}

const PAIR: &str = "simulator lang=spectre
statistics { mismatch { vary r dist=gauss std=1 } correlate dev=[top bot] param=[r] cc=.75 }
subckt cell (p n) r=0 gain=1
load (p n) resistor r=1000+gain*r
ends
drive (in 0) vsource dc=1 mag=1
top (in out) cell gain=10
bot (out 0) cell gain=20
cap (out 0) capacitor c=100n
resp ac freq=1k
";

#[test]
fn signed_correlated_devices_conserve_dc_and_ac_magnitude_variance() {
    for (command, axis, sigma) in [("dcmatch", 0, 0.00354), ("acmatch", 1, 0.00295)] {
        let normal = run(command, PAIR, "v(out)", &[]);
        let draws = rows(&normal);
        let variance = if axis == 0 {
            number(draws[0][2])
        } else {
            number(draws[0][11]).powi(2)
        };
        let sensitivity = |r: &[&str]| {
            if axis == 0 {
                return number(r[4]);
            }
            let (x, y) = (number(r[2]), number(r[3]));
            (x * number(r[4]) + y * number(r[5])) / x.hypot(y)
        };
        let a = sensitivity(&draws[0]);
        let b = sensitivity(&draws[1]);
        let expected = [a * (a + 0.75 * b), b * (b + 0.75 * a)];
        assert!(expected[1] < 0.);
        let probe = format!("rank(gain,tt,{sigma},1000,v(out))");
        let report = run(command, PAIR, &probe, &["--threads", "1"]);
        assert_eq!(report, run(command, PAIR, &probe, &["--threads", "4"]));
        let ranked = rows(&report);
        assert_eq!(ranked.len(), 2);
        let mut sum = 0.;
        let mut shares = 0.;
        for (i, row) in ranked.iter().enumerate() {
            if axis != 0 {
                assert_eq!(row[0], "1000");
            }
            let r = &row[axis..];
            assert_eq!(r[..3], ["gain", "tt", ["bot", "top"][i]]);
            assert_eq!(r[6], "ranked");
            close(number(r[3]) * variance, expected[i]);
            shares += number(r[3]);
            close(number(r[4]), shares);
            let sigma = number(r[5]);
            sum += sigma * sigma.abs();
        }
        close(sum, variance);
        close(shares, 1.);
    }
}

const TIE: &str = "equal variations
Vz z 0 {agauss(0,5,1)}
Va a 0 {agauss(0,3,1)+agauss(0,4,1)}
R1 z 0 1k
R2 a 0 1k
.end
";

#[test]
fn device_tie_breaks_by_path_after_aggregation_before_top_k() {
    let probe = "rank(offset,ff,7,1000,v(z,a))";
    let report = run("dcmatch", TIE, probe, &["--h", "1"]);
    let ranked = rows(&report);
    assert_eq!(ranked.len(), 2);
    assert_eq!(ranked[0][2..6], ["va", "0.5", "0.5", "5"]);
    assert_eq!(ranked[1][2..6], ["vz", "0.5", "1", "5"]);
    let first = run("dcmatch", TIE, probe, &["--h", "1", "--top-k", "1"]);
    assert_eq!(rows(&first), ranked[..1]);
}

#[test]
fn nonlinear_uses_campaign_relative_error_and_sample_count() {
    let adjoint = 50_f64.sqrt();
    for n in [10, 1000, 10000] {
        let threshold = 3. / (2. * n as f64).sqrt() + 0.10;
        for delta in [-1e-8, 1e-8] {
            let sigma = adjoint / (1. + threshold + delta);
            let probe = format!("rank(offset,ss,{sigma},{n},v(z,a))");
            let report = run("dcmatch", TIE, &probe, &["--h", "1"]);
            let ranked = rows(&report);
            assert_eq!(ranked.len(), 2);
            for r in ranked {
                if delta < 0. {
                    assert_eq!(r[6], "ranked");
                } else {
                    assert_eq!(r[6], "nonlinear");
                    assert_eq!(number(r[8]), adjoint);
                    assert_eq!(number(r[9]), sigma);
                    assert_eq!(number(r[10]), threshold);
                }
            }
        }
    }
}

#[test]
fn flat_quadratic_response_flags_nonlinearity_without_dividing_by_zero() {
    let deck = "quadratic draw\nV1 out 0 {agauss(0,1,1)^2}\nR1 out 0 1k\n.end";
    let report = run("dcmatch", deck, "rank(square,tt,1.4,1000,v(out))", &[]);
    let result = rows(&report);
    assert_eq!(result.len(), 1);
    assert_eq!(
        result[0][2..10],
        ["", "", "", "", "nonlinear", "", "0", "1.4"]
    );
}

#[test]
fn unsupported_measurements_and_unowned_draws_have_reasons_without_fake_devices() {
    let global = "global draw\n.param shared=agauss(1,.01,1)\nV1 out 0 {shared}\nR1 out 0 1k\n.end";
    for (command, deck, output, reason) in [
        ("dcmatch", PAIR, "settling_time", "no matching adjoint"),
        (
            "tranmatch",
            PAIR,
            "v(out)",
            "no matching device ranking adjoint",
        ),
        ("dcmatch", global, "v(out)", "without a device owner"),
        ("acmatch", PAIR, "v(out,out)", "nominal null"),
    ] {
        let probe = format!("rank(spec,tt,1,1000,{output})");
        let report = run(command, deck, &probe, &["--format", "json"]);
        assert!(
            report.contains("\"spec\",\"tt\",null,null,null,null,\"unranked\""),
            "{report}"
        );
        assert!(report.contains(reason), "{report}");
    }
}

// Seven NMOS devices in a current mirror. The gate offsets give the adjoint
// an independent voltage-source axis for each transistor's threshold error.
const MIRROR: &str = "simulator lang=spectre
statistics { mismatch { vary vt dist=gauss std=.002 } }
subckt fet (d g) vt=0 width=2u
model nch nmos vto=.45 kp=.0001 lambda=.01
offset (g gate) vsource dc=vt
m (d gate 0 0) nch w=width l=1u
ends
vdd (rail 0) vsource dc=1.8
bias (rail ref) resistor r=10k
load (rail out) resistor r=1k
mref (ref ref) fet width=7u
m1 (out ref) fet width=5u
m2 (out ref) fet width=8u
m3 (out ref) fet width=2u
m4 (out ref) fet width=12u
m5 (out ref) fet width=3u
m6 (out ref) fet width=1u
";

#[test]
fn mirror_top_five_match_independent_mos_threshold_perturbations() {
    let mc = run(
        "mc",
        MIRROR,
        "v(out)",
        &[
            "--analysis",
            "dc",
            "--variation",
            "mismatch",
            "--seed",
            "1347",
            "--runs",
            "1000",
        ],
    );
    let samples: Vec<_> = rows(&mc).iter().map(|r| number(r[2])).collect();
    assert_eq!(samples.len(), 1000);
    let mean = samples.iter().sum::<f64>() / 1000.;
    let sigma = (samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / 999.).sqrt();
    let probe = format!("rank(vout,tt,{sigma},1000,v(out))");
    let report = run("dcmatch", MIRROR, &probe, &["--top-k", "5"]);
    let ranked = rows(&report);
    assert_eq!(ranked.len(), 5);
    assert!(ranked.iter().all(|r| r[6] == "ranked"));

    // Remove all statistical laws and offset sources. Perturb the actual
    // MOS model, one instance at a time, using a different half-step (20 uV).
    let fixed = MIRROR
        .replace(
            "statistics { mismatch { vary vt dist=gauss std=.002 } }",
            "",
        )
        .replace("vto=.45 ", "vto=.45+vt ")
        .replace("offset (g gate) vsource dc=vt\n", "")
        .replace("m (d gate ", "m (d g ");
    let mut oracle = Vec::new();
    for line in fixed.lines().filter(|line| line.contains(") fet width=")) {
        let solve = |delta: f64| {
            let deck = fixed.replace(line, &format!("{line} vt={delta}"));
            number(run("dc", &deck, "v(out)", &[]).lines().last().unwrap())
        };
        oracle.push((
            line.split_whitespace().next().unwrap(),
            (solve(2e-5) - solve(-2e-5)).abs() / 0.02,
        ));
    }
    assert_eq!(oracle.len(), 7);
    oracle.sort_by(|a, b| b.1.total_cmp(&a.1));
    for (r, (name, sigma)) in ranked.iter().zip(oracle) {
        assert_eq!(r[2], name);
        assert!((number(r[5]) / sigma - 1.).abs() < 1e-6);
    }
}

// Round-trip decimal values from 13d3d016, before owner metadata was added.
#[test]
fn legacy_seeded_mc_and_mismatch_rows_are_bit_exact() {
    let deck = "two draws per device
V1 in 0 DC 1 AC 1
Rtop in out {agauss(1000,10,1)+agauss(0,20,1)}
Rbot out 0 {agauss(1000,21,1)}
.ac lin 1 1k 1k
.end
";
    let mc = run(
        "mc",
        deck,
        "v(out)",
        &[
            "--analysis",
            "dc",
            "--variation",
            "mismatch",
            "--seed",
            "1347",
            "--runs",
            "4",
        ],
    );
    let bits = |csv: &str, column| {
        rows(csv)
            .iter()
            .map(|r| number(r[column]).to_bits())
            .collect::<Vec<_>>()
    };
    assert_eq!(
        bits(&mc, 2),
        [
            0.5109172124898527,
            0.5056120290698061,
            0.5018441206740252,
            0.5078509434664162
        ]
        .map(f64::to_bits)
    );
    let dc = run("dcmatch", deck, "v(out)", &[]);
    let ac = run("acmatch", deck, "v(out)", &[]);
    let slopes = [
        0.005249999999989541,
        -0.0024999999999977263,
        -0.0049999999999954525,
    ]
    .map(f64::to_bits);
    assert_eq!(bits(&dc, 4), slopes);
    assert_eq!(bits(&ac, 4), slopes);
    assert_eq!(bits(&dc, 3), [0.007668930825078117_f64.to_bits(); 3]);
    #[cfg(target_os = "linux")]
    assert_eq!(bits(&ac, 11), [0.007668930825078118_f64.to_bits(); 3]);
    #[cfg(not(target_os = "linux"))]
    {
        // hypot can round one ULP differently across platforms, but all rows must agree.
        let ac_bits = bits(&ac, 11);
        assert_eq!(ac_bits.len(), 3);
        assert_eq!(ac_bits, [ac_bits[0]; 3]);
        assert!(ac_bits[0].abs_diff(0.007668930825078118_f64.to_bits()) <= 1);
    }
}
