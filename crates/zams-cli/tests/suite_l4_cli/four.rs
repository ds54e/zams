#[allow(unused_imports)]
use crate::json;

use std::{fs, path::PathBuf, process::Command};

struct Deck(PathBuf);
impl Deck {
    fn new(name: &str, text: &str) -> Self {
        let path = std::env::temp_dir().join(format!("four-{name}-{}.sp", std::process::id()));
        fs::write(&path, text).unwrap();
        Self(path)
    }

    fn run(&self, cmd: &str, args: &[&str]) -> Result<String, String> {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(matches!(cmd, "four" | "fft").then_some("wave"))
            .args([cmd, "--netlist"])
            .arg(&self.0)
            .args(args)
            .output()
            .unwrap();
        if output.status.success() {
            Ok(String::from_utf8(output.stdout).unwrap())
        } else {
            Err(String::from_utf8(output.stderr).unwrap())
        }
    }
}
impl Drop for Deck {
    fn drop(&mut self) {
        fs::remove_file(&self.0).unwrap();
    }
}

fn close(actual: f64, reference: f64) {
    let error = (actual / reference - 1.).abs();
    assert!(
        error <= 1e-4,
        "{actual} vs {reference}, relative error {error}"
    );
}

#[test]
fn nonlinear_transfer_and_clean_current_on_a_shifted_window() {
    // x = sin(wt). Squaring and cubing produce known distortion and DC.
    // Only five print samples fit in the measurement period.
    let deck = Deck::new(
        "nonlinear",
        "polynomial distortion
.param tone=1k
Vin in 0 sin(0 1 1k)
Rin in 0 2k
Vref ref 0 2
Bout out 0 V=v(in)+0.12*v(in)^2+0.4*v(in)^3
.tran 200u 2.125m
.FOUR {tone} v(out, ref) I(Vin)
.end",
    );
    for method in ["four", "fft"] {
        let csv = deck.run(method, &["--harmonics", "5"]).unwrap();
        assert_eq!(csv.lines().count(), 13);
        let rows: Vec<Vec<f64>> = csv
            .lines()
            .skip(1)
            .map(|row| {
                let (_, values) = row.rsplit_once('"').unwrap();
                values[1..].split(',').map(|v| v.parse().unwrap()).collect()
            })
            .collect();
        for (k, row) in rows[..6].iter().enumerate() {
            assert_eq!(&row[..3], &[1000., k as f64, 1000. * k as f64]);
            close(row[5], 100. * 0.06_f64.hypot(0.10) / 1.30);
        }
        for (k, expected) in [-1.94, 1.30, 0.06, 0.10].into_iter().enumerate() {
            close(rows[k][3], expected);
        }
        close(rows[1][4], -45.);
        close(rows[2][4], -90.);
        close(rows[3][4], -135.);
        close(rows[7][3], 0.0005);
        assert!(rows[7][5] <= 0.01, "clean sine THD {}%", rows[7][5]);
    }
    let report = json::parse(&deck.run("sim", &["--json-out", "-"]).unwrap());
    let spectra = report["runs"].array()[0]["four"].array();
    assert_eq!(spectra.len(), 2);
    assert_eq!(spectra[0]["probe"].string(), "v(out,ref)");
    assert_eq!(spectra[1]["probe"].string(), "i(vin)");
    close(
        spectra[0]["thd_percent"].number(),
        100. * 0.06_f64.hypot(0.10) / 1.30,
    );
    assert_eq!(spectra[0]["harmonics"].array().len(), 10);
}

#[test]
fn triangle_spectrum_on_adaptive_steps_and_cli_selected_window() {
    // The initial irregular PWL excursion is outside the final period.
    // A zero-mean triangle has odd amplitudes 8/(pi*k)^2 and no even harmonics.
    let deck = Deck::new(
        "triangle",
        "triangle
V1 a 0 PWL(0 7 0.1m -2 0.37m 0 0.62m 1 1.12m -1 1.37m 0)
R1 a 0 1k
.tran 270u 1.37m 100u
.end",
    );
    for method in ["four", "fft"] {
        let csv = deck
            .run(method, &["--fundamental", "1000", "--probe", "v(a)"])
            .unwrap();
        let rows: Vec<Vec<f64>> = csv
            .lines()
            .skip(1)
            .map(|line| {
                line.split(',')
                    .skip(1)
                    .map(|v| v.parse().unwrap())
                    .collect()
            })
            .collect();
        for (k, row) in rows.iter().enumerate() {
            if k % 2 == 1 {
                close(row[3], 8. / (std::f64::consts::PI * k as f64).powi(2));
            } else {
                assert!(row[3].abs() < 1e-6, "{row:?}");
            }
        }
        let expected = (3..=9)
            .step_by(2)
            .map(|k| (k as f64).powi(-4))
            .sum::<f64>()
            .sqrt()
            * 100.;
        close(rows[1][5], expected);
    }
}

#[test]
fn delayed_carrier_step_has_no_area_before_the_edge() {
    // A unit step halfway through a one-second window. The FFT grid
    // includes the edge itself and must sample its right limit.
    let deck = Deck::new(
        "carrier",
        "step\nV1 a 0 SFFM(1 0 1 0 1 .5)\nR1 a 0 1\n.tran .07 1\n.four 1 v(a)",
    );
    for method in ["four", "fft"] {
        let output = deck
            .run(method, &["--harmonics", "1", "--format", "json"])
            .unwrap();
        let report = json::parse(&output);
        let rows = report["rows"].array();
        assert!((rows[0].at(4) - 0.5).abs() < 1e-12, "{output}");
        close(rows[1].at(4), std::f64::consts::FRAC_2_PI);
    }
}

#[test]
fn shifted_transient_window_covers_one_rounded_period() {
    // The stored endpoints differ by slightly less than 1/40 second.
    let deck = Deck::new(
        "shifted",
        "shifted tone\nV1 a 0 sin(0 1 40)\nR1 a 0 1k\n.tran 1m 1.025 1\n.four 40 v(a)",
    );
    for method in ["four", "fft"] {
        let report = deck
            .run(method, &["--harmonics", "1", "--format", "json"])
            .unwrap();
        close(json::parse(&report)["rows"].array()[1].at(4), 1.);
    }
}

#[test]
fn deck_four_diagnoses_invalid_frequency_and_short_transients() {
    for (hz, times, expected) in [
        ("0", "1m", "positive and finite (got 0 Hz)"),
        ("-1k", "1m", "positive and finite (got -1000 Hz)"),
        ("1k", "500u", "tstop 5e-4 s"),
        ("1k", "2m 1.5m", "tstart 1.5e-3 s"),
    ] {
        let deck = Deck::new(
            "invalid-card",
            &format!("short signal\nV1 a 0 sin(0 1 1k)\n.tran 10u {times}\n.four {hz} v(a)"),
        );
        for cmd in ["sim", "four", "fft"] {
            let err = deck.run(cmd, &[]).unwrap_err();
            assert!(
                err.contains(".four") && err.contains(expected),
                "{cmd}: {err}"
            );
        }
    }
}

#[test]
fn invalid_window_and_undefined_thd_are_errors() {
    let deck = Deck::new(
        "invalid",
        "dc only\nV1 a 0 1\nR1 a 0 1k\n.tran 100u 1m\n.four 1k v(a)",
    );
    for method in ["four", "fft"] {
        assert!(deck
            .run(method, &["--fundamental", "999", "--probe", "v(a)"])
            .unwrap_err()
            .contains("complete fundamental period"));
        assert!(deck
            .run(method, &[])
            .unwrap_err()
            .contains("zero fundamental"));
        assert!(deck
            .run(method, &["--harmonics", "0"])
            .unwrap_err()
            .contains("--harmonics"));
    }
}

#[test]
fn swept_fundamental_is_elaborated_per_corner() {
    let deck = Deck::new(
        "sweep",
        "swept tone
.step param tone list 1k 2k
V1 a 0 sin(0 1 {tone})
R1 a 0 1k
.tran 200u 1m
.control
fourier {tone} v(a)
.endc",
    );
    let report = json::parse(
        &deck
            .run("four", &["--harmonics", "2", "--format", "json"])
            .unwrap(),
    );
    assert_eq!(report["columns"].array()[0].string(), "tone");
    let rows = report["rows"].array();
    assert_eq!(rows.len(), 6);
    for (point, hz) in [(0, 1000.), (1, 2000.)] {
        let row = &rows[point * 3 + 1];
        assert_eq!((row.at(0), row.at(2), row.at(4)), (hz, hz, hz));
        close(row.at(5), 1.);
        assert!(row.at(7) <= 0.01);
    }
}

#[test]
fn missing_fundamental_with_an_out_of_band_tone() {
    let deck = Deck::new(
        "missing-tone",
        "higher tone
V1 a 0 SIN(2 1 2k 0 0 33)
.tran 1m 1m
.four 1k v(a)",
    );
    for cmd in ["four", "fft"] {
        assert!(deck
            .run(cmd, &["--harmonics", "1"])
            .unwrap_err()
            .contains("zero fundamental"));
    }
}

#[test]
fn mixed_spectre_spice_four_card() {
    let deck = Deck::new(
        "mixed",
        "simulator lang=spectre
parameters tone=1k
supply (a 0) vsource type=sine ampl=1 freq=tone
load (a 0) resistor r=1k
simulator lang=spice
.tran 100u 1m
.four {tone} V(a) I(supply)",
    );
    let result = deck
        .run("four", &["--harmonics", "1", "--format", "json"])
        .unwrap();
    let report = json::parse(&result);
    let rows = report["rows"].array();
    close(rows[1].at(4), 1.);
    close(rows[3].at(4), 1e-3);
}

#[test]
fn cli_spectra_resolve_spectre_branch_aliases() {
    let deck = Deck::new(
        "aliases",
        "simulator lang=spectre
supply (out 0) vsource type=sine ampl=1 freq=1k mag=1
load (out 0) resistor r=1k
run tran step=10u stop=2m",
    );
    for cmd in ["four", "fft"] {
        let run = |probe: &str| deck.run(cmd, &["--fundamental", "1000", "--probe", probe]);
        let amplitude = |csv: &str| {
            csv.lines()
                .nth(2)
                .unwrap()
                .split(',')
                .nth(4)
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        let reference = run("i(v__supply)").unwrap();
        close(amplitude(&reference), 0.001);
        for probe in ["i(supply)", "I(SuPpLy)"] {
            assert_eq!(run(probe).unwrap(), reference);
        }
        close(amplitude(&run("v(out)").unwrap()), 1.);
        assert!(run("i(missing)").unwrap_err().contains("unknown"));
    }
}

#[test]
fn fft_resolves_narrow_pwl_and_pulse_between_coarse_samples() {
    let rise = 1. / 8192.;
    let start = 1. / 1024.;
    let end = start + 2. * rise;
    for (name, source) in [
        (
            "pwl",
            format!("PWL(0 0 {start} 0 {} 1 {end} 0)", start + rise),
        ),
        ("pulse", format!("PULSE(0 1 {start} {rise} {rise} 0 1)")),
    ] {
        let deck = Deck::new(
            name,
            &format!(
                "narrow triangle
V1 a 0 {source}
.tran .01 1
.four 1 v(a)"
            ),
        );
        let result = deck
            .run("fft", &["--harmonics", "1", "--format", "json"])
            .unwrap();
        let parsed = json::parse(&result);
        let rows = parsed["rows"].array();
        close(rows[0].at(4), rise);
        close(rows[1].at(4), 2. * rise);
    }
}

#[test]
fn tiny_fundamental_replay_starts_after_ic_release() {
    let deck = Deck::new(
        "ic-release",
        "two tones
I1 0 out SIN(0 0.5u 1)
I2 0 out SIN(0 1 2)
R1 out 0 1
.ic v(out)=1
.tran .01 1
.four 1 v(out)",
    );
    for cmd in ["four", "fft"] {
        let output = deck.run(cmd, &["--format", "json"]).unwrap();
        let report = json::parse(&output);
        let fundamental = &report["rows"].array()[1];
        close(fundamental.at(4), 0.5e-6);
        close(fundamental.at(5), -90.);
    }
    let report = json::parse(&deck.run("sim", &["--json-out", "-"]).unwrap());
    let fundamental = &report["runs"].array()[0]["four"].array()[0]["harmonics"].array()[1];
    close(fundamental["amplitude"].number(), 0.5e-6);
    close(fundamental["phase_deg"].number(), -90.);
}

#[test]
fn tiny_fundamental_remains_measurable_beside_a_large_harmonic() {
    let deck = Deck::new(
        "tiny",
        "two tones\nV1 a 0 SIN(0 1e-7 1)\nV2 out a SIN(0 1 2)\n.tran .01 1\n.four 1 v(out)",
    );
    for cmd in ["four", "fft"] {
        let csv = deck.run(cmd, &["--harmonics", "2"]).unwrap();
        let row: Vec<_> = csv.lines().nth(2).unwrap().split(',').collect();
        close(row[4].parse().unwrap(), 1e-7);
        close(row[6].parse().unwrap(), 1e9);
    }
}

#[test]
fn noisy_fft_dc_variance_and_low_bin_match_dense_fourier() {
    // With one harmonic and no deterministic tones, the old 256-point FFT
    // sampled only one in sixteen of these 4096 independent current draws.
    let deck = Deck::new(
        "held-cells",
        "clamped resistor\nVs out 0 0\nR1 out 0 1k\n.step param seed 1 32 1\n\
         .trannoise fmax=2097152 seed={seed}\n.tran 1u 0.0009765625\n.four 1024 i(vs)",
    );
    let bins = |cmd| {
        let table = json::parse(
            &deck
                .run(cmd, &["--harmonics", "1", "--format", "json"])
                .unwrap(),
        );
        let (pairs, remainder) = table["rows"].array().as_chunks::<2>();
        assert!(remainder.is_empty());
        pairs
            .iter()
            .map(|[dc, fundamental]| [dc.at(5), fundamental.at(5)])
            .collect::<Vec<_>>()
    };
    let fft = bins("fft");
    let dense = bins("four");
    assert_eq!(fft.len(), 32);
    assert_eq!(dense.len(), fft.len());
    let mean = fft.iter().map(|bins| bins[0]).sum::<f64>() / 32.;
    let variance = fft.iter().map(|bins| (bins[0] - mean).powi(2)).sum::<f64>() / 31.;
    let expected = 4. * 1.380649e-23 * 300.15 / 1000. * 2097152. / 4096.;
    assert!(
        (0.35..2.5).contains(&(variance / expected)),
        "{variance:e} vs {expected:e}"
    );
    for k in [0, 1] {
        let error = fft
            .iter()
            .zip(&dense)
            .map(|(a, b)| (a[k] - b[k]).powi(2))
            .sum::<f64>();
        let power = dense.iter().map(|b| b[k].powi(2)).sum::<f64>();
        assert!(
            error < 1e-4 * power,
            "bin {k}, relative squared error {}",
            error / power
        );
    }
}

#[test]
fn noisy_fft_refuses_a_grid_over_the_allocation_limit() {
    let deck = Deck::new("noise-cap", "clamped resistor\nVs out 0 0\nR1 out 0 1k\n.tran 1u 1m\n.four 1k i(vs)\n.trannoise fmax=2g");
    assert!(deck
        .run("fft", &[])
        .unwrap_err()
        .contains("FFT grid is too large"));
}

#[test]
fn fft_refuses_unrepresentable_and_impractical_grids() {
    for edge in ["1e-10", "1e-30"] {
        let deck = Deck::new(
            "overflow",
            &format!("fast edge\nV1 a 0 PWL(0 0 {edge} 1)\n.tran 0.01 1\n.four 1 v(a)"),
        );
        assert!(deck
            .run("fft", &[])
            .unwrap_err()
            .contains("FFT grid is too large"));
    }
}

#[test]
fn alter_replaces_fourier_cards() {
    let deck = Deck::new("alter", "new fundamental\nV1 a 0 SIN(0 1 1)\n.tran .01 1\n.four 1 v(a)\n.alter\nV1 a 0 SIN(0 1 2)\n.four 2 v(a)");
    let csv = deck.run("four", &["--harmonics", "1"]).unwrap();
    assert_eq!(csv.lines().count(), 5);
    assert!(csv.lines().last().unwrap().starts_with("1,\"v(a)\",2,1,2,"));
}

#[test]
fn hb_card_and_cli_overrides_preserve_peak_amplitudes_phase_and_thd() {
    let deck = Deck::new(
        "hb",
        "distortion
.param f0=1k
Vin in 0 SIN(0 1 {f0})
Vref ref 0 2
Bout out 0 V=v(in)+0.12*v(in)^2+0.4*v(in)^3
.hb fund={f0} harmonics=4",
    );
    let run = |args: &[&str]| {
        let mut flags = vec!["--probe", "v(out,ref)", "--format", "json"];
        flags.extend_from_slice(args);
        deck.run("hb", &flags)
    };
    let serial = run(&["--threads", "1"]).unwrap();
    assert_eq!(serial, run(&["--threads", "20"]).unwrap());
    let parsed = json::parse(&serial);
    let rows = parsed["rows"].array();
    assert_eq!(rows.len(), 5);
    for (h, (row, amp)) in rows.iter().zip([-1.94, 1.30, 0.06, 0.10]).enumerate() {
        assert_eq!(row.array()[0].string(), "v(out,ref)");
        assert_eq!((row.at(2), row.at(3)), (h as f64, 1e3 * h as f64));
        close(row.at(4), amp);
        close(row.at(6), 100. * 0.06_f64.hypot(0.1) / 1.3);
    }
    close(rows[1].at(5), -90.);
    close(rows[3].at(5), 90.);
    let override_grid = run(&["--harmonics", "7", "--fund", "1k"]).unwrap();
    assert_eq!(json::parse(&override_grid)["rows"].array().len(), 8);
    for args in [
        &["--fund", "2k"][..],
        &["--harmonics", "32"],
        &["--harmonics", "1"],
    ] {
        assert!(run(args).is_err(), "{args:?}");
    }
}

#[test]
fn hb_pmos_on_an_ideal_supply_matches_transient_four() {
    for model in [
        "level=1 vto=-0.5 kp=100u rs=0.1",
        "level=54 vth0=-0.5 k1=.53 k2=-.0186 tnoimod=1",
    ] {
        let deck = Deck::new(
            "hb-pmos",
            &format!(
                "PMOS common-source stage
.model pm pmos {model}
Vdd vdd 0 1.8
Vin g 0 dc 1 sin(1 0.05 200meg)
M1 o g vdd vdd pm w=10u l=0.5u
RL o 0 3k
CL o 0 200f
.tran 5p 20n 0 5p
.four 200meg v(o)
.end"
            ),
        );
        let hb = |threads| {
            deck.run(
                "hb",
                &[
                    "--fund",
                    "200meg",
                    "--harmonics",
                    "9",
                    "--probe",
                    "v(o)",
                    "--threads",
                    threads,
                    "--format",
                    "json",
                ],
            )
            .unwrap()
        };
        let serial = hb("1");
        assert_eq!(serial, hb("4"));
        let spectrum = json::parse(&serial);
        let reference = json::parse(&deck.run("four", &["--format", "json"]).unwrap());
        let rows = spectrum["rows"].array();
        let four = reference["rows"].array();
        assert_eq!((rows.len(), four.len()), (10, 10));
        for (h, (actual, expected)) in rows.iter().zip(four).enumerate() {
            // Use absolute peak voltage for harmonics near the transient noise floor.
            let error = (actual.at(4) - expected.at(4)).abs();
            assert!(error < 1e-7, "{model}, h={h}, amplitude error {error:e} V");
            if h == 1 || h == 2 {
                assert!(
                    (actual.at(5) - expected.at(5)).abs() < 1e-3,
                    "{model}, h={h}"
                );
            }
        }
    }
}

#[test]
fn filtered_doubler_retains_resolved_sub_ppm_fundamental() {
    for step in ["1n", "100p"] {
        let deck = Deck::new(
            "doubler",
            &format!(
                "filtered doubler
Vin in 0 sin(0 1 1meg)
E1 sq 0 poly(1) in 0 0 0 1
R1 sq out 1k
C1 out 0 100p
.tran {step} 5u 0 {step}
.four 1meg v(out)"
            ),
        );
        let mut replay = None;
        for cmd in ["fft", "four"] {
            let csv = deck.run(cmd, &["--harmonics", "5"]).unwrap();
            let value = |k: usize, column| -> f64 {
                csv.lines()
                    .nth(k + 1)
                    .unwrap()
                    .split(',')
                    .nth(column)
                    .unwrap()
                    .parse()
                    .unwrap()
            };
            let fundamental = value(1, 4);
            let h2 = value(2, 4);
            close(h2, 0.5 / 1_f64.hypot(std::f64::consts::TAU * 0.2));
            assert!(fundamental > 0. && fundamental < 1e-6 * h2);
            close(value(1, 6), 100. * h2 / fundamental);
            if let Some(previous) = replay.replace(fundamental) {
                assert_eq!(previous, fundamental);
            }
        }
    }
}

#[test]
fn hb_resolves_small_square_law_current_behind_a_series_resistor() {
    let deck = Deck::new(
        "hb-small-current",
        "square law
Vin in 0 SIN(5 10 1k)
Rs in x 1m
B1 x 0 I=1p*v(x)*v(x)
.hb fund=1k harmonics=3",
    );
    let data = json::parse(
        &deck
            .run("hb", &["--probe", "i(vin)", "--format", "json"])
            .unwrap(),
    );
    let rows = data["rows"].array();
    close(rows[0].at(4), -75e-12);
    close(rows[1].at(4), 100e-12);
    close(rows[2].at(4), 50e-12);
    close(rows[2].at(6), 50.);
}

#[test]
fn weak_fundamental_rejects_aliased_triangle_replays() {
    // Three equal triangles have no H1, but their high harmonics alias
    // into H1 on every power-of-two sampling grid.
    let deck = Deck::new(
        "aliased-h1",
        "three triangles
V1 a 0 SIN(0 100n 1)
V2 out a PWL(0 0 .16666666666666666 1 .3333333333333333 0 .5 1 .6666666666666666 0 .8333333333333334 1 1 0)
.tran .01 1 0 .0001
.four 1 v(out)",
    );
    for cmd in ["four", "fft"] {
        let report = deck
            .run(cmd, &["--harmonics", "3", "--format", "json"])
            .unwrap();
        let table = json::parse(&report);
        let h1 = &table["rows"].array()[1];
        close(h1.at(4), 1e-7);
        close(h1.at(5), -90.);
    }
    let run = |workers| {
        deck.run("sim", &["--json-out", "-", "--threads", workers])
            .unwrap()
    };
    let serial = run("1");
    assert_eq!(serial, crate::result::serial_provenance(&run("20")));
    let table = json::parse(&serial);
    let h1 = &table["runs"].array()[0]["four"].array()[0]["harmonics"].array()[1];
    close(h1["amplitude"].number(), 1e-7);
    close(h1["phase_deg"].number(), -90.);
}

#[test]
fn issue_1413_fft_excludes_folded_nonlinear_mixing_products() {
    // At 4096 samples, twice the upper tone aliases onto harmonic two.
    for (offset, amplitude, device, h2) in [
        ("0", "1", "B1 out 0 v={(1+v(h))^2}", 0.5),
        (
            "0",
            "1",
            "B1 out 0 v={exp(sin(2*pi*1k*time)+sin(2*pi*2.047meg*time))}",
            0.3437,
        ),
        ("0.6", "20m", "D1 h out dm\n.model dm d is=1e-14", 20.9e-6),
    ] {
        let deck = Deck::new("mixing", &format!(
            "two tones\nVs s 0 sin({offset} {amplitude} 1k)\nVh h s sin(0 {amplitude} 2.047meg)\n{device}\nR1 out 0 1\n.tran 10n 1m\n.four 1k v(out)\n.end"
        ));
        let measure = |method| {
            let csv = deck.run(method, &[]).unwrap();
            let row = csv.lines().find(|r| r.contains(",2,2000,")).unwrap();
            [4, 6].map(|i| row.split(',').nth(i).unwrap().parse::<f64>().unwrap())
        };
        let [amplitude, thd] = measure("fft");
        assert!((amplitude / h2 - 1.).abs() < 0.01, "{device}: {amplitude}");
        let reference = measure("four");
        close(amplitude, reference[0]);
        close(thd, reference[1]);
    }
}

#[test]
fn issue_1573_autonomous_hb_keeps_a_sense_branch_open() {
    let deck = Deck::new(
        "hb-sense",
        "LC oscillator, tuning node read through a 0.1 mohm resistor
Vdd vdd 0 1.2
L1 vdd a 1n
R1 vdd a 1k
C1 a 0 300f
B1 a vdd I=-2m*v(a,vdd)+4m*v(a,vdd)^3
Vt vt 0 0.6
Rd1 vt 2 0.1m
R9 vt w r='100+0*v(2)'
C9 a w 30f
.end
",
    );
    let run = |k, threads| {
        deck.run(
            "hb",
            &[
                "--autonomous",
                "--probe",
                "v(a)",
                "--fund",
                "8.8e9",
                "--harmonics",
                k,
                "--format",
                "json",
                "--threads",
                threads,
            ],
        )
        .unwrap()
    };
    for k in ["5", "9", "15"] {
        let serial = run(k, "1");
        assert_eq!(serial, run(k, "4"));
        assert_eq!(serial, run(k, "8"));
        let data = json::parse(&serial);
        assert_eq!(data["rows"].array().len(), k.parse::<usize>().unwrap() + 1);
        let fundamental = &data["rows"].array()[1];
        close(fundamental.at(1), 8.770895e9);
        close(fundamental.at(4), 0.49467004);
    }
}
