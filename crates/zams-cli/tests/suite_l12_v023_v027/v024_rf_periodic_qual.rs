//! Independent RF qualification through the public CLI. Voltages are peak,
//! input powers are available per tone, and white PSDs are one-sided.
use std::{
    f64::consts::TAU,
    fs,
    process::{Command, Output},
};
use zams_solve::Complex64 as Z;

#[path = "../support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;
use json::Json;

const KB: f64 = 1.380649e-23;
const TEMP: f64 = 300.15;

fn run(deck: &str, network: Option<&str>, args: &[&str]) -> Output {
    let envelope = args.contains(&"--json");
    let dir = test_dir::create("rf-periodic-qual");
    fs::write(dir.join("test.sp"), deck).unwrap();
    if let Some(data) = network {
        fs::write(dir.join("dut.s2p"), data).unwrap();
    }
    let invoke = |threads: &str| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&dir)
            .args(args)
            .args(["--netlist", "test.sp", "--threads", threads]);
        if !envelope {
            cmd.args(["-o", "full.json"]);
        }
        let mut output = cmd.output().unwrap();
        if !envelope && output.status.success() {
            output.stdout = fs::read(dir.join("full.json")).unwrap();
        }
        output
    };
    let serial = invoke("1");
    let parallel = invoke("4");
    fs::remove_dir_all(dir).unwrap();
    // Require identical bytes even for signed zeros, nulls and diagnostics.
    assert_eq!(serial.status, parallel.status, "{args:?}");
    assert_eq!(serial.stderr, parallel.stderr, "{args:?}");
    assert_eq!(
        String::from_utf8_lossy(&serial.stdout),
        crate::result::serial_provenance(std::str::from_utf8(&parallel.stdout).unwrap()),
        "{args:?} changed between 1T and 4T"
    );
    serial
}

struct Table(Json);

impl Table {
    fn read(out: Output) -> Self {
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let table = Self(json::sweep_table(std::str::from_utf8(&out.stdout).unwrap()));
        assert!(!table.rows().is_empty());
        table
    }

    fn rows(&self) -> &[Json] {
        self.0["rows"].array()
    }

    fn column(&self, name: &str) -> usize {
        self.0["columns"]
            .array()
            .iter()
            .position(|v| v.string() == name)
            .unwrap_or_else(|| panic!("missing column {name}"))
    }

    fn value(&self, i: usize, name: &str) -> f64 {
        self.rows()[i].at(self.column(name))
    }
}

fn report(deck: &str, args: &[&str]) -> Table {
    Table::read(run(deck, None, args))
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!(
        (got - want).abs() <= tolerance,
        "{got:e} vs {want:e}, tolerance {tolerance:e}"
    );
}

fn phasor(angle: f64) -> Z {
    Z::new(angle.cos(), angle.sin())
}

fn oscillator(deck: &str, start: &str, guess: &str, nominal: f64) {
    // Shooting must find the orbit from the finite current kick without a
    // period guess. Time stamps start at the detected phase crossing.
    let pss = report(
        deck,
        &["pss", "--autonomous", "--start", start, "--probe", "v(out)"],
    );
    let rows = pss.rows();
    let end = rows.last().unwrap();
    let f0 = (end.at(0) - rows[0].at(0)).recip();
    close(end.at(1), rows[0].at(1), 1e-7);
    let min = rows.iter().map(|r| r.at(1)).fold(f64::INFINITY, f64::min);
    let max = rows
        .iter()
        .map(|r| r.at(1))
        .fold(f64::NEG_INFINITY, f64::max);
    close(max - min, 2., 0.005);
    let hb = report(
        deck,
        &[
            "hb",
            "--autonomous",
            "--fund",
            guess,
            "--harmonics",
            "9",
            "--probe",
            "v(out)",
        ],
    );
    let carrier = hb.value(1, "fundamental_hz");
    close(hb.value(1, "amplitude"), 1., 0.001);
    // Both circuits reduce to x'' - mu*(1-4x^2)*x' + x = 0 in
    // normalized time. The leading frequency pulling is -mu^2/16.
    close(f0 / nominal, 1., 0.001);
    close(carrier / nominal, 1., 0.001);
    close(f0 / carrier, 1., 5e-5);
}

#[test]
fn cross_coupled_negative_gm_lc_startup() {
    // Odd mode has 0.6 mS excess negative G, common mode is damped.
    oscillator(
        "Cross-coupled tank
L1 out 0 1u
C1 out 0 1n
R1 out 0 1k
L2 neg 0 1u
C2 neg 0 1n
R2 neg 0 1k
B1 out 0 I=1.6m*v(neg)-0.8m*v(neg)^3
B2 neg 0 I=1.6m*v(out)-0.8m*v(out)^3
Ikick neg out PWL(0 0 5n 20m 10n 0)
.tran 1n 20u
.end",
        "12u",
        "5meg",
        1. / (TAU * (1e-6_f64 * 1e-9).sqrt()),
    );
}

#[test]
fn wien_bridge_rc_startup() {
    // Equal RC arms give beta(s) = sRC / ((sRC)^2 + 3sRC + 1).
    oscillator(
        "Wien bridge
Bamp drive 0 V=3.04*v(out)-0.0533333333333*v(out)^3
R1 drive a 1k
C1 a out 1n
R2 out 0 1k
C2 out 0 1n
Ikick 0 out PWL(0 0 100n 1m 200n 0)
.tran 25n 400u
.end",
        "260u",
        "160k",
        1. / (TAU * 1e3 * 1e-9),
    );
}

// For an exponential junction excited by Vb + A sin(wt), the peak phasor
// of harmonic h is 2 Is exp(Vb/Vt) I_h(A/Vt) (-j)^h. Compute the modified
// Bessel function by its power series, independently of both orbit solvers.
fn junction_spectrum(deck: &str, bias: f64, peak: f64, resistance: f64, cap: f64) {
    let hb = report(deck, &["hb", "--probe", "v(out)"]);
    let pss = report(
        deck,
        &[
            "pss", "--engine", "shooting", "--period", "1u", "--probe", "v(out)",
        ],
    );
    let vt = KB * TEMP / 1.602176634e-19;
    let x = peak / (2. * vt);
    for h in 1..=4 {
        let mut term = (1..=h).fold(1., |v, i| v * x / i as f64);
        let mut bessel = term;
        for m in 1..=16 {
            term *= x * x / (m * (m + h)) as f64;
            bessel += term;
        }
        let omega = TAU * 1e6 * h as f64;
        let expected = phasor(-TAU * h as f64 / 4.)
            * (2e-14 * (bias / vt).exp() * bessel * resistance)
            / Z::new(1., omega * cap * resistance.abs());
        close(hb.value(h, "frequency_hz"), 1e6 * h as f64, 1e-8);
        let harmonic = phasor(hb.value(h, "phase_deg").to_radians()) * hb.value(h, "amplitude");
        // Integrate over actual time intervals, including a possible short
        // final step. The factor two converts Fourier coefficients to peaks.
        let sample = |row: &Json| phasor(-omega * row.at(0)) * row.at(1);
        let shooting = pss.rows().windows(2).fold(Z::default(), |acc, pair| {
            acc + (sample(&pair[0]) + sample(&pair[1])) * ((pair[1].at(0) - pair[0].at(0)) * 1e6)
        });
        close((harmonic - expected).abs() / expected.abs(), 0., 1e-5);
        close((shooting - expected).abs() / expected.abs(), 0., 0.002);
        close((shooting - harmonic).abs() / harmonic.abs(), 0., 0.002);
    }
}

#[test]
fn diode_rectifier_hb_and_shooting_harmonics() {
    junction_spectrum(
        "Rectified diode current into a transimpedance filter
Vin in 0 SIN(0.52 0.045 1meg)
D1 in sense dmod
Vsense sense 0 0
Fcopy 0 out Vsense 1
R1 out 0 2k
C1 out 0 30p
.model dmod D(IS=1e-14)
.tran 1n 1u
.hb 1meg 15
.end",
        0.52,
        0.045,
        2000.,
        30e-12,
    );
}

#[test]
fn common_emitter_bjt_hb_and_shooting_harmonics() {
    junction_spectrum(
        "Forward-active common emitter
Vdd vdd 0 5
Vin in 0 SIN(0.65 0.018 1meg)
Q1 out in 0 qa
Rc vdd out 2k
C1 out 0 20p
.model qa NPN(IS=1e-14 BF=150)
.tran 1n 1u
.hb 1meg 15
.end",
        0.65,
        0.018,
        -2000.,
        20e-12,
    );
}

fn power_db(ratio: f64) -> f64 {
    10. * ratio.log10()
}

fn check_mixer_noise(deck: &str, expected: impl Fn(f64) -> f64) {
    for engine in ["shooting", "hb"] {
        let t = report(
            deck,
            &[
                "pss",
                "--pnoise",
                "--engine",
                engine,
                "--period",
                "1u",
                "--probe",
                "v(out)",
                "--frequency",
                "100k,300k",
            ],
        );
        assert_eq!(t.rows().len(), 2);
        for (i, hz) in [100e3, 300e3].into_iter().enumerate() {
            close(t.value(i, "frequency_hz"), hz, 1e-8);
            close(power_db(t.value(i, "output_psd") / expected(hz)), 0., 0.01);
        }
    }
}

#[test]
fn loaded_passive_mixer_folds_both_thermal_sidebands() {
    // The pair of controlled sources implements a lossless commutating
    // transformer, m=sin(wt). Its output resistance is (R m^2) || RL.
    let deck = "Passive mixer
Vlo lo 0 SIN(0 1 1meg)
Rheat a 0 1k
Bmix out 0 V=v(a)*v(lo)
Bret a 0 I=-i(Bmix)*v(lo)
Rload out 0 2k
.hb 1meg 9
.tran 2n 1u
.end";
    let hb = report(
        deck,
        &[
            "hb",
            "--pnoise",
            "100k,300k",
            "--probe",
            "v(out)",
            "--top-k",
            "2",
        ],
    );
    let (r, load) = (1000., 2000.);
    // <1/(1+a sin^2)> = 1/sqrt(1+a). The +/-1 Fourier coefficients
    // of m/(1+a m^2) each have magnitude <m^2/(1+a m^2)>.
    let a: f64 = r / load;
    let fold = (1. - (1. + a).sqrt().recip()) / a;
    let total = 4. * KB * TEMP * r * fold;
    let side = total * fold;
    check_mixer_noise(deck, |_| total);
    assert_eq!(hb.rows().len(), 4);
    for (i, hz) in [100e3, 300e3].into_iter().enumerate() {
        let mut bands = [0.; 2];
        for (j, band) in bands.iter_mut().enumerate() {
            let k = 2 * i + j;
            close(hb.value(k, "frequency_hz"), hz, 1e-8);
            close(power_db(hb.value(k, "output_psd") / total), 0., 0.01);
            assert_eq!(
                hb.rows()[k].array()[hb.column("contributor")].string(),
                "rheat"
            );
            *band = hb.value(k, "sideband");
            close(power_db(hb.value(k, "contributor_psd") / side), 0., 0.01);
        }
        bands.sort_by(f64::total_cmp);
        assert_eq!(bands, [-1., 1.]);
    }
}

#[test]
fn open_circuit_mixer_translates_filtered_noise_without_loading_input() {
    // The return current of the lossless transformer is exactly zero at
    // open circuit. The two noise bands now see different input RC gains.
    let deck = "Open mixer
Vlo lo 0 SIN(0 1 1meg)
Rheat a 0 1k
C1 a 0 200p
Bmix out 0 V=v(a)*v(lo)
Bret a 0 I=-i(Bmix)*v(lo)
.hb 1meg 9
.tran 2n 1u
.end";
    let side = |hz: f64| KB * TEMP * 1000. / (1. + (TAU * hz * 2e-7).powi(2));
    check_mixer_noise(deck, |hz| side(1e6 - hz) + side(1e6 + hz));
}

#[test]
fn modulated_feedback_with_a_growing_mode_has_no_stationary_noise() {
    // Average net conductance is 1 mS - 4 mS <sin^2> = -1 mS.
    // The derivative vanishes at the first phase but is real feedback.
    let out = run(
        "Pumped negative conductance
Vlo lo 0 SIN(0 1 1meg)
Rload out 0 1k
C1 out 0 1n
Bpump 0 out I=0.004*v(out)*v(lo)^2
.hb 1meg 9
.end",
        None,
        &["hb", "--json", "--pnoise", "100k", "--probe", "v(out)"],
    );
    assert_eq!(out.status.code(), Some(4));
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(report["summary"]["stability"].string(), "UNSTABLE");
    assert_eq!(
        report["summary"]["reason_code"].string(),
        "DRIVEN_ORBIT_UNSTABLE"
    );
    assert!(report["runs"].array()[0]["table"]["rows"]
        .array()
        .is_empty());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("unstable orbit") && err.contains("Floquet"),
        "{err}"
    );
}

#[test]
fn feedforward_current_mixer_folds_noise_into_a_fixed_rc_pole() {
    let deck = "Current mixer with a fixed output pole
Vlo lo 0 SIN(0 1 1meg)
Rheat a 0 1k
Bmix 0 out I=0.002*v(a)*v(lo)
Rload out 0 1k
C1 out 0 200p
.hb 1meg 9
.tran 2n 1u
.end";
    // Both translated bands have gain gm*Rload/2 = 1. Rload contributes
    // one more independent thermal source at the observation frequency.
    check_mixer_noise(deck, |hz| {
        3. * 4. * KB * TEMP * 1000. / (1. + (TAU * hz * 2e-7).powi(2))
    });
}

#[test]
fn unrounded_hb_and_modulated_white_noise_are_bit_exact_across_workers() -> zams_solve::Result<()> {
    use zams_solve::{
        floquet::{NoiseSource, NoiseSpectrum},
        AnalyticWaveform, CircuitBuilder, Source, GROUND,
    };
    let solve = |workers| -> zams_solve::Result<Vec<u64>> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let (r, c) = (1000., 200e-12);
        b.resistor(out, GROUND, r);
        b.capacitor(out, GROUND, c);
        let drive = AnalyticWaveform::parse("sin", &[0., 1e-3, 1e6], 1e-9, 1e-6)?;
        b.current(GROUND, out, Source::Analytic(drive));
        let circuit = b.build()?;
        circuit.set_osdi_workers(workers);
        let hb = circuit.harmonic_balance(1e6, 9)?;
        let mut bits: Vec<_> = hb
            .harmonics
            .iter()
            .flatten()
            .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
            .collect();
        // The modulation weights 1, 0.4, 0.4 act on independent input
        // frequencies before the RC filter at the observation frequency.
        for hz in [130e3, 370e3, 1.7e6] {
            let noise = circuit.hb_pnoise(&hb, hz, out, |t, _| {
                let m = 1. + 0.8 * (TAU * 1e6 * t).cos();
                Ok(vec![NoiseSource::between(
                    out,
                    GROUND,
                    NoiseSpectrum::White(4. * KB * TEMP / r * m * m),
                )])
            })?;
            let expected = 4. * KB * TEMP * r * 1.32 / (1. + (TAU * hz * r * c).powi(2));
            close(noise.output_psd / expected, 1., 1e-10);
            bits.extend([noise.output_psd.to_bits(), noise.half_band_psd.to_bits()]);
        }
        Ok(bits)
    };
    assert_eq!(solve(1)?, solve(4)?);
    Ok(())
}

#[test]
fn nonlinear_mixer_ssb_and_dsb_noise_figure() {
    let deck = "Active mixer with additive output noise
P1 in 0 port=1 z0=50
P2 out 0 port=2 z0=50
Vlo lo 0 SIN(0 1 1meg)
Bmix drive 0 V=v(in)*(2*v(lo)+v(lo)^3)
Radd drive out 50
.hb 1meg 9
.end";
    let nf = report(
        deck,
        &[
            "rf",
            "--engine",
            "hb",
            "--nf",
            "--frequency",
            "100k",
            "--ref-sideband",
            "-1",
        ],
    );
    // 2 sin + sin^3 = (11 sin - sin(3x))/4. Each sideband sees the
    // 1/2 output divider, as does Radd. The source is specified at 290 K.
    let source = 4. * KB * 290. * 50.;
    let signal = source * (11_f64 / 16.).powi(2);
    let total = 2. * (signal + source / 256.) + KB * TEMP * 50.;
    assert_eq!(nf.rows().len(), 2);
    for (i, mode) in ["ssb", "dsb"].into_iter().enumerate() {
        assert_eq!(nf.rows()[i].array()[nf.column("nf_mode")].string(), mode);
        let reference = signal * (i + 1) as f64;
        close(power_db(nf.value(i, "output_psd") / total), 0., 0.01);
        close(nf.value(i, "nf_db"), power_db(total / reference), 0.01);
    }
}

const CUBIC: &str = "Matched cubic transconductor
P1 in 0 port=1 z0=50
Rin in 0 50
P2 out 0 port=2 z0=50
Bamp 0 out I=0.08*v(in)-0.16*v(in)^3
.end";

const PAIR: &str = "Ideal differential pair at Vt = 26 mV
P1 in 0 port=1 z0=50
Rin in 0 50
P2 out 0 port=2 z0=50
Bamp 0 out I=0.005*tanh(v(in)/0.052)
.end";

fn rf(deck: &str, engine: &str, options: &[&str]) -> Table {
    let base = [
        "rf", "--f1", "1meg", "--engine", engine, "--rs", "50", "--rl", "50",
    ];
    report(deck, &[&base[..], options].concat())
}

fn dbm(peak_squared: f64) -> f64 {
    power_db(1000. * peak_squared / (2. * 50.))
}

fn intercept(deck: &str, start: &str, stop: &str, peak_squared: f64, gain: f64, tol: f64) {
    for engine in ["hb", "qphb"] {
        let table = rf(
            deck,
            engine,
            &[
                "--ip3",
                "1.025meg",
                "--report",
                "summary",
                "--start-dbm",
                start,
                "--stop-dbm",
                stop,
                "--step-db",
                "5",
            ],
        );
        assert_eq!(table.rows().len(), if engine == "hb" { 1 } else { 2 });
        for i in 0..table.rows().len() {
            close(table.value(i, "im3_hz"), [975e3, 1050e3][i], 1e-7);
            close(table.value(i, "gain_db"), power_db(gain * gain), 1e-9);
            close(table.value(i, "iip3_dbm"), dbm(peak_squared), tol);
            close(
                table.value(i, "oip3_dbm"),
                dbm(peak_squared * gain * gain),
                tol,
            );
        }
    }
}

#[test]
fn cubic_equal_tone_intercepts_use_linear_gain() {
    // A finite drive exposes any use of the compressed carrier in place
    // of the asymptote, even within the CLI's 0.05 dB small-signal gate.
    intercept(CUBIC, "-26", "-21", 4. * 0.08 / (3. * 0.16), 4., 1e-6);
}

#[test]
fn differential_pair_equal_tone_intercepts() {
    // tanh(x) = x - x^3/3 + ... with x = Vdiff/(2 Vt), so V_IIP3 = 4 Vt.
    intercept(
        PAIR,
        "-55",
        "-50",
        (4_f64 * 0.026).powi(2),
        0.005 * 50. / 0.052,
        0.01,
    );
}

fn compression(deck: &str, peak_squared: f64, gain: f64) {
    for engine in ["hb", "shooting"] {
        let options: &[&str] = if engine == "hb" {
            &["--p1db", "--harmonics", "15"]
        } else {
            &["--p1db"]
        };
        let table = rf(deck, engine, options);
        assert_eq!(table.rows().len(), 1);
        close(table.value(0, "input_p1db_dbm"), dbm(peak_squared), 0.02);
        close(
            table.value(0, "output_p1db_dbm"),
            dbm(peak_squared * gain * gain) - 1.,
            0.02,
        );
    }
}

#[test]
fn cubic_one_db_compression() {
    let ratio = 10_f64.powf(-1. / 20.);
    compression(CUBIC, (1. - ratio) * 4. * 0.08 / (3. * 0.16), 4.);
}

#[test]
fn differential_pair_one_db_compression() {
    // Solve the exact first Fourier coefficient of tanh(A cos(theta)),
    // normalized by A. The cubic Taylor approximation is insufficient here.
    let (mut lo, mut hi) = (0., 2.);
    for _ in 0..50 {
        let a = f64::midpoint(lo, hi);
        let ratio = (0..512)
            .map(|k| {
                let c = (TAU * k as f64 / 512.).cos();
                (a * c).tanh() * c
            })
            .sum::<f64>()
            / (256. * a);
        if ratio > 10_f64.powf(-1. / 20.) {
            lo = a;
        } else {
            hi = a;
        }
    }
    compression(PAIR, (0.052 * hi).powi(2), 0.005 * 50. / 0.052);
}

// Normalize the opened two-port by Y11+Y22=2 mS. With F=Y12/sum and
// R=Y21/sum the Tian ratio is F+R, the directed gain is (F-R)/(1+2R).
fn feedback(first_stage: &str, gain: f64, reverse: f64) {
    let deck = format!(
        "Three buffered RC poles
Rp p 0 1k
Rn n 0 1k
{first_stage}
E2 c 0 a 0 1
R2 c d 1k
C2 d 0 1n
E3 e 0 d 0 1
R3 e f 1k
C3 f 0 1n
Gforward p 0 f 0 {}m
Vprobe p n 0
.stb Vprobe dec 60 10k 2meg
.tran 1n 50n
.end",
        2. * gain
    );
    let pole = 1e6 / TAU;
    for tian in [false, true] {
        let options: &[&str] = if tian {
            &["stb", "--periodic", "--period", "50n"]
        } else {
            &["stb"]
        };
        let table = report(&deck, options);
        let response = |x: f64| {
            let d = Z::new(1., x);
            let f = Z::new(gain, 0.) / (d * d * d);
            let r = Z::new(reverse, 0.);
            if tian {
                f + r
            } else {
                (f - r) * (1. + 2. * reverse).recip()
            }
        };
        let phase = |z: Z| z.im.atan2(z.re).to_degrees().rem_euclid(360.) - 360.;
        // The first unity crossing precedes the negative-real crossing,
        // which occurs at Im((1+jx)^3) = 3x-x^3 = 0 for either ratio.
        let crossing = 3_f64.sqrt();
        let (mut lo, mut hi) = (0., crossing);
        for _ in 0..50 {
            let mid = f64::midpoint(lo, hi);
            if response(mid).abs() > 1. {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let mut count = 0;
        let mut margins = [0; 2];
        for (i, row) in table.rows().iter().enumerate() {
            if tian && row.array()[0].string() != "tian_sideband_0" {
                assert_eq!(row.array()[0].string(), "floquet_multiplier");
                assert!(table.value(i, "magnitude") < 1.);
                continue;
            }
            count += 1;
            let expected = response(table.value(i, "frequency_hz") / pole);
            let (re, im) = if tian {
                ("real", "imag")
            } else {
                ("real(T)", "imag(T)")
            };
            let got = Z::new(table.value(i, re), table.value(i, im));
            close((got - expected).abs() / expected.abs(), 0., 1e-8);
            close(table.value(i, "magnitude"), expected.abs(), 1e-8);
            close(table.value(i, "phase_deg"), phase(expected), 1e-6);
            if let Json::Number(hz) = row.array()[table.column("unity_gain_hz")] {
                margins[0] += 1;
                close(hz / (pole * hi), 1., 0.001);
                close(
                    table.value(i, "phase_margin_deg"),
                    180. + phase(response(hi)),
                    0.1,
                );
            }
            if let Json::Number(hz) = row.array()[table.column("phase_crossing_hz")] {
                margins[1] += 1;
                close(hz / (pole * crossing), 1., 0.001);
                close(
                    table.value(i, "gain_margin_db"),
                    -20. * response(crossing).abs().log10(),
                    0.03,
                );
            }
        }
        assert!(count >= 138);
        assert_eq!(margins, [1, 1]);
    }
}

#[test]
fn single_loop_rc_gain_and_margins() {
    feedback(
        "E1 drive 0 n 0 1
R1 drive a 1k
C1 a 0 1n",
        4.,
        0.,
    );
}

#[test]
fn nested_feedback_and_bilateral_tian_gain_and_margins() {
    // The local loop feeds back a/2. Its closed transfer is
    // 2mS/(1mS + 2mS/2 + s*2nF). Reverse coupling distinguishes the
    // two injection conventions at the outer loop probe.
    feedback(
        "Gdrive 0 a n fb 2m
R1 a 0 2k
C1 a 0 2n
Rfb a fb 1k
Rg fb 0 1k
Greverse n 0 p 0 0.2m",
        5.,
        0.1,
    );
}

const NPORT: &str = "Measured two-port
P1 a 0 port=1 z0=50
P2 b 0 port=2 z0=50
Ydut a 0 b 0 nport file=\"dut.s2p\"
.sp lin 5 1meg 3meg
.end";

fn accepted_network(data: &str, fmax: f64) -> Table {
    let out = run(NPORT, Some(data), &["sp"]);
    assert!(out.stderr.is_empty());
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let diagnostics = report["diagnostics"].array();
    if fmax < 3e6 {
        // Even a constant fit is extrapolated beyond the last measurement.
        assert_eq!(diagnostics.len(), 1);
        assert_eq!(diagnostics[0]["code"].string(), "NPORT_OUT_OF_BAND");
        assert_eq!(diagnostics[0]["severity"].string(), "warning");
        let err = diagnostics[0]["message"].string();
        assert_eq!(err.lines().count(), 1, "{err}");
        assert!(err.contains("test.sp:4: nport ydut extrapolates "), "{err}");
        assert!(
            err.ends_with(&format!(
                "dut.s2p to 3e6 Hz beyond Touchstone fmax {fmax:e} Hz"
            )),
            "{err}"
        );
    } else {
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
    }
    let sp = Table::read(out);
    assert_eq!(sp.rows().len(), 5);
    sp
}

#[test]
fn passive_causal_two_port_interpolates_complex_s_parameters() {
    // One stable real pole, norm 0.8 at DC. Half-MHz points are off-grid.
    let data = "# MHz S RI R 50
0 0.1 0 0.7 0 0.7 0 0.1 0
1 0.05 -0.05 0.35 -0.35 0.35 -0.35 0.05 -0.05
2 0.02 -0.04 0.14 -0.28 0.14 -0.28 0.02 -0.04
3 0.01 -0.03 0.07 -0.21 0.07 -0.21 0.01 -0.03";
    let sp = accepted_network(data, 3e6);
    for i in 0..5 {
        let x = 1. + i as f64 / 2.;
        close(sp.value(i, "frequency_hz"), x * 1e6, 1e-8);
        let s = |name| {
            Z::new(
                sp.value(i, &format!("{name}_re")),
                sp.value(i, &format!("{name}_im")),
            )
        };
        for (name, dc) in [("s11", 0.1), ("s21", 0.7), ("s12", 0.7), ("s22", 0.1)] {
            close((s(name) - Z::new(dc, 0.) / Z::new(1., x)).abs(), 0., 1e-12);
        }
        // Symmetric matrix with equal diagonals has even and odd eigenmodes.
        let sigma = (s("s11") + s("s21")).abs().max((s("s11") - s("s21")).abs());
        assert!(sigma <= 1.);
    }
}

#[test]
fn lossless_transformer_is_accepted_at_the_passivity_boundary() {
    // Both singular values of this orthogonal scattering matrix are one.
    let data = "# MHz S RI R 50\n1 0.6 0 0.8 0 0.8 0 -0.6 0";
    let sp = accepted_network(data, 1e6);
    for i in 0..sp.rows().len() {
        for (port, gain) in [("s11", 0.6), ("s21", 0.8), ("s12", 0.8), ("s22", -0.6)] {
            close(sp.value(i, &format!("{port}_re")), gain, 1e-14);
            close(sp.value(i, &format!("{port}_im")), 0., 1e-14);
        }
    }
}

#[test]
fn rounded_four_and_six_digit_lossless_two_ports_fit_passively() {
    // For [[r, t], [t, -r]] both singular values equal hypot(r, t).
    for (r, t) in [("0.7071", "0.7072"), ("0.707107", "0.707107")] {
        let sp = accepted_network(&format!("# MHz S RI R 50\n1 {r} 0 {t} 0 {t} 0 -{r} 0"), 1e6);
        let (r, t) = (r.parse::<f64>().unwrap(), t.parse::<f64>().unwrap());
        let sigma = r.hypot(t);
        assert!(sigma > 1.);
        for i in 0..sp.rows().len() {
            for (port, gain) in [("s11", r), ("s21", t), ("s12", t), ("s22", -r)] {
                close(sp.value(i, &format!("{port}_re")), gain / sigma, 1e-12);
                close(sp.value(i, &format!("{port}_im")), 0., 1e-12);
            }
        }
    }
}

#[test]
fn dc_roundoff_is_accepted_for_static_and_sampled_two_ports() {
    for (records, fmax) in [
        ("0 0 0 0.5 1e-6 0 0 0 0", 0.),
        ("0 0 0 0.5 1e-6 0 0 0 0\n1 0 0 0.5 0 0 0 0 0", 1e6),
        ("0 0 0 0.5 -0.02 0 0 0 0", 0.),
        ("0 0 0 0.5 0.02 0 0 0 0\n1 0 0 0.5 0 0 0 0 0", 1e6),
    ] {
        let sp = accepted_network(&format!("# MHz S RI R 50\n{records}"), fmax);
        for i in 0..sp.rows().len() {
            close(sp.value(i, "s21_re"), 0.5, 1e-12);
            close(sp.value(i, "s21_im"), 0., 1e-12);
        }
    }
}

#[test]
fn passivity_rounding_allowance_includes_the_upper_bound() {
    let sp = accepted_network("# MHz S RI R 50\n1 0 0 1.0005 0 0 0 0 0", 1e6);
    close(sp.value(0, "s21_re"), 1., 1e-12);
}

fn rejected_network(data: &str, reason: &str) -> Json {
    let out = run(NPORT, Some(data), &["sp"]);
    assert!(!out.status.success());
    assert!(out.stdout.is_empty());
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(
        err.contains("test.sp:4") && err.contains("dut.s2p") && err.contains(reason),
        "{err}"
    );
    json::parse(&err[err.find('{').unwrap()..])
}

#[test]
fn nonpassive_two_ports_report_frequency_and_singular_value_before_fitting() {
    // The coupled matrix has sigma = 1.01 despite every |Sij| being below one.
    for (records, hz, sigma) in [
        ("1 0 0 0.6 0 0 0 0 0\n3 0 0 1.05 0 0 0 0 0", 3e6, 1.05),
        ("2 0.505 0 0 0.505 0.505 0 0 0.505", 2e6, 1.01),
        ("1 0 0 1.000501 0 0 0 0 0", 1e6, 1.000501),
    ] {
        let d = rejected_network(
            &format!("# MHz S RI R 50\n{records}"),
            "passivity violation",
        );
        assert_eq!(d["code"].string(), "nport_passivity");
        close(d["frequency_hz"].number(), hz, 0.);
        close(d["sigma_max"].number(), sigma, 1e-12);
        close(d["limit"].number(), 1., 0.);
        close(d["tolerance"].number(), 5e-4, 0.);
    }
}

#[test]
fn delay_and_advance_have_equal_gain_but_different_causal_fits() {
    use std::fmt::Write;
    let samples = |step: i32| {
        let mut data = String::from("# MHz S MA R 50\n");
        for i in 0..=8 {
            let phase = i * step;
            writeln!(data, "{i} 0 0 0.8 {phase} 0.8 {phase} 0 0").unwrap();
        }
        data
    };
    let sp = Table::read(run(NPORT, Some(&samples(-45)), &["sp"]));
    for i in 0..sp.rows().len() {
        let delay = phasor(-TAU * sp.value(i, "frequency_hz") * 125e-9) * 0.8;
        let got = Z::new(sp.value(i, "s21_re"), sp.value(i, "s21_im"));
        close((got - delay).abs(), 0., 1e-12);
    }
    let d = rejected_network(&samples(45), "causal passive fit");
    assert_eq!(d["code"].string(), "nport_fit_residual");
    assert!(d["relative_rms_db"].number() > d["limit_db"].number());
}

#[test]
fn causal_real_network_requires_real_dc() {
    let d = rejected_network(
        "# MHz S RI R 50
0 0 0 0.5 -0.020001 0 0 0 0
1 0 0 0.5 0 0 0 0 0",
        "causal fit",
    );
    assert_eq!(d["code"].string(), "nport_complex_dc");
    close(d["frequency_hz"].number(), 0., 0.);
    close(d["output_port"].number(), 2., 0.);
    close(d["input_port"].number(), 1., 0.);
    close(d["imag"].number(), -0.020001, 1e-15);
}

#[test]
fn switched_capacitor_charge_sharing_filter_pss_and_sampled_transfer() {
    // Two nonoverlapping sin^2 conductance windows each integrate to T/4.
    // First sample Vin and reset Cout, then redistribute the stored charge.
    // Teraohm bleeds define DC with both switches open (T/RC <= 1e-8).
    let deck = "Two-phase switched capacitor filter
Vin in 0 1
Vclk clk 0 SIN(0 1 1meg)
Cfly a 0 100p
Cout out 0 300p
Ra a 0 1T
Ro out 0 1T
Bsamp in a I=0.004*max(v(clk),0)^2*(v(in)-v(a))
Breset out 0 I=0.0012*max(v(clk),0)^2*v(out)
Bxfer a out I=0.003*max(-v(clk),0)^2*(v(a)-v(out))
.tran 2n 1u
.end";
    let a = (-10_f64).exp(); // sampling decay
    let b = (-1_f64).exp(); // reset decay
    let r = (-10_f64).exp(); // differential decay during sharing

    // Sharing preserves (Va + 3 Vout)/4 and multiplies Va-Vout by r.
    // M = share * diag(a,b), det(M)=rab. Solve (zI-M)x = share*[u,0].
    let trace = (0.25 + 0.75 * r) * a + (0.75 + 0.25 * r) * b;
    let transfer =
        |z: Z, u: Z| z * u * ((1. - r) / 4.) / (z * z - z * trace + Z::new(r * a * b, 0.));
    let dc = transfer(Z::new(1., 0.), Z::new(1. - a, 0.)).re;
    let pss = report(deck, &["pss", "--probe", "v(out)", "--period", "1u"]);
    let rows = pss.rows();
    close(rows[0].at(1), dc, 1e-5);
    close(rows.last().unwrap().at(1), rows[0].at(1), 1e-8);
    let reset = rows
        .iter()
        .find(|row| (row.at(0) - 0.5e-6).abs() < 1e-15)
        .unwrap();
    close(reset.at(1), b * dc, 1e-5);
    for (hz, cycles) in [("100k", 0.1), ("330k", 0.33)] {
        let pac = report(
            deck,
            &[
                "pss",
                "--pac",
                "--source",
                "Vin",
                "--probe",
                "v(out)",
                "--period",
                "1u",
                "--frequency",
                hz,
            ],
        );
        let got = Z::new(pac.value(0, "strobe_real"), pac.value(0, "strobe_imag"));
        // Integrating factor for the first half-cycle in normalized time:
        // D(t) = integral_0^t 40 sin^2(2 pi s) ds. Integrate the sinusoidal
        // drive against exp(D(t)-D(1/2)) by independent midpoint quadrature.
        let dt = 0.5 / 4096.;
        let u = (0..4096).fold(Z::default(), |acc, i| {
            let t = (i as f64 + 0.5) * dt;
            let d = 20. * t - 10. / TAU * (2. * TAU * t).sin();
            acc + phasor(TAU * cycles * t) * (dt * 40. * (TAU * t).sin().powi(2) * (d - 10.).exp())
        });
        let expected = transfer(phasor(TAU * cycles), u);
        close((got - expected).abs() / expected.abs(), 0., 1e-4);
    }
}
