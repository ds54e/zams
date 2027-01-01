//! Differential forced shooting (#393) and RF-port conversion gain (#481).
#[path = "../support/analysis_command.rs"]
mod analysis_command;
use std::{
    f64::consts::TAU,
    fs,
    process::{Command, Output},
};

#[path = "../support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

fn run(deck: &str, args: &[&str]) -> Output {
    let dir = test_dir::create("periodic-rf");
    let name = if deck.starts_with("simulator") {
        "test.scs"
    } else {
        "test.sp"
    };
    fs::write(dir.join(name), deck).unwrap();
    let mut out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(analysis_command::args(args[0]))
        .args(&args[1..])
        .args(["--netlist", name, "-o", "full.json"])
        .output()
        .unwrap();
    if out.status.success() {
        out.stdout = fs::read(dir.join("full.json")).unwrap();
    }
    fs::remove_dir_all(dir).unwrap();
    out
}

fn report(deck: &str, args: &[&str]) -> json::Json {
    let out = run(deck, args);
    assert!(
        out.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    json::sweep_table(std::str::from_utf8(&out.stdout).unwrap())
}

fn field(table: &json::Json, key: &str) -> f64 {
    let rows = table["rows"].array();
    assert_eq!(rows.len(), 1);
    let i = table["columns"]
        .array()
        .iter()
        .position(|c| c.string() == key)
        .unwrap();
    rows[0].at(i)
}

fn close(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol,
        "{actual:e} vs {expected:e} (tolerance {tol:e})"
    );
}

#[test]
fn differential_shooting_waveform_and_pac_match_hb() {
    let deck = "Unequal dividers
Vin in 0 SIN(0 0.1 1meg)
R1 in a 1k
R2 a 0 1k
R3 in b 1k
R4 b 0 3k
.tran 10n 1u
.hb 1meg 5
.end";
    let pss = report(deck, &["pss", "--period", "1u", "--probe", "V(a, b)"]);
    assert_eq!(pss["columns"].array()[1].string(), "v(a,b)");
    let hb = report(deck, &["hb", "--probe", "v(a,b)"]);
    let fundamental = &hb["rows"].array()[1];
    let (peak, phase) = (fundamental.at(4), fundamental.at(5).to_radians());
    close(peak, 0.025, 1e-12);
    assert!(pss["rows"].array().len() >= 32);
    for row in pss["rows"].array() {
        close(
            row.at(1),
            peak * (TAU * 1e6 * row.at(0) + phase).cos(),
            1e-10,
        );
    }
    for (probe, gain) in [("v(a,b)", -0.25), ("v(0,b)", -0.75), ("v(a,0)", 0.5)] {
        let pac = report(
            deck,
            &[
                "pac",
                "--period",
                "1u",
                "--frequency",
                "100k",
                "--source",
                "Vin",
                "--probe",
                probe,
            ],
        );
        let hb = report(
            deck,
            &[
                "hb",
                "--pac",
                "100k",
                "--source",
                "Vin",
                "--sideband",
                "0",
                "--probe",
                probe,
            ],
        );
        close(field(&hb, "real"), gain, 1e-12);
        for component in ["real", "imag"] {
            let expected = field(&hb, component);
            close(field(&pac, component), expected, 1e-12);
            close(field(&pac, &format!("strobe_{component}")), expected, 1e-12);
        }
    }
}

#[test]
fn differential_pnoise_cards_read_the_unclamped_terminal() {
    // In #393 the ideal voltage source suppresses the thermal noise at a.
    let spice = "Differential .pnoise probe
Vin a 0 SIN(0 0.1 1meg)
R1 a 0 1k
C1 a 0 1p
R2 b 0 1k
C2 b 0 1p
.tran 25n 1u
.pnoise V(a,b) LIN 1 100k 100k
.end";
    let spectre = "simulator lang=spectre
Vin (a 0) vsource type=sine ampl=0.1 freq=1M
R1 (a 0) resistor r=1k
C1 (a 0) capacitor c=1p
R2 (b 0) resistor r=1k
C2 (b 0) capacitor c=1p
tr tran stop=1u maxstep=25n
pn (a b) pnoise freq=100k";
    for deck in [spice, spectre] {
        let shooting = report(deck, &["pnoise", "--period", "1u"]);
        let hb = report(deck, &["pnoise", "--period", "1u", "--engine", "hb"]);
        close(field(&hb, "output_psd"), 1.657606535e-17, 1e-26);
        close(
            field(&shooting, "output_psd"),
            field(&hb, "output_psd"),
            1e-27,
        );
    }
}

#[test]
fn differential_pnoise_card_matches_hb_with_independent_thermal_sources() {
    let deck = "Independent RC networks
Vin in 0 SIN(0 0.1 1meg)
R1 in a 1k
C1 a 0 1p
R2 b 0 1k
C2 b 0 1p
.tran 25n 1u
.pnoise V(a,b) LIN 1 100k 100k
.end";
    let noise = |extra: &[&str]| {
        let args = [&["pnoise", "--period", "1u"][..], extra].concat();
        field(&report(deck, &args), "output_psd")
    };
    let reference = noise(&["--engine", "hb"]);
    close(reference, 2. * noise(&["--probe", "v(a)"]), 1e-27);
    assert!(reference > 3e-17);
    close(noise(&[]), reference, 1e-27);
    close(noise(&["--flicker"]), reference, 1e-27);
}

#[test]
fn shared_noise_cancels_in_phase_and_quadruples_in_antiphase() {
    let deck = "One coherent source
Vin in 0 SIN(0 0.1 1meg)
R1 in a 1k
Ecopy b 0 a 0 1
Eflip c 0 a 0 -1
.tran 10n 1u
.hb 1meg 5
.pnoise V(a,b) LIN 1 100k 100k
.end";
    let noise = |deck: &str, probe: &str, extra: &[&str]| {
        let args = [&["pnoise", "--period", "1u", "--probe", probe][..], extra].concat();
        field(&report(deck, &args), "output_psd")
    };
    // Exercise the mesh quadrature and the constant reactive pencil.
    for circuit in [deck.to_owned(), deck.replace(".tran", "C1 a 0 100p\n.tran")] {
        let hb = noise(&circuit, "v(a)", &["--engine", "hb"]);
        assert!(hb > 1e-18);
        for mode in [
            ["--engine", "hb"],
            ["--readout", "average"],
            ["--readout", "sampled"],
        ] {
            if mode[1] == "sampled" && circuit == deck {
                // In-phase subtraction removes the direct white path. The
                // single and antiphase outputs both fold unbounded noise.
                close(noise(&circuit, "v(a,b)", &mode), 0., hb * 1e-20);
                for probe in ["v(a)", "v(a,c)"] {
                    let out = run(
                        &circuit,
                        &[
                            "pnoise",
                            "--period",
                            "1u",
                            "--probe",
                            probe,
                            "--readout",
                            "sampled",
                        ],
                    );
                    assert!(
                        !out.status.success()
                            && String::from_utf8_lossy(&out.stderr).contains("unbounded"),
                        "{out:?}"
                    );
                }
                continue;
            }
            let single = noise(&circuit, "v(a)", &mode);
            assert!(single > 1e-18);
            if mode[1] != "sampled" {
                // Allow for the finite TR-BDF2 quadrature on the resistive mesh.
                close(single, hb, hb * 2e-5);
            }
            close(noise(&circuit, "v(a,b)", &mode), 0., single * 1e-20);
            close(noise(&circuit, "v(a,c)", &mode), 4. * single, single * 1e-9);
        }
    }
}

const MIXER_SP: &str = "RF port mixer PAC vs PXF
P1 rf 0 port=1 z0=50
Vlo lo 0 SIN(0.4 0.1 1G)
Rlo lo n1 50
Rrf rf n1 50
D1 n1 if_out dmod
Cif if_out 0 1p
P2 if_out 0 port=2 z0=50
.model dmod D(IS=1e-14)
.hb 1G 9
.tran 10p 5n
.end";

const MIXER_SCS: &str = "simulator lang=spectre
P1 (rf 0) port r=50 num=1 pacmag=1
Vlo (lo 0) vsource type=sine sinedc=0.4 ampl=0.1 freq=1G
Rlo (lo n1) resistor r=50
Rrf (rf n1) resistor r=50
D1 (n1 if_out) dmod
Cif (if_out 0) capacitor c=1p
P2 (if_out 0) port r=50 num=2
model dmod diode is=1e-14
hb1 hb fund=1G harms=9
hbac1 hbac start=1.01G stop=1.01G lin=1
tr tran stop=5n maxstep=10p";

#[test]
fn rf_port_pac_matches_reverse_sideband_pxf() {
    for deck in [MIXER_SP, MIXER_SCS] {
        let pxf = report(
            deck,
            &[
                "hb",
                "--pxf",
                "10meg",
                "--source",
                "P1",
                "--sideband",
                "1",
                "--probe",
                "v(if_out)",
            ],
        );
        let gain = field(&pxf, "magnitude");
        close(gain, 5.22427e-7, 1e-12);
        let source = if deck == MIXER_SP {
            &["--source", "P1"][..]
        } else {
            &[]
        };
        let pac = report(
            deck,
            &[
                &[
                    "hb",
                    "--pac",
                    "1.01G",
                    "--sideband",
                    "-1",
                    "--probe",
                    "v(if_out)",
                ][..],
                source,
            ]
            .concat(),
        );
        close(field(&pac, "gain_db"), 20. * gain.log10(), 1e-9);
        let shooting = report(
            deck,
            &[
                &[
                    "pac",
                    "--period",
                    "1n",
                    "--frequency",
                    "1.01G",
                    "--sideband",
                    "-1",
                    "--probe",
                    "v(0,if_out)",
                ][..],
                source,
            ]
            .concat(),
        );
        for (table, k) in [(&pxf, 1.), (&pac, -1.), (&shooting, -1.)] {
            close(field(table, "input_hz"), 1.01e9, 1e-5);
            close(field(table, "output_hz"), 1e7, 1e-5);
            assert_eq!(field(table, "sideband"), k);
        }
        for key in ["real", "imag"] {
            let expected = field(&pxf, key);
            close(field(&pac, key), expected, gain * 1e-10);
            // The finite shooting mesh observes the same conversion with reversed polarity.
            close(field(&shooting, key), -expected, gain * 2e-5);
        }
    }
}

#[test]
fn spectre_port_phase_and_gain_use_open_circuit_volts() {
    let deck = "simulator lang=spectre
parameters level=2
P1 (a b) port r=75 pacmag=level pacphase=90
Ra (a 0) resistor r=25
Rb (b 0) resistor r=50
Vlo (lo 0) vsource type=sine ampl=1 freq=1M
hb1 hb fund=1M harms=3
hbac1 hbac start=100k stop=100k lin=1";
    let args = ["hb", "--pac", "--sideband", "0", "--probe", "v(a,b)"];
    let pac = report(deck, &args);
    close(field(&pac, "real"), 0., 1e-12);
    close(field(&pac, "imag"), 1., 1e-12);
    close(field(&pac, "gain_db"), 20. * 0.5_f64.log10(), 1e-12);
    let selected = report(deck, &[&args[..], &["--source", "P1"]].concat());
    close(field(&selected, "real"), 0.5, 1e-12);
    close(field(&selected, "imag"), 0., 1e-12);
}

#[test]
fn spectre_port_rejects_pacdbm_with_voltage_guidance() {
    let out = run(
        &MIXER_SCS.replace("pacmag=1", "pacdbm=0"),
        &["hb", "--pac", "--probe", "v(if_out)"],
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && err.contains("pacdbm")
            && err.contains("pacmag")
            && err.contains("open-circuit"),
        "{err}"
    );
}

#[test]
fn issue_1486_pac_includes_voltage_port_phasor() {
    for (ac, extra, re, im) in [
        ("1", "I2 0 in dc 0 ac 0.02", 1., 0.),
        ("1", "", 0.5, 0.),
        ("2 90", "", 0., 1.),
    ] {
        let deck = format!(
            "Matched port mixer
V1 in 0 dc 0 ac {ac} portnum 1 z0 50
Vlo lo 0 sin(0 1 1meg)
R1 in 0 50
B1 out 0 V=v(in)*(1+v(lo))
RL out 0 1k
{extra}
.hb 1meg 3
.tran 10n 2u
.end"
        );
        for args in [
            ["hb", "--pac", "10k", "--sideband", "0", "--probe", "v(out)"],
            [
                "pac",
                "--period",
                "1u",
                "--frequency",
                "10k",
                "--probe",
                "v(out)",
            ],
        ] {
            let table = report(&deck, &args);
            close(field(&table, "real"), re, 1e-10);
            close(field(&table, "imag"), im, 1e-10);
        }
    }
}
