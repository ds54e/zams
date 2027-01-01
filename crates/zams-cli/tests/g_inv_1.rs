//! G-INV-1. Compare every print-grid sample across electrically equivalent
//! decks and the full accepted trajectory hash across worker counts.
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{env, fs, path::PathBuf, process::Command};

#[derive(Debug, PartialEq)]
struct Trace {
    accepted: usize,
    rejected: usize,
    hash: u64,
    samples: Vec<[u64; 2]>,
    measurement: Option<u64>,
}

fn run(deck: &str, osdi: Option<&str>, threads: &str) -> Trace {
    let dir = test_dir::create("invariance");
    let file = dir.join("test.sp");
    fs::write(&file, deck).unwrap();
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.arg("sim")
        .arg(&file)
        .args(["--probe", "v(out)", "--profile", "--threads", threads]);
    if let Some(paths) = osdi {
        cmd.args(["--osdi", paths]);
    }
    let output = cmd.output().unwrap();
    fs::remove_dir_all(dir).unwrap();
    let log = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{deck}\n{log}");
    let field = |key: &str| {
        log.split_whitespace()
            .find_map(|s| s.strip_prefix(key))
            .unwrap()
    };
    assert_eq!(field("threads="), threads);
    let csv = String::from_utf8(output.stdout).unwrap();
    let mut rows = csv.lines();
    assert_eq!(rows.next(), Some("time_s,v(out)"));
    let bits = |s: &str| {
        let v = s.parse::<f64>().unwrap();
        assert!(v.is_finite());
        v.to_bits()
    };
    Trace {
        accepted: field("accepted=").parse().unwrap(),
        rejected: field("rejected=").parse().unwrap(),
        hash: u64::from_str_radix(field("trajectory_hash="), 16).unwrap(),
        samples: rows
            .map(|row| {
                let (time, out) = row.split_once(',').unwrap();
                [bits(time), bits(out)]
            })
            .collect(),
        measurement: log
            .lines()
            .find_map(|s| s.strip_prefix("sample = "))
            .map(bits),
    }
}

struct Case<'a> {
    base: &'a str,
    meter: &'a str,
    stop: &'a str,
    points: usize,
    max_steps: usize,
    volts: f64,
    osdi: Option<&'a str>,
}

impl Case<'_> {
    fn check(&self) -> f64 {
        let simulate = |body: &str| {
            let deck = format!("{body}\n.end\n");
            let one = run(&deck, self.osdi, "1");
            assert!(
                (1..=self.max_steps).contains(&one.accepted),
                "{} accepted for {deck}",
                one.accepted
            );
            assert_eq!(one.samples.len(), self.points, "{deck}");
            assert!(one == run(&deck, self.osdi, "4"), "1T vs 4T for {deck}");
            one
        };
        let base = simulate(self.base);
        let meas = format!(".meas tran sample find v(out) at={}", self.stop);
        // Insert the unrelated island before the load, as in #2346.
        let before = if self.osdi.is_some() {
            "Ch out"
        } else {
            ".tran"
        };
        let zero = self
            .base
            .replace(before, &format!("Iq q 0 0\nRq q 0 1k\n{before}"));
        let measured = format!("{}\n{meas}", self.base);
        let combined = format!("{}\nIprobe out 0 0\n{meas}", self.meter);
        for body in [
            zero.as_str(),
            measured.as_str(),
            self.meter,
            combined.as_str(),
        ] {
            let trace = simulate(body);
            // The unrelated island and passive measurement must leave the
            // mesh size alone. An ammeter changes the MNA dimension and
            // pivot order. Bound both steps and total attempts either way.
            for (a, b) in [
                (base.accepted, trace.accepted),
                (
                    base.accepted + base.rejected,
                    trace.accepted + trace.rejected,
                ),
            ] {
                if body == zero || body == measured {
                    assert_eq!(a, b, "{body}");
                } else {
                    assert!(
                        a.max(b) <= a.min(b) * 105 / 100 + 2,
                        "{a} vs {b} for {body}"
                    );
                }
            }
            if body == measured {
                assert_eq!(base.hash, trace.hash, "{body}");
            }
            for (&[t, x], &[u, y]) in base.samples.iter().zip(&trace.samples) {
                assert_eq!(t, u);
                let error = (f64::from_bits(x) - f64::from_bits(y)).abs();
                assert!(
                    error <= self.volts,
                    "{error} V at {} s for {body}",
                    f64::from_bits(t)
                );
            }
            if body == measured || body == combined {
                assert_eq!(trace.measurement, Some(trace.samples.last().unwrap()[1]));
            }
        }
        f64::from_bits(base.samples.last().unwrap()[1])
    }
}

#[test]
fn bjt_common_emitter() {
    let body = "common emitter
Vcc vcc vee 5
Vin in vee pulse(0 3 1u 0.1u 0.1u 2u 5u)
Rb in b 1k
Q1 out b vee vee q
Rc vcc out 1k
.model q npn
.tran 20n 2u";
    Case {
        base: &body.replace("vee", "0"),
        meter: &format!("{body}\nVm vee 0 0"),
        stop: "2u",
        points: 100,
        max_steps: 220,
        volts: 1e-8,
        osdi: None,
    }
    .check();
}

#[test]
fn diode_bridge() {
    let body = "bridge
V1 l n sin(0 325 50)
D1 l out d
D2 n out d
D3 vee l d
D4 vee n d
C1 out vee 470u
R1 out vee 200
.model d d
.tran 20u 10m";
    Case {
        base: &body.replace("vee", "0"),
        meter: &format!("{body}\nVm vee 0 0"),
        stop: "10m",
        points: 500,
        max_steps: 1100,
        volts: 1e-7,
        osdi: None,
    }
    .check();
}

#[test]
fn nonlinear_capacitance_and_charge_half_bridge() {
    let body = "half
Vin in 0 400
vg1 g1 0 pulse(0 1 1u 10n 10n 3u 10u)
vg2 g2 0 pulse(0 1 5u 10n 10n 4u 10u)
s1 in sw g1 0 sm
s2 sw 0 g2 0 sm
ca in sw C='40p+2n/sqrt(1+abs(v(in,sw))/5)'
cb sw 0 Q='40p*x+20n*(sqrt(1+abs(x)/5)-1)*sgn(x)'
db sw in db
dc 0 sw db
l1 sw out 50u
c1 out 0 10u ic=130
r1 out 0 50
.model db d(is=1e-12 n=1 rs=0.05)
.model sm sw(vt=0.5 vh=0.1 ron=0.1 roff=10meg)
.tran 10n 20u uic";
    Case {
        base: body,
        meter: &body.replace("Vin in 0", "Vm src in 0\nVin src 0"),
        stop: "20u",
        points: 2000,
        max_steps: 4200,
        volts: 1e-6,
        osdi: None,
    }
    .check();
}

#[test]
fn mos_inverter_chain() {
    let body = "inverters
Vdd vdd 0 1.8
Vin in 0 pulse(0 1.8 1n 0.2n 0.2n 3n 7n)
.model nm nmos level=1 vto=0.5 kp=200u
.model pm pmos level=1 vto=-0.5 kp=100u
Mn1 a in 0 0 nm w=1u l=1u
Mp1 a in vdd vdd pm w=2u l=1u
Mn2 b a 0 0 nm w=1u l=1u
Mp2 b a vdd vdd pm w=2u l=1u
Mn3 out b 0 0 nm w=1u l=1u
Mp3 out b vdd vdd pm w=2u l=1u
C1 a 0 20f
C2 b 0 20f
C3 out 0 20f
.tran 10p 12n";
    Case {
        base: body,
        meter: &body.replace("Vdd vdd 0", "Vm src vdd 0\nVdd src 0"),
        stop: "12n",
        points: 1200,
        max_steps: 1550,
        volts: 1e-7,
        osdi: None,
    }
    .check();
}

// scripts/setup_osdi_toolchain.sh stages all three inputs under ZAMS_OSDI_DIR.
#[test]
fn issue_2346_rf_transmission_gate() {
    let root = zams_cli::env_compat::osdi_dir(None).unwrap();
    let lib = env::var_os("IHP_MODELS")
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("ihp_sg13g2/models"))
        .join("cornerMOSlv.lib");
    let psp = env::var_os("PSP")
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("osdi/psp103.osdi"));
    let nqs = psp.with_file_name("psp103_nqs.osdi");
    if !lib.exists()
        && ["ZAMS_OSDI_DIR", "IHP_MODELS", "PSP"]
            .iter()
            .all(|key| env::var_os(key).is_none())
    {
        eprintln!("G-INV-1 SG13G2 unavailable at {}", root.display());
        return;
    }
    let models = format!("{},{}", psp.display(), nqs.display());
    // ngspice-47, mos_tt, reltol=1e-4. Reference endpoints at 12 ns.
    for (ck, ckb, limit, reference) in [
        (
            "pulse(0 1.2 1n 20p 20p 4n 10n)",
            "pulse(1.2 0 1n 20p 20p 4n 10n)",
            1200,
            0.8981295258425015,
        ),
        ("1.2", "0", 750, 0.8988237917292227),
        ("0", "1.2", 750, 0.673106894391713),
    ] {
        let deck = format!(
            "* transmission gate into 100 fF
.lib \"{}\" mos_tt
Vdd vdd 0 1.2
Vck ck 0 {ck}
Vckb ckb 0 {ckb}
Vi in 0 sin(0.6 0.3 20meg)
Xn out ck in 0 sg13_lv_nmos w=2u l=0.13u rfmode=1
Xp out ckb in vdd sg13_lv_pmos w=2u l=0.13u rfmode=1
Ch out 0 100f
.options reltol=1e-4
.tran 20p 12n",
            lib.display()
        );
        let end = Case {
            base: &deck,
            meter: &deck.replace("Ch out", "Vm out hold 0\nCh hold"),
            stop: "12n",
            points: 600,
            max_steps: limit,
            volts: 5e-6,
            osdi: Some(&models),
        }
        .check();
        assert!(
            (end - reference).abs() <= 5e-6,
            "{end} vs {reference} V for {deck}"
        );
    }
}
