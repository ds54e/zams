#[path = "../../../zams-solve/tests/support/archived_deck.rs"]
mod archived_deck;
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{
    fs::{self, File},
    path::Path,
    process::Command,
};
use zams_cli::xwf2::Writer;
use zams_solve::{parse_spice_str, Config, Simulator, Source, GROUND};

const UI: f64 = 40e-12;
fn report(file: &Path, extra: &[&str]) -> json::Json {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["wave", "eye"])
        .arg(file)
        .args([
            "--mode",
            "statistical",
            "--probe",
            "out",
            "--ui",
            "40p",
            "--target-ber",
            "0.001",
        ])
        .args(extra)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    json::parse(std::str::from_utf8(&output.stdout).unwrap())
}

fn prbs() -> impl Iterator<Item = bool> {
    let mut state = 0x7fff;
    (0..10032).map(move |_| {
        state = ((state << 1) & 32767) | (((state >> 14) ^ (state >> 13)) & 1);
        state & 1 == 1
    })
}

// Independent clock reference for the bit-by-bit mask. The mask follows
// the circular mean of the measured crossings, including propagation delay.
fn crossing_phase(rows: &[[f64; 2]], threshold: f64) -> f64 {
    use std::f64::consts::TAU;
    let (mut sin, mut cos) = (0., 0.);
    for pair in rows.windows(2) {
        let [a, x] = pair[0];
        let [b, y] = pair[1];
        if (x < threshold) != (y < threshold) {
            let t = a + (b - a) * (threshold - x) / (y - x);
            let angle = TAU * t / UI;
            sin += angle.sin();
            cos += angle.cos();
        }
    }
    sin.atan2(cos).rem_euclid(TAU) * UI / TAU
}

fn qualify(driver: &str, termination: &str) {
    let symbols = prbs().collect::<Vec<_>>();
    let mut pwl = vec![(0., 0.)];
    for (i, &bit) in symbols.iter().enumerate() {
        let t = i as f64 * UI;
        let v = if bit { 1.2 } else { 0. };
        let old = pwl.last().unwrap().1;
        if v != old {
            pwl.push((t, old));
            pwl.push((t + 4e-12, v));
        }
    }
    let deck=parse_spice_str(&format!("PRBS15 nonlinear inverter\nVdd vdd 0 1.2\nRsrc tx out 30\nCload out 0 60f\n{termination}\n{driver}"),None).unwrap();
    // Only the built-in MOS1 or the configured local PSP103 descriptor.
    let mut builder = unsafe { deck.circuit_builder() }.unwrap();
    let input = builder.node("in");
    let out = builder.node("out");
    builder.voltage(input, GROUND, Source::Pwl(pwl));
    let mut sim = Simulator::new(
        builder.build().unwrap(),
        Config {
            adaptive: false,
            initial_step: 1e-12,
            max_step: 2e-12,
            ..Default::default()
        },
        vec![],
        true,
    )
    .unwrap();
    let dir = test_dir::create("conditional driver");
    let file = dir.join("out.zwf");
    let mut w = Writer::new(
        File::create(&file).unwrap(),
        &["time_s".into(), "out".into()],
    )
    .unwrap();
    let stop = symbols.len() as f64 * UI;
    let mut rows = vec![];
    loop {
        let row = [sim.time, sim.voltage(out)];
        rows.push(row);
        w.row(&row).unwrap();
        if sim.time >= stop {
            break;
        }
        sim.step(stop).unwrap();
    }
    w.finish().unwrap();
    let result = report(&file, &["--threshold", "0.6"]);
    assert!(result["symbols"].number() >= 1e4);
    let eye = &result["eyes"].array()[0];
    // Independent bit-by-bit mask sweep, using transmitted bits rather
    // than recovering labels from the measured center.
    let mut centers = [vec![], vec![]];
    let mut counts = [[0_usize; 2]; 129];
    let mut totals = [0_usize; 2];
    let offset = crossing_phase(&rows, 0.6);
    let mut k = 0;
    for (i, &bit) in symbols.iter().enumerate().take(symbols.len() - 1).skip(3) {
        let level = usize::from(!bit);
        totals[level] += 1;
        for (phase, count) in counts.iter_mut().enumerate() {
            let t = (i as f64 + phase as f64 / 128.) * UI + offset;
            while rows[k + 1][0] < t {
                k += 1;
            }
            let [a, x] = rows[k];
            let [b, y] = rows[k + 1];
            let v = x + (y - x) * (t - a) / (b - a);
            if phase == 64 {
                centers[level].push(v);
            }
            count[level] += usize::from((v > 0.6) == bit);
        }
    }
    for rail in &mut centers {
        rail.sort_by(f64::total_cmp);
    }
    let height = |p: f64| {
        centers[1][(p * totals[1] as f64) as usize]
            - centers[0][totals[0] - 1 - (p * totals[0] as f64) as usize]
    };
    let width = |p: f64| {
        counts
            .iter()
            .filter(|c| (0..2).all(|i| c[i] as f64 <= p * totals[i] as f64))
            .count()
            .min(128) as f64
            * UI
            / 128.
    };
    for (name, expected, bound) in [
        ("height", height(0.001), height(0.)),
        ("width", width(0.001), width(0.)),
    ] {
        let est = eye[&*format!("eye_{name}")].number();
        let peak = eye[&*format!("peak_distortion_{name}")].number();
        assert!(
            expected > 0. && (est / expected - 1.).abs() <= 0.03,
            "{name} {est} vs {expected}"
        );
        assert!(peak <= bound + 1e-12 * expected, "{name} {peak} vs {bound}");
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn nonlinear_mos_serdes_and_sstl() {
    for load in ["Rload out 0 500", "Vtt vtt 0 0.6\nRload out vtt 50"] {
        qualify(".model n nmos(level=1 vto=0.36 kp=200u lambda=0.03)\n.model p pmos(level=1 vto=-0.4 kp=90u lambda=0.04)\nMn tx in 0 0 n w=60u l=0.18u\nMp tx in vdd vdd p w=100u l=0.18u",load);
    }
}

#[test]
fn optional_psp103() {
    let root = osdi_dir::osdi_dir();
    let input = root.join("oracle/decks/psp103_inv_tran_0p5ps.sp");
    let lib = root.join("osdi/psp103.osdi");
    if !input.is_file() || !lib.is_file() {
        eprintln!("external PSP103 bundle unavailable");
        return;
    }
    let base = archived_deck::read_deck(&input);
    let mut driver = base
        .lines()
        .find(|s| s.starts_with(".include"))
        .unwrap()
        .to_string();
    for line in base
        .lines()
        .filter(|s| s.starts_with("Nmp ") || s.starts_with("Nmn "))
    {
        driver.push('\n');
        driver.push_str(
            &line
                .replace(" out ", " tx ")
                .replace("mult=1.000000000000000e+00", "mult=32"),
        );
    }
    driver.push_str(&format!("\n.control\npre_osdi {}\n.endc", lib.display()));
    for load in ["Rload out 0 500", "Vtt vtt 0 0.6\nRload out vtt 50"] {
        qualify(&driver, load);
    }
}

#[test]
fn ideal_nrz_width_is_independent_of_transition_history() {
    let dir = test_dir::create("centered NRZ edges");
    let file = dir.join("out.zwf");
    for bits in [
        (0..256).map(|i| i % 2 == 1).collect::<Vec<_>>(),
        prbs().take(256).collect(),
        prbs().take(1000).collect(),
    ] {
        let mut w = Writer::new(
            File::create(&file).unwrap(),
            &["time_s".into(), "out".into()],
        )
        .unwrap();
        w.row(&[0., f64::from(bits[0])]).unwrap();
        for (i, pair) in bits.windows(2).enumerate() {
            if pair[0] != pair[1] {
                let t = (i + 1) as f64;
                w.row(&[(t - 0.3) * UI, f64::from(pair[0])]).unwrap();
                w.row(&[(t + 0.3) * UI, f64::from(pair[1])]).unwrap();
            }
        }
        w.row(&[bits.len() as f64 * UI, f64::from(*bits.last().unwrap())])
            .unwrap();
        w.finish().unwrap();
        let result = report(&file, &["--threshold", "0.5"]);
        let eye = &result["eyes"].array()[0];
        // Linear edges cross only at the boundary, leaving 127 open phases.
        assert!((eye["eye_width"].number() / UI - 127. / 128.).abs() < 1e-12);
        assert_eq!(eye["eye_height"].number(), 1.);
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn pam4_spacing_uses_settled_rails_despite_overshoot() {
    let dir = test_dir::create("pam4-ringing");
    let file = dir.join("out.zwf");
    let mut w = Writer::new(
        File::create(&file).unwrap(),
        &["time_s".into(), "out".into()],
    )
    .unwrap();
    let mut old = 0.5;
    for i in 0..256 {
        let level = [-1.5, 1.5, -1.5, 0.5, -0.5, 0.5][i % 6];
        let peak = level + 0.2 * (level - old);
        for (phase, value) in [(0., old), (0.2, peak), (0.35, level)] {
            w.row(&[(i as f64 + phase) * UI, value]).unwrap();
        }
        old = level;
    }
    w.finish().unwrap();
    for offset in [0., 0.1] {
        let mut flags = vec!["--modulation", "pam4"];
        if offset != 0. {
            flags.extend(["--threshold", "0.1"]);
        }
        let result = report(&file, &flags);
        let eyes = result["eyes"].array();
        assert_eq!(eyes.len(), 3);
        for (eye, mid) in eyes.iter().zip([-1., 0., 1.]) {
            assert!(
                (eye["threshold"].number() - (mid + offset)).abs() < 1e-12,
                "{eye:?}"
            );
            assert!(eye["eye_width"].number() > 0.8 * UI, "{eye:?}");
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn pam4_jitter() {
    let dir = test_dir::create("pam4");
    let file = dir.join("out.zwf");
    let mut w = Writer::new(
        File::create(&file).unwrap(),
        &["time_s".into(), "out".into()],
    )
    .unwrap();
    let mut old = 0.;
    let mut bits = prbs();
    for i in 0..4000 {
        let level = f64::from(bits.next().unwrap()) + 2. * f64::from(bits.next().unwrap());
        w.row(&[i as f64 * UI, old]).unwrap();
        w.row(&[(i as f64 + 0.12) * UI, level]).unwrap();
        old = level;
    }
    w.finish().unwrap();
    let clean = report(&file, &["--modulation", "pam4"]);
    let noisy = report(&file, &["--modulation", "pam4", "--rj", "1p", "--dj", "2p"]);
    assert_eq!(noisy["eyes"].array().len(), 3);
    for (a, b) in clean["eyes"].array().iter().zip(noisy["eyes"].array()) {
        assert!(a["eye_width"].number() > b["eye_width"].number());
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn pam4_bit_by_bit_agreement() {
    const BER: f64 = 1e-3;
    let dir = test_dir::create("pam4-agreement");
    let file = dir.join("out.zwf");
    let mut w = Writer::new(
        File::create(&file).unwrap(),
        &["time_s".into(), "out".into()],
    )
    .unwrap();
    // Two PRBS15 bits per symbol. A three-tap channel leaves a distinct
    // center voltage for each of the 64 transmitted triples.
    let bits: Vec<_> = prbs().collect();
    let symbols: Vec<_> = bits
        .as_chunks::<2>()
        .0
        .iter()
        .map(|p| usize::from(p[0]) + 2 * usize::from(p[1]))
        .collect();
    let mut centers: [Vec<f64>; 4] = Default::default();
    let mut errors = [[[0_usize; 2]; 129]; 3];
    let mut rows = vec![];
    let mut old = 0.;
    for (i, &digit) in symbols.iter().enumerate() {
        let v = 0.93 * digit as f64
            + 0.05 * symbols[i.saturating_sub(1)] as f64
            + 0.02 * symbols[i.saturating_sub(2)] as f64;
        rows.push([i as f64 * UI, old]);
        rows.push([(i as f64 + 0.23) * UI, v]);
        old = v;
    }
    rows.push([symbols.len() as f64 * UI, old]);
    for row in &rows {
        w.row(row).unwrap();
    }
    w.finish().unwrap();
    let result = report(&file, &["--modulation", "pam4", "--threshold", "1.5"]);
    let offset = crossing_phase(&rows, 1.5) / UI;
    for (i, &digit) in symbols.iter().enumerate().take(symbols.len() - 1).skip(3) {
        let old = rows[2 * i][1];
        let v = rows[2 * i + 1][1];
        let next = rows[2 * i + 3][1];
        centers[digit].push(v);
        for (l, eye) in errors.iter_mut().enumerate() {
            if digit == l || digit == l + 1 {
                for (phase, count) in eye.iter_mut().enumerate() {
                    let t = phase as f64 / 128. + offset;
                    let x = if t < 1. {
                        old + (v - old) * (t / 0.23).min(1.)
                    } else {
                        v + (next - v) * ((t - 1.) / 0.23).min(1.)
                    };
                    count[digit - l] += usize::from((x > l as f64 + 0.5) != (digit > l));
                }
            }
        }
    }
    for rail in &mut centers {
        rail.sort_by(f64::total_cmp);
    }
    assert_eq!(result["eyes"].array().len(), 3);
    for (l, eye) in result["eyes"].array().iter().enumerate() {
        let tail = |i: usize| (BER * centers[i].len() as f64) as usize;
        let height = centers[l + 1][tail(l + 1)] - centers[l][centers[l].len() - 1 - tail(l)];
        let width = errors[l]
            .iter()
            .filter(|c| c[0] <= tail(l) && c[1] <= tail(l + 1))
            .count() as f64
            * UI
            / 128.;
        for (key, expected) in [("eye_height", height), ("eye_width", width)] {
            let got = eye[key].number();
            assert!(
                (got / expected - 1.).abs() <= 0.03,
                "eye {l} {key}: {got} vs {expected}"
            );
        }
    }
    fs::remove_dir_all(dir).unwrap();
}
