//! Run the public Norton examples twice, each time with fresh output files.
use std::{env, fs, io::Cursor, path::Path, process::Command};
use zams_cli::xwf2::Reader;

#[path = "../support/test_dir.rs"]
mod test_dir;

struct Recording {
    wave: Vec<u8>,
    events: Vec<u8>,
    fst: Vec<u8>,
    stdout: String,
}

fn run(top: &str) -> Recording {
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cosim-norton")
        .join(top);
    let dir = test_dir::create(top);
    for file in ["plant.sp", "ctrl.sv", "map.json"] {
        fs::copy(source.join(file), dir.join(file)).unwrap();
    }
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(&dir).args([
        "cosim",
        "plant.sp",
        "ctrl.sv",
        "--top",
        top,
        "--connect",
        "map.json",
        "--wave-grid",
        "uniform",
        "--fst-out",
        "cosim.fst",
    ]);
    // Honor an explicitly installed Xezim. Otherwise let the CLI discover
    // a compatible Xezim or the iverilog/vvp pair.
    if let Some(bin) = env::var_os("XEZIM_BIN").filter(|p| !p.is_empty()) {
        cmd.args(["--digital-backend", "xezim", "--digital-bin"])
            .arg(bin);
    }
    let output = cmd.output().unwrap();
    let stdout = String::from_utf8(output.stdout).unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    // An SV $error can print a diagnostic without failing the process.
    assert!(
        output.status.success()
            && !stdout.to_ascii_lowercase().contains("error:")
            && !stderr.to_ascii_lowercase().contains("error:"),
        "{top}: {}\n{stdout}\n{stderr}",
        output.status
    );
    let recording = Recording {
        wave: fs::read(dir.join("cosim.xwf2")).unwrap(),
        events: fs::read(dir.join("cosim.events")).unwrap(),
        fst: fs::read(dir.join("cosim.fst")).unwrap(),
        stdout,
    };
    fs::remove_dir_all(dir).unwrap();
    recording
}

type Wave = Reader<Cursor<Vec<u8>>>;

fn repeat(top: &str) -> (Wave, String) {
    let first = run(top);
    let second = run(top);
    // The solver hash includes steps between the uniform sample times.
    let [a, b] = [&first, &second].map(|run| {
        run.stdout
            .lines()
            .find_map(|line| line.strip_prefix("committed_trajectory_hash="))
            .expect("missing trajectory hash")
    });
    assert_eq!(a, b, "{top}: solver trajectory changed");
    // Identical lossless XWF2 bytes cover every timestamp and signal at 0 ULP.
    assert!(first.wave == second.wave, "{top}: XWF2 changed");
    assert!(
        !first.events.is_empty() && first.events == second.events,
        "{top}: events changed"
    );
    assert!(first.fst == second.fst, "{top}: FST changed");
    // FST header block, stop tick, value-change section count and timescale.
    let fst = &first.fst;
    assert!(fst.len() > 330 && fst[0] == 0);
    let word = |at| u64::from_be_bytes(fst[at..at + 8].try_into().unwrap());
    assert_eq!(word(17), 50_000);
    assert!(word(65) > 0);
    assert_eq!(fst[73] as i8, -15);

    let mut wave = Reader::open(Cursor::new(first.wave)).unwrap();
    assert_eq!(wave.rows(), 51);
    for (ps, t) in column(&mut wave, "time_s").into_iter().enumerate() {
        assert!(
            (t * 1e12 - ps as f64).abs() < 1e-9,
            "{top}: row {ps} at {t} s"
        );
    }
    (wave, first.stdout)
}

fn column(wave: &mut Wave, label: &str) -> Vec<f64> {
    let index = wave
        .labels()
        .iter()
        .position(|s| s == label)
        .unwrap_or_else(|| panic!("missing {label}"));
    wave.samples(index, 0..wave.rows()).unwrap()
}

#[test]
fn rc_inverter_charges_and_discharges() {
    let (mut wave, _) = repeat("rc_inverter");
    let drive = column(&mut wave, "d(drive)");
    let high = column(&mut wave, "d(high)");
    let vin = column(&mut wave, "v(vin)");
    let out = column(&mut wave, "v(out)");
    // Logic value 3 is Z. The released input rises all the way to VDD.
    for ps in [8, 49] {
        assert_eq!((drive[ps], high[ps]), (3., 1.));
        assert!((vin[ps] - 1.).abs() < 1e-9);
        assert!((out[ps] - 1. / 11.).abs() < 1e-5);
    }
    assert_eq!((drive[15], high[15]), (0., 0.));
    assert!(vin[15] < 0.05);
    assert!((0.55..0.65).contains(&out[15]), "{out:?}");
    assert!(out[39] > 0.99 && out[42] < 0.25, "{out:?}");
}

#[test]
fn sar_adc_converts_ten_and_a_half_lsb_to_ten() {
    let (mut wave, stdout) = repeat("sar_adc");
    assert!(stdout.lines().any(|s| s == "SAR code 1010"), "{stdout}");
    let vin = column(&mut wave, "v(vin)");
    let dac = column(&mut wave, "v(dac)");
    let keep = column(&mut wave, "d(keep)");
    // Sample just before each decision, then check the retained code.
    for (ps, code) in [(9, 8), (19, 12), (29, 10), (39, 11), (49, 10)] {
        let target = f64::from(code) / 16.;
        assert!((dac[ps] - target).abs() < 0.001, "{ps} ps: {dac:?}");
        assert_eq!(vin[ps], 0.65625);
        assert_eq!(keep[ps], if vin[ps] > dac[ps] { 1. } else { 0. }, "{ps} ps");
    }
}
