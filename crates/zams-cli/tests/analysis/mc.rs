use super::{json, success};
use std::{fs, path::PathBuf, process::Command};

struct Deck(PathBuf);

impl Deck {
    fn new() -> Self {
        let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!(
            "{}-{}",
            std::thread::current().name().unwrap(),
            std::process::id()
        ));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }

    fn write(&self, text: &str) {
        fs::write(self.0.join("dut.sp"), text).unwrap();
    }

    fn run(&self, command: &str, args: &[&str]) -> String {
        success(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&self.0)
                .args([command, "--netlist", "dut.sp"])
                .args(args)
                .output()
                .unwrap(),
        )
    }

    fn mc(&self, analysis: &str, args: &[&str]) -> String {
        let run = |threads| {
            self.run(
                "mc",
                &[
                    &["--analysis", analysis, "--runs", "8", "--threads", threads][..],
                    args,
                ]
                .concat(),
            )
        };
        let serial = run("1");
        assert_eq!(serial, run("20"));
        serial
    }
}

impl Drop for Deck {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn probe_and_measurement_cannot_share_an_mc_column() {
    let d = Deck::new();
    d.write("collision\nV1 out 0 1\n.tran 1n 10n\n.meas tran v(out) avg v(out)\n.end");
    for format in ["csv", "json"] {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args([
                "mc",
                "--netlist",
                "dut.sp",
                "--analysis",
                "tran",
                "--runs",
                "1",
                "--probe",
                "V(OUT)",
                "--format",
                format,
            ])
            .output()
            .unwrap();
        assert!(
            !output.status.success() && output.stdout.is_empty(),
            "{output:?}"
        );
        let err = String::from_utf8(output.stderr).unwrap();
        assert!(err.contains("duplicate") && err.contains("v(out)"), "{err}");
    }
}

#[test]
fn stepped_rc_frozen_replay() {
    let d = Deck::new();
    let body = |r, c, step| {
        format!(
            "random RC
.param r={r} cap={c}
{step}
Vin in 0 PWL(0 0 1p 1)
R1 in out {{r}}
C1 out 0 {{cap}}
Vdraw draw 0 {{r}}
.tran 2n 4u 0 1n
.meas tran half when v(out)=0.5 rise=1
.end"
        )
    };
    d.write(&body(
        "agauss(1000,50,1)",
        "1n",
        ".step param cap list 0.5n 1n",
    ));
    let csv = d.mc("tran", &["--probe", "v(draw)"]);
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("cap,run,status,v(draw),half"));
    let ngspice = zams_cli::env_compat::osdi_dir(None)
        .unwrap()
        .join("local/bin/ngspice");
    let live = zams_cli::env_compat::OSDI_DIR.get().is_some() || ngspice.exists();
    if live {
        assert!(
            success(Command::new(&ngspice).arg("--version").output().unwrap())
                .contains("ngspice-47")
        );
    }
    let mut max_analytic = 0_f64;
    let mut max_ng = 0_f64;
    let mut draws = Vec::new();
    for (i, row) in lines.enumerate() {
        let f: Vec<_> = row.split(',').collect();
        assert_eq!(f[0].parse::<f64>().unwrap(), [0.5e-9, 1e-9][i / 8]);
        assert_eq!(f[1], (i % 8).to_string());
        assert_eq!(f[2], "ok");
        let r: f64 = f[3].parse().unwrap();
        let c: f64 = f[0].parse().unwrap();
        let time: f64 = f[4].parse().unwrap();
        let expected = r * c * std::f64::consts::LN_2;
        assert!((time / expected - 1.).abs() < 1e-4, "{row}");
        d.write(&body(f[3], f[0], ""));
        let sim = json::parse(&d.run("sim", &["--json-out", "-"]));
        assert_eq!(
            time.to_bits(),
            sim["measurements"]["half"].number().to_bits()
        );
        max_analytic = max_analytic.max((time / expected - 1.).abs());
        if live {
            let stdout = success(
                Command::new(&ngspice)
                    .current_dir(&d.0)
                    .args(["-b", "dut.sp"])
                    .output()
                    .unwrap(),
            );
            let ng = stdout
                .lines()
                .find_map(|line| {
                    let (name, value) = line.split_once('=')?;
                    (name.trim() == "half").then(|| {
                        value
                            .split_whitespace()
                            .next()
                            .unwrap()
                            .parse::<f64>()
                            .unwrap()
                    })
                })
                .unwrap();
            let error = (time / ng - 1.).abs();
            assert!(error <= 0.01, "{row} vs ngspice {ng}");
            max_ng = max_ng.max(error);
        }
        draws.push(r);
    }
    assert_eq!(draws.len(), 16);
    eprintln!("16 frozen RC replays, sim 0 ULP, max analytic relative error {max_analytic:.3e}");
    if live {
        eprintln!("max RC ngspice relative error {max_ng:.3e}");
    }
    assert!(draws[..8].windows(2).any(|rs| rs[0] != rs[1]));
}

#[test]
fn failed_trials_keep_sampled_step_coordinates() {
    let d = Deck::new();
    let deck = "stepped rail
.param rail=agauss(1,0.1,1)
.step param vdd list {rail} {rail+0.1}
V1 out 0 {vdd}
R1 out 0 {sqrt(rail-0.98)}
.tran 1n 5n
.end";
    let args = ["--probe", "v(out)"];
    d.write(&deck.replace("{sqrt(rail-0.98)}", "1k"));
    let reference = d.mc("tran", &args);
    d.write(deck);
    let actual = d.mc("tran", &args);
    assert!(actual.contains(",failed,") && actual.contains(",ok,"));
    fn coordinates(csv: &str) -> Vec<Vec<&str>> {
        csv.lines()
            .skip(1)
            .map(|row| row.split(',').take(2).collect())
            .collect()
    }
    assert_eq!(coordinates(&actual), coordinates(&reference));
}

#[test]
fn zero_duration_average_keeps_other_trial_measurements() {
    let d = Deck::new();
    d.write(
        "end of transient
Vin in 0 1
R1 in 0 1k
.tran 1n 10n
.meas tran endavg avg v(in) from=10n
.meas tran peak max v(in)
.end",
    );
    let json = d.mc("tran", &["--format", "json"]);
    assert_eq!(json.matches("\"unresolved\",null,1]").count(), 8, "{json}");
}

#[test]
fn initial_condition_draws_are_independent_and_replay_by_node() {
    let d = Deck::new();
    let simulate = |cards| {
        d.write(&format!(
            "independent initial voltages
Ra a 0 1k
Rb b 0 1k
Ca a 0 1n
Cb b 0 1n
{cards}
.tran 1n 2n
.meas tran va find v(a) at=0
.meas tran vb find v(b) at=0
.end"
        ));
        d.mc("tran", &[])
    };
    let a = "V(a)={agauss(1,0.1,1)}";
    let b = "V(b)={agauss(1,0.1,1)}";
    let csv = simulate(format!(".ic {a}\n.ic {b}"));
    assert_eq!(csv, simulate(format!(".ic {b} {a}")));
    assert_eq!(
        csv,
        simulate(".ic v (A) = {agauss(1,0.1,1)} v(b) {agauss(1,0.1,1)}".into())
    );
    assert_eq!(csv.lines().count(), 9);
    for row in csv.lines().skip(1) {
        let fields: Vec<_> = row.split(',').collect();
        assert_eq!(fields[1], "ok");
        assert_ne!(fields[2], fields[3]);
    }
}

#[test]
fn unresolved_and_failed_trials_keep_their_places() {
    let d = Deck::new();
    d.write(
        "three outcomes
Vdraw draw 0 1
Vin in 0 PWL(0 0 1u 1)
Bproduct scaled 0 V=v(in)*v(draw)
Rcheck draw draw r='1k*(v(draw)-0.25)'
.meas tran hit when v(in)=0.5 rise=1
.meas tran selected when v(scaled)=1 rise=1
.tran 10n 1u
.end",
    );
    let args = [
        "--source", "Vdraw", "--mean", "0.5", "--sigma", "1", "--seed", "123",
    ];
    let csv = d.mc("tran", &args);
    assert_eq!(
        csv.lines().next().unwrap(),
        "run,source_value,status,hit,selected"
    );
    let mut counts = [0; 3];
    for (i, row) in csv.lines().skip(1).enumerate() {
        let f: Vec<_> = row.split(',').collect();
        assert_eq!(f[0], i.to_string());
        let draw: f64 = f[1].parse().unwrap();
        if draw <= 0.25 {
            assert_eq!(&f[2..], ["failed", "", ""]);
            counts[2] += 1;
        } else {
            assert!((f[3].parse::<f64>().unwrap() - 0.5e-6).abs() < 1e-16);
            if draw < 1. {
                assert_eq!((f[2], f[4]), ("unresolved", ""));
                counts[1] += 1;
            } else {
                assert_eq!(f[2], "ok");
                assert!((f[4].parse::<f64>().unwrap() - 1e-6 / draw).abs() < 1e-14);
                counts[0] += 1;
            }
        }
    }
    assert_eq!(counts.iter().sum::<usize>(), 8);
    assert!(counts.iter().all(|v| *v > 0), "{csv}");
    let json = d.mc("tran", &[&args[..], &["--format", "json"]].concat());
    assert!(json.contains("\"failed\",null,null") && json.contains("\"unresolved\","));

    d.write("inconsistent ideal sources\nVa out 0 0\nVb out 0 1\n.tran 1n 10n\n.end");
    let singular = d.mc("tran", &["--probe", "v(out)"]);
    assert_eq!(singular.lines().count(), 9);
    for (i, row) in singular.lines().skip(1).enumerate() {
        assert_eq!(row, format!("{i},failed,"));
    }
}

#[test]
fn dc_and_ac_reduce_sweeps_across_batch_boundaries() {
    let d = Deck::new();
    d.write(
        "RC response
Vin in 0 DC 1 AC 1
R1 in out 1k
C1 out 0 1u
.dc Vin 1 -1 -0.01
.ac lin 65 0 1000
.meas dc zero when v(out)=0 fall=1
.meas ac mid find vm(out) at=500
.end",
    );
    for (analysis, expected, measured) in [
        ("dc", -1., 0.),
        (
            "ac",
            1. / 1_f64.hypot(std::f64::consts::TAU),
            1. / 1_f64.hypot(std::f64::consts::PI),
        ),
    ] {
        let csv = d.mc(analysis, &["--probe", "v(out)"]);
        let rows: Vec<_> = csv.lines().skip(1).collect();
        assert_eq!(rows.len(), 8);
        for row in rows {
            let f: Vec<_> = row.split(',').collect();
            assert_eq!(f[1], "ok");
            assert!((f[2].parse::<f64>().unwrap() - expected).abs() < 1e-12);
            assert!((f[3].parse::<f64>().unwrap() - measured).abs() < 1e-12);
        }
    }
}

#[test]
fn ac_db_at_a_transmission_zero_only_fails_if_selected() {
    let d = Deck::new();
    for frequency in [0, 500] {
        d.write(&format!(
            "high-pass RC
Vin in 0 AC 1
C1 in out 1u
R1 out 0 1k
.ac lin 65 0 1000
.meas ac db find vdb(out) at={frequency}
.end"
        ));
        let csv = d.mc("ac", &[]);
        assert_eq!(csv.lines().count(), 9);
        for (i, row) in csv.lines().skip(1).enumerate() {
            if frequency == 0 {
                assert_eq!(row, format!("{i},failed,"));
            } else {
                let db: f64 = row
                    .strip_prefix(&format!("{i},ok,"))
                    .unwrap()
                    .parse()
                    .unwrap();
                let omega_rc = std::f64::consts::PI;
                let expected = 20. * (omega_rc / omega_rc.hypot(1.)).log10();
                assert!((db - expected).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn stb_reduces_first_crossing_and_preserves_missing_margin() {
    let d = Deck::new();
    let deck = "buffered feedback pole
Rp p 0 1k
Rn n 0 1k
E1 a 0 n 0 1
R1 a b 1k
C1 b 0 1u
Gforward p 0 b 0 8m
Vprobe p n 0
.stb Vprobe dec 100 1 100k
.end";
    d.write(deck);
    let csv = d.mc("stb", &[]);
    let reference = d.run("stb", &["--threads", "1"]);
    let expected = reference
        .lines()
        .skip(1)
        .map(|row| row.split(',').nth(6).unwrap())
        .find(|pm| !pm.is_empty())
        .unwrap();
    assert_eq!(csv.lines().next(), Some("run,status,phase_margin_deg"));
    assert_eq!(csv.lines().count(), 9);
    for (i, row) in csv.lines().skip(1).enumerate() {
        assert_eq!(row, format!("{i},ok,{expected}"));
    }
    let gm = d.mc("stb", &["--probe", "gain_margin_db"]);
    for (i, row) in gm.lines().skip(1).enumerate() {
        assert_eq!(row, format!("{i},unresolved,"));
    }
}

#[test]
fn noisy_rc_replays_frozen_trials_and_fourier_spectra() {
    let d = Deck::new();
    let deck = |r| {
        format!("thermal RC\n.param r={r}\nR1 out 0 {{r}}\nC1 out 0 1p\nVdraw draw 0 {{r}}\n.tran 0.25n 8n\n.trannoise fmax=500meg seed=57 scale=2\n.meas tran power rms v(out)\n.four 125meg v(out)\n.end")
    };
    d.write(&deck("agauss(1000,20,1)"));
    let csv = d.mc("tran", &["--probe", "v(draw),v(out)"]);
    for row in csv.lines().skip(1) {
        let fields: Vec<_> = row.split(',').collect();
        assert_eq!(fields[1], "ok");
        d.write(&deck(fields[2]));
        let report = json::parse(&d.run("sim", &["--json-out", "-"]));
        let rms = report["measurements"]["power"].number();
        assert!(rms > 0.);
        assert_eq!(rms, fields[4].parse::<f64>().unwrap());
        let trace = d.run("sim", &["--probe", "v(out)"]);
        let last: f64 = trace
            .lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse()
            .unwrap();
        assert_eq!(last, fields[3].parse::<f64>().unwrap());
        if fields[0] == "0" {
            let expected = report["four"].array()[0]["harmonics"].array()[1]["amplitude"].number();
            for (cmd, tolerance) in [("four", 1e-14), ("fft", 1e-3)] {
                let table = json::parse(&d.run(cmd, &["--format", "json"]));
                let amplitude = table["rows"].array()[1].at(4);
                assert!(
                    (amplitude / expected - 1.).abs() < tolerance,
                    "{cmd} {amplitude} vs {expected}"
                );
            }
        }
    }
}

#[test]
fn clamped_current_find_rms_and_crossing_follow_held_cells() {
    let d = Deck::new();
    let base =
        "clamped current\nVs out 0 0\nR1 out 0 1k\n.tran 0.25n 4n\n.trannoise fmax=500meg seed=93";
    d.write(base);
    let trace = d.run("sim", &["--probe", "i(vs)"]);
    let cells: Vec<f64> = trace
        .lines()
        .skip(1)
        .step_by(4)
        .map(|row| row.split_once(',').unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(cells.len(), 4);
    assert_ne!(cells[0], cells[1]);
    let level = (cells[0] + cells[1]) / 2.;
    d.write(&format!("{base}\n.meas tran inside find i(vs) at=1.000000001n\n.meas tran boundary find i(vs) at=1n\n.meas tran rmsval rms i(vs)\n.meas tran hit when i(vs)={level:e} td=0.9n\n.end"));
    let report = json::parse(&d.run("sim", &["--json-out", "-"]));
    let m = &report["measurements"];
    assert_eq!(m["inside"].number(), cells[1]);
    assert_eq!(m["boundary"].number(), cells[0]);
    assert_eq!(m["hit"].number(), 1e-9);
    let rms = (cells.iter().map(|i| i * i).sum::<f64>() / 4.).sqrt();
    assert!((m["rmsval"].number() / rms - 1.).abs() < 1e-14);
}

#[test]
fn dc_axis_cannot_also_be_the_sampled_source() {
    let out = super::run(
        "mc",
        "divider.sp",
        "v(out)",
        &[
            "--analysis",
            "dc",
            "--source",
            "VBIAS",
            "--mean",
            "2",
            "--sigma",
            "1",
            "--runs",
            "2",
        ],
    );
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains(".dc sweep axis"));
}

#[test]
fn streamed_json_rows_remain_ordered_across_worker_buffers() {
    let d = Deck::new();
    d.write("linear\nV1 out 0 2\nR1 out 0 1k\n.end");
    let output = d.run(
        "mc",
        &[
            "--analysis",
            "dc",
            "--probe",
            "v(out)",
            "--runs",
            "3000",
            "--threads",
            "2",
            "--format",
            "json",
        ],
    );
    let json = json::parse(&output);
    let rows = json["rows"].array();
    assert_eq!(rows.len(), 3000);
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.at(0), i as f64);
        assert_eq!(row.array()[1].string(), "ok");
        assert_eq!(row.at(2), 2.);
    }
}

#[test]
fn invalid_initial_parameter_draw_keeps_later_trials_and_indices() {
    let d = Deck::new();
    let deck = "sampled source
.param offset=agauss(0.5,0.2,1)
Vdie die 0 {offset}
.end";
    let args = ["--param-seed", "2", "--probe", "v(die)"];
    d.write(deck);
    let draws = d.mc("dc", &args);
    // With the lower limit the mean is invalid as well. Run 2 is
    // the first usable deck and must still appear in its original slot.
    for limit in [0.6, 0.45] {
        d.write(&deck.replace("{offset}", &format!("{{sqrt({limit}-offset)}}")));
        let result = d.mc("dc", &args);
        assert_eq!(result.lines().count(), 9);
        assert_eq!(result.lines().nth(1), Some("0,failed,"));
        assert!(result.lines().nth(3).unwrap().starts_with("2,ok,"));
        for (i, (raw, row)) in draws.lines().zip(result.lines()).skip(1).enumerate() {
            let offset: f64 = raw.rsplit(',').next().unwrap().parse().unwrap();
            if offset > limit {
                assert_eq!(row, format!("{i},failed,"));
            } else {
                assert_eq!(row, format!("{i},ok,{}", (limit - offset).sqrt()));
            }
        }
    }
}

#[test]
fn scalar_dc_uses_the_same_last_point_as_dc() {
    let d = Deck::new();
    for (start, stop, step, expected) in [
        ("1.1", "1.2", "0.05", "1.2"),
        ("1.2", "1.1", "-0.05", "1.1"),
        (
            "1000000000000.1",
            "1000000000000.2",
            "0.05",
            "1000000000000.2",
        ),
        ("1.1", "1.19", "0.05", "1.1500000000000001"),
    ] {
        d.write(&format!("sweep\nVin in 0 0\n.dc Vin {start} {stop} {step}"));
        let dc = d.run("dc", &["--probe", "v(in)"]);
        assert_eq!(dc.lines().last().unwrap(), format!("{expected},{expected}"));
        let mc = d.mc("dc", &["--probe", "v(in)"]);
        assert_eq!(mc.lines().count(), 9);
        for (i, row) in mc.lines().skip(1).enumerate() {
            assert_eq!(row, format!("{i},ok,{expected}"));
        }
    }
}
