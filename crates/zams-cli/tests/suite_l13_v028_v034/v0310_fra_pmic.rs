use std::{fs, path::PathBuf, process::Command};
use zams_solve::{linear::Backend, Complex64 as Z, XfSource};

const LOOP: &str = "Bilateral two-port
Rp p 0 1k
Rn n 0 2k
Cp p 0 10n
Ccross p n 2n
Gforward p 0 n 0 5m
Greverse n 0 p 0 0.8m
Vprobe p n 0
Eret localret 0 p 0 0.25
Edrv localdrv 0 n 0 0.5
.stb Vprobe lin 3 1k 100k
.end";
const FEEDBACK: &str = include_str!("../../../../scripts/pmic/feedback.sp");
const POWER: &str = "power product
Vin in 0 PWL(0 0 1u 1)
Vtap in x 0
R1 x 0 1
Vref ref 0 1
.tran 100n 1u
.end";
struct Bench(PathBuf);
impl Bench {
    fn new(name: &str) -> Self {
        let path = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("pmic-{name}-{}", std::process::id()));
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }
    fn put(&self, file: &str, text: &str) {
        fs::write(self.0.join(file), text).unwrap();
    }
    fn run(&self, args: &[&str], code: i32) -> String {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        let stdout = String::from_utf8(output.stdout).unwrap();
        assert_eq!(
            output.status.code(),
            Some(code),
            "{args:?} {stdout} {}",
            String::from_utf8_lossy(&output.stderr)
        );
        stdout
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn ratio(actual: Z, reference: Z, db: f64, deg: f64) {
    let r = actual / reference;
    assert!(
        (20. * r.abs().log10()).abs() < db && r.im.atan2(r.re).to_degrees().abs() < deg,
        "{actual:?} vs {reference:?}"
    );
}
fn row(line: &str) -> Vec<f64> {
    line.split(',').map(|v| v.parse().unwrap()).collect()
}

#[test]
fn loaded_four_terminal_fra_matches_xf_tian_and_directed_stb() {
    let b = Bench::new("loop");
    b.put("loop.sp", LOOP);
    let run = |n| {
        b.run(
            &[
                "stb",
                "--fra",
                "--netlist",
                "loop.sp",
                "--threads",
                n,
                "--ret-ref",
                "localret",
                "--drv-ref",
                "localdrv",
            ],
            0,
        )
    };
    let table = run("1");
    for n in ["2", "4", "8", "12", "20"] {
        assert_eq!(table, run(n));
    }
    let parsed = zams_solve::parse_spice_str(LOOP, None).unwrap();
    // SAFETY: local fixture contains only built-in controlled sources and RC stamps.
    let c = unsafe { parsed.build_circuit() }.unwrap();
    let grid = [1000., 50500., 100000.];
    let xf = |name, reference| {
        let pair = (
            c.probe_node(name).unwrap(),
            c.probe_node(reference).unwrap(),
        );
        c.xf_sweep(&grid, pair, &Backend::Auto).unwrap()
    };
    let (a, d) = (xf("p", "localret"), xf("n", "localdrv"));
    let k = a
        .sources
        .iter()
        .position(|v| matches!(v,XfSource::Voltage(s) if s.eq_ignore_ascii_case("vprobe")))
        .unwrap();
    let tian = c.stb_sweep(&grid, "vprobe", &Backend::Auto).unwrap();
    let directed = c
        .directed_stb_sweep(&grid, "vprobe", &Backend::Auto)
        .unwrap();
    assert_eq!(table.lines().count(), 4);
    for (i, line) in table.lines().skip(1).enumerate() {
        let r = row(line);
        ratio(
            Z::new(r[1], r[2]),
            a.points[i].gains[k] * -1. / d.points[i].gains[k],
            0.05,
            0.3,
        );
        ratio(Z::new(r[3], r[4]), tian[i].return_ratio, 0.05, 0.3);
        ratio(Z::new(r[5], r[6]), directed[i].return_ratio, 0.05, 0.3);
    }
}

#[test]
fn wide_lti_fra_resets_step_per_tone() {
    use std::time::{Duration, Instant};
    let b = Bench::new("wide");
    let deck = LOOP
        .replace("10n", "10p")
        .replace("2n", "2p")
        .replace("lin 3 1k 100k", "dec 1 1k 100meg");
    b.put("wide.sp", &deck);
    // Bound the regression itself: replaying 1 kHz at the 100 MHz step takes minutes.
    let start = Instant::now();
    let mut child = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args(["stb", "--fra", "--netlist", "wide.sp", "--threads", "1"])
        .stdout(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    while child.try_wait().unwrap().is_none() {
        if start.elapsed() >= Duration::from_secs(5) {
            child.kill().unwrap();
            child.wait().unwrap();
            panic!("1 kHz to 100 MHz FRA exceeded 5 s");
        }
        std::thread::sleep(Duration::from_millis(10));
    }
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success());
    let table = String::from_utf8(output.stdout).unwrap();
    assert_eq!(table.lines().count(), 7);
    for (i, line) in table.lines().skip(1).enumerate() {
        let r = row(line);
        let hz = 1e3 * 10_f64.powi(i as i32);
        assert!((r[0] / hz - 1.).abs() < 1e-12);
        // Exact two-port admittance, including the 2 pF bridge.
        let w = std::f64::consts::TAU * hz;
        let y11 = Z::new(1e-3, w * 12e-12);
        let y12 = Z::new(5e-3, -w * 2e-12);
        let y21 = Z::new(0.8e-3, -w * 2e-12);
        let y22 = Z::new(0.5e-3, w * 2e-12);
        ratio(Z::new(r[1], r[2]), (y12 + y22) / (y11 + y21), 0.05, 0.3);
        ratio(Z::new(r[3], r[4]), (y12 + y21) / (y11 + y22), 0.05, 0.3);
    }
}

#[test]
fn switched_fra_lands_on_aligned_dead_time_edges() {
    let b = Bench::new("dead-time");
    for h in ["2.5", "5", "10"] {
        b.put(
            "dead.sp",
            &format!(
                "Dead-time buck with regulated input
Vbias bias 0 12
Ereg in bias ctrl 0 -1
Vprobe out ctrl 0
Rctrl ctrl 0 1k
Vg g 0 pulse(0 1 90n 20n 20n 460n 1u)
Vh h 0 pulse(1 0 70n 20n 20n 500n 1u)
Shi in sw g 0 sm off
Slo sw 0 h 0 sm on
.model sm sw(ron=0.02 roff=1meg vt=0.5 vh=0)
D1 0 sw dm
.model dm d(is=1n rs=10m)
L1 sw out 10u
C1 out 0 1u
Rload out 0 2
.tran {h}n 100u
.end"
            ),
        );
        let table = b.run(
            &[
                "stb",
                "--fra",
                "--netlist",
                "dead.sp",
                "--period",
                "1u",
                "--probe",
                "Vprobe",
                "--start",
                "100k",
                "--fra-volts",
                "20m",
                "--fra-amps",
                "2m",
            ],
            0,
        );
        let r = row(table.lines().nth(1).unwrap());
        // ngspice-47, Gear at 0.25 ns, 100–120 us DFT with 10 mV and 1 mA injections.
        ratio(
            Z::new(r[1], r[2]),
            Z::new(-0.07490166, -0.08256649),
            0.5,
            3.,
        );
        ratio(
            Z::new(r[3], r[4]),
            Z::new(-0.07580328, -0.08155846),
            0.5,
            3.,
        );
    }
}

#[test]
fn ambiguous_switch_order_reports_dead_time_hint() {
    let b = Bench::new("tie");
    b.put(
        "tie.sp",
        "Order-dependent contacts with identical sensor filters
V1 input 0 pulse(0 1 100n 100n 100n 400n 1u)
R1 input a 1k
C1 a 0 50p
R2 input b 1k
C2 b 0 50p
V2 supply 0 1
S1 supply x a 0 m off
S2 x 0 b 0 m off
Rx x 0 1k
.model m sw(ron=1 roff=1meg vt=.5 vh=0)
.tran 13n 100u
.end",
    );
    let report = b.run(
        &[
            "pss",
            "--poincare",
            "--netlist",
            "tie.sp",
            "--period",
            "1u",
            "--probe",
            "v(x)",
            "--json",
        ],
        5,
    );
    assert!(report.contains(r#""hint":"Add dead time"#), "{report}");
}

#[test]
fn switched_fra_sweep_is_identical_across_workers() {
    let b = Bench::new("parallel");
    b.put("buck.sp", FEEDBACK);
    let sweep = |workers| {
        b.run(
            &[
                "stb",
                "--fra",
                "--netlist",
                "buck.sp",
                "--period",
                "1u",
                "--probe",
                "Vprobe",
                "--start",
                "100k",
                "--stop",
                "400k",
                "--points",
                "4",
                "--scale",
                "lin",
                "--fra-volts",
                "20m",
                "--threads",
                workers,
            ],
            0,
        )
    };
    let table = sweep("1");
    assert_eq!(table.lines().count(), 5);
    for workers in ["2", "4", "8", "12", "20"] {
        assert_eq!(table, sweep(workers));
    }
}

#[test]
fn switched_fra_coherent_window_and_alias_rejection() {
    let b = Bench::new("switch");
    b.put("buck.sp", FEEDBACK);
    // Qualified stepped sine, see scripts/pmic/oracle.py.
    for (f, re, im) in [
        ("10k", 0.10974018, -0.03563877),
        ("100k", -0.01867087, -0.01999532),
        ("400k", -0.00181605, -0.00037272),
        ("450k", -0.00144804, -0.00026042),
    ] {
        let s = b.run(
            &[
                "stb",
                "--fra",
                "--netlist",
                "buck.sp",
                "--period",
                "1u",
                "--probe",
                "Vprobe",
                "--start",
                f,
                "--fra-volts",
                "20m",
            ],
            0,
        );
        let r = row(s.lines().nth(1).unwrap());
        ratio(Z::new(r[1], r[2]), Z::new(re, im), 0.5, 3.);
    }
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args([
            "stb",
            "--fra",
            "--netlist",
            "buck.sp",
            "--period",
            "1u",
            "--probe",
            "Vprobe",
            "--start",
            "500k",
        ])
        .output()
        .unwrap();
    assert!(!output.status.success() && String::from_utf8_lossy(&output.stderr).contains("0.45"));
}

#[test]
fn half_amplitude_refuses_large_signal_gain() {
    let b = Bench::new("nonlinear");
    b.put(
        "d.sp",
        &LOOP.replace("Rp p", "D1 p 0 dtest\n.model dtest d(is=1p)\nRp p"),
    );
    let report = b.run(
        &[
            "stb",
            "--fra",
            "--netlist",
            "d.sp",
            "--start",
            "1k",
            "--fra-volts",
            "5",
            "--json",
        ],
        5,
    );
    assert!(report.contains("INCONCLUSIVE") && report.contains("fra_linearity"));
}

#[test]
fn switched_pac_selects_event_shooting_on_a_transient_mesh() {
    let b = Bench::new("pac");
    b.put("buck.sp", include_str!("../../../../scripts/pmic/buck.sp"));
    let args = [
        "pss",
        "--pac",
        "--netlist",
        "buck.sp",
        "--period",
        "1u",
        "--source",
        "Vctrl",
        "--probe",
        "v(out)",
        "--frequency",
        "100k",
    ];
    let automatic = b.run(&args, 0);
    assert!(automatic.contains("error_estimate"));
    let mut explicit = args.to_vec();
    explicit.push("--poincare");
    assert_eq!(automatic, b.run(&explicit, 0));
}

#[test]
fn pcm_slope_crosses_minus_one_with_typed_checks() {
    let b = Bench::new("pcm");
    for m in [0., 0.05, 0.099, 0.101, 0.2, 0.3] {
        b.put(
            "pcm.sp",
            &format!(
                "peak-current buck
Vin in 0 10
Vout out 0 pwl(0 0 1n 6)
Vsense mid aux 0
Hsen sense 0 Vsense 1
L1 aux out 10u
Vref ref 0 pwl(0 -1.6 1u -1.6 1.001u 8 1.002u {} 9u {} 10u -1.6) r=0
Shi in mid ref sense swm off
Slo mid 0 sense ref swm on
.model swm sw(ron=0.0001 roff=1e8 vt=0 vh=4)
.tran 40n 100u
.end",
                -1.6 + 5.998 * m,
                -1.6 - 2. * m
            ),
        );
        let report = b.run(
            &[
                "pss",
                "--poincare",
                "--power-breakdown",
                "--netlist",
                "pcm.sp",
                "--period",
                "10u",
                "--start",
                "10u",
                "--json",
            ],
            i32::from(m < 0.1),
        );
        assert!(report.contains("\"kind\":\"floquet\""));
        let lambda: f64 = report
            .split_once("lambda=")
            .unwrap()
            .1
            .split('+')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!((lambda + (0.6 - m) / (0.4 + m)).abs() < 0.001);
        assert_eq!(report.contains("avg_w"), m > 0.1);
    }
    // A floating capacitor conserves charge without an invalid voltage/inductor loop.
    b.put(
        "neutral.sp",
        "neutral\nV1 in 0 1\nC1 isolated 0 1u\n.tran 50n 100u uic\n.end",
    );
    let report = b.run(
        &[
            "pss",
            "--poincare",
            "--netlist",
            "neutral.sp",
            "--period",
            "10u",
            "--probe",
            "v(in)",
            "--json",
        ],
        5,
    );
    assert!(report.contains("INCONCLUSIVE") && report.contains("lambda="));
}

fn field(text: &str, name: &str) -> f64 {
    text.split_once(&format!("\"{name}\":"))
        .unwrap()
        .1
        .split([',', '}'])
        .next()
        .unwrap()
        .parse()
        .unwrap()
}
#[test]
fn product_peak_is_verified_and_dwell_excludes_replays() {
    let b = Bench::new("power");
    b.put(
        "stress.sp",
        &POWER.replace(".tran", ".soa v(ref,x)*i(Vtap) 0.2\n.tran"),
    );
    let report = b.run(&["sim", "--soa", "--netlist", "stress.sp", "--json"], 1);
    let checks = report.split_once("\"checks\":[").unwrap().1;
    assert!((field(checks, "t_s") - 5e-7).abs() < 1e-14);
    assert!((field(checks, "value") - 0.25).abs() < 1e-9);
    assert!((field(checks, "dwell_s") - 0.2f64.sqrt() * 1e-6).abs() < 1e-14);
}

#[test]
fn pmic_psrr_requires_voltage_drive_with_and_without_period() {
    let b = Bench::new("psrr-source");
    b.put(
        "buck.sp",
        "Output stage
Vin in 0 5
Rpass in out 0.1
RL out 0 10
Iload out 0 0.1
Vck ck 0 PULSE(0 1 0 1n 1n 500n 1u)
Rck ck 0 1k
.tran 10n 5u
.end",
    );
    for period in ["", r#""period":1e-6,"#] {
        let run = |source, exit| {
            b.put(
                "plan.json",
                &format!(
                    r#"{{"schema":"zams.pmic/1","tests":[{{"name":"psrr","netlist":"buck.sp",
                    "kind":"psrr","probe":"v(out)","source":"{source}",{period}
                    "frequencies":[1e4],"limits":{{"min_db":20}}}}]}}"#
                ),
            );
            let [one, four] = ["1", "4"].map(|workers| {
                b.run(
                    &["study", "pmic", "plan.json", "--threads", workers, "--json"],
                    exit,
                )
                .replacen(&format!(r#""threads":{workers}"#), r#""threads":1"#, 1)
            });
            assert_eq!(one, four);
            one
        };
        let error = run("Iload", 3);
        assert!(error.contains("PSRR requires an independent voltage supply"));
        assert!(error.contains(r#""checks":[]"#));

        let report = run("Vin", 1);
        let (_, check) = report.split_once("psrr.min_db@10000Hz").unwrap();
        let expected = 20. * (10.1_f64 / 10.).log10();
        assert!((field(check, "value") - expected).abs() < 1e-10, "{report}");
    }
}

#[test]
fn pmic_device_limits_require_soa() {
    let b = Bench::new("device-limits");
    b.put("power.sp", POWER);
    for kind in [
        "load_step",
        "line_step",
        "soft_start",
        "short_circuit",
        "psrr",
    ] {
        b.put(
            "plan.json",
            &format!(
                r#"{{"schema":"zams.pmic/1","tests":[{{"name":"t","netlist":"power.sp",
                "devices":[{{"name":"R1","voltage":"v(x)","current":"i(Vtap)",
                            "max_v":0.1,"max_i":0.1,"max_w":0.1}}],
                "kind":"{kind}","probe":"v(x)","current":"i(Vtap)","target":1,"band":0.01,
                "source":"Vin","frequencies":[1000],"release":"0.5u"}}]}}"#
            ),
        );
        let error = b.run(&["study", "pmic", "plan.json", "--json"], 3);
        assert!(
            error.contains("devices") && error.contains("soa"),
            "{error}"
        );
    }
}

#[test]
fn soft_start_loads_nodesets_and_line_ics_as_for_explicit_uic() {
    let b = Bench::new("soft-uic");
    b.put("plan.json", r#"{"schema":"zams.pmic/1","tests":[
{"name":"buck","kind":"soft_start","netlist":"buck.sp","probe":"v(out)","target":4.545,"band":0.05,"current":"i(Vin)","limits":{"max_inrush_a":3}},
{"name":"line","kind":"soft_start","netlist":"line.sp","probe":"v(out)","target":5,"band":0.05,"current":"i(Vin)","limits":{"max_drop_v":1}}]}"#);
    let run = |suffix: &str| {
        let source = "startup\nVin in 0 PULSE(0 5 0 1u 1u 1 2)";
        b.put(
            "buck.sp",
            &format!(
                "{source}
R1 in a 0.5
L1 a out 1u
C1 out 0 10u
Rl out 0 5
.nodeset v(out)=4
.tran 0.1u 100u{suffix}
.end"
            ),
        );
        b.put(
            "line.sp",
            &format!(
                "{source}
R1 in a 50
T1 a 0 out 0 z0=50 td=5u ic=2,0,2,0
Rl out 0 1meg
.tran 0.1u 40u{suffix}
.end"
            ),
        );
        b.run(&["pmic", "plan.json"], 1)
    };
    let control = run(" uic");
    assert!(control.contains("FAIL buck.max_inrush_a"), "{control}");
    assert!(control.contains("FAIL line.max_drop_v"), "{control}");
    assert_eq!(run(""), control);
}

#[test]
fn pmic_suite_reports_devices_steps_startup_fault_and_psrr() {
    let b = Bench::new("study");
    b.put(
        "soft.sp",
        "startup\nVin in 0 1\nR1 in out 1k\nC1 out 0 1n\n.tran 10n 20u\n.end",
    );
    b.put("fault.sp","fault\nVin in 0 1\nR1 in out 1k\nC1 out 0 1n\nVg g 0 pulse(0 1 1u 10n 10n 2u 50u)\nS1 out 0 g 0 m off\n.model m sw(ron=10 roff=1e9 vt=0.5 vh=0)\n.tran 10n 20u\n.end");
    b.put("power.sp", POWER);
    b.put("buck.sp", FEEDBACK);
    b.put("pmic.json",r#"{"schema":"zams.pmic/1","tests":[
{"name":"bias","kind":"psrr","netlist":"soft.sp","probe":"v(out)","source":"Vin","frequencies":[10000,100000],"limits":{"min_db":0}},
{"name":"sw","kind":"psrr","netlist":"buck.sp","probe":"v(out)","source":"Vin","period":"1u","frequencies":[10000]},
{"name":"start","kind":"soft_start","netlist":"soft.sp","probe":"v(out)","current":"i(Vin)","target":1,"band":0.01,"limits":{"max_drop_v":0.001,"max_inrush_a":0.01,"max_regulation_s":"6u"}},
{"name":"line","kind":"line_step","netlist":"fault.sp","probe":"v(out)","target":1,"band":0.01},
{"name":"load","kind":"load_step","netlist":"fault.sp","probe":"v(out)","target":1,"band":0.01},
{"name":"fault","kind":"short_circuit","netlist":"fault.sp","probe":"v(out)","current":"i(Vin)","target":1,"band":0.01,"start":"1u","release":"3u"},
{"name":"stress","kind":"soa","netlist":"power.sp","devices":[{"name":"Q1","voltage":"v(ref,x)","current":"i(Vtap)","max_v":1.1,"max_i":1.1,"max_w":0.2},{"name":"Q2","voltage":"v(x)","max_v":1.5}]}]}"#);
    let run = |n| {
        b.run(&["study", "pmic", "pmic.json", "--threads", n, "--json"], 1)
            .replace(&format!("\"threads\":{n}"), "\"threads\":1")
    };
    let report = run("1");
    for n in ["2", "4", "8", "12", "20"] {
        assert_eq!(run(n), report);
    }
    for name in [
        "max_foldback_a",
        "max_recovery_s",
        "max_inrush_a",
        "max_drop_v",
        "max_undershoot_v",
        "max_settling_s",
        "dwell_s",
        "min_db@10000Hz",
        "Q1",
        "Q2",
    ] {
        assert!(report.contains(name), "{report}");
    }
    assert_eq!(report.matches("\"status\":\"FAIL\"").count(), 2, "{report}");
    assert!(!report.contains("INCONCLUSIVE"), "{report}");
}

const POWER_FSM: &str = r#"{"schema":"zams.power_fsm/1",
"domains":[{"name":"core","v_off":0.5,"v_rec":0.75,"v_on":1.0,"ramp_fs":6,"por_release":["clk_ok","rst_n"],"isolation":{"a":false,"b":true},"expect":"ON"},
{"name":"io","v_off":1.0,"v_rec":1.5,"v_on":1.8,"ramp_fs":0,"t_min_dwell_fs":10,"expect":"BROWNOUT"}],
"samples":[[0,1.0,1.8],[6,1.0,1.8],[12,1.0,1.8],[20,1.0,0.2]]}"#;

#[test]
fn power_fsm_replays_rails_writes_timeline_and_checks_final_states() {
    let b = Bench::new("power-fsm");
    b.put("fsm.json", POWER_FSM);
    let text = b.run(&["study", "power-fsm", "fsm.json", "--out", "t.ptl"], 0);
    assert!(text.starts_with("PASS core ON since_fs=12 expect=ON\nPASS io BROWNOUT since_fs=20"));
    assert_eq!(
        fs::read_to_string(b.0.join("t.ptl")).unwrap(),
        "#zams.ptl/1 tick_fs=1\n0 core OFF\n0 io ON\n6 core RAMP\n12 core ON\n20 io BROWNOUT\n"
    );
    let report = b.run(&["study", "power-fsm", "fsm.json", "--json"], 0);
    assert!(report.starts_with(r#"{"schema":"zams.result/3","command":"study","status":"PASS""#));
    let digest = text.lines().last().unwrap().split(' ').nth(1).unwrap();
    assert!(
        report.contains(&format!(r#""power_sha256":"{digest}""#)),
        "{report}"
    );
    assert!(
        report.contains(r#""t_s":0.000000000000012,"object":"ON""#),
        "{report}"
    );
    // A rail that never browns out fails; a ramp cut short is unresolved.
    b.put("fail.json", &POWER_FSM.replace("\"BROWNOUT\"", "\"ON\""));
    let text = b.run(&["study", "power-fsm", "fail.json"], 1);
    assert!(
        text.contains("FAIL io BROWNOUT since_fs=20 expect=ON"),
        "{text}"
    );
    b.put(
        "ramp.json",
        &POWER_FSM
            .replace("\"BROWNOUT\"", "\"ON\"")
            .replace("[12,1.0,1.8],[20,1.0,0.2]", "[9,1.0,1.8]"),
    );
    let text = b.run(&["study", "power-fsm", "ramp.json"], 5);
    assert!(
        text.contains("INCONCLUSIVE core RAMP since_fs=6 expect=ON"),
        "{text}"
    );
}

#[test]
fn power_fsm_rejects_usage_collisions_and_bad_inputs() {
    let b = Bench::new("power-fsm-errors");
    b.put("fsm.json", POWER_FSM);
    b.run(&["study", "power-fsm", "fsm.json", "--bogus"], 2);
    b.run(&["study", "power-fsm", "fsm.json", "--out", "fsm.json"], 2);
    b.run(
        &["study", "power-fsm", "fsm.json", "--out", "./fsm.json"],
        2,
    );
    assert_eq!(fs::read_to_string(b.0.join("fsm.json")).unwrap(), POWER_FSM);
    b.put(
        "hyst.json",
        &POWER_FSM.replace("\"v_on\":1.0", "\"v_on\":0.4"),
    );
    b.run(&["study", "power-fsm", "hyst.json"], 2);
    for (name, from, to) in [
        ("rec.json", "\"v_rec\":0.75", "\"v_rec\":1.5"),
        ("port.json", "\"rst_n\"]", "\"a\"]"),
        ("tick.json", "[20,", "[12,"),
        ("width.json", "[20,1.0,0.2]", "[20,1.0]"),
        ("frac.json", "[20,", "[20.5,"),
        ("schema.json", "power_fsm/1", "power_fsm/2"),
        ("dup.json", "\"name\":\"io\"", "\"name\":\"core\""),
    ] {
        b.put(name, &POWER_FSM.replace(from, to));
        b.run(&["study", "power-fsm", name], 3);
    }
    fs::create_dir_all(b.0.join("dir.json")).unwrap();
    b.run(&["study", "power-fsm", "dir.json"], 3);
    b.run(&["study", "power-fsm", "missing.json"], 3);
    assert!(!b.0.join("t.ptl").exists());
}

#[test]
fn power_fsm_requires_input_before_flags() {
    let b = Bench::new("power-fsm-flags");
    b.put("-weird.json", POWER_FSM);
    for flag in ["--out", "--bogus", "-weird.json", "--"] {
        b.run(&["study", "power-fsm", flag], 2);
    }
    for flag in ["--out", "--json", "-o"] {
        b.run(&["study", "power-fsm", flag, "missing.json"], 2);
    }
    assert!(!b.0.join("missing.json").exists());
    b.run(&["study", "power-fsm", "--", "-weird.json"], 0);
    b.put("-o", POWER_FSM);
    b.run(&["study", "power-fsm", "--", "-o"], 0);
}

#[cfg(unix)]
#[test]
fn power_fsm_rejects_fifo_without_writer() {
    use std::time::{Duration, Instant};
    let b = Bench::new("power-fsm-fifo");
    assert!(Command::new("mkfifo")
        .arg(b.0.join("pipe"))
        .status()
        .unwrap()
        .success());
    let mut child = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args(["study", "power-fsm", "pipe"])
        .spawn()
        .unwrap();
    let start = Instant::now();
    loop {
        if let Some(status) = child.try_wait().unwrap() {
            assert_eq!(status.code(), Some(3));
            break;
        }
        if start.elapsed() > Duration::from_secs(5) {
            let _ = child.kill();
            let _ = child.wait();
            panic!("blocked opening FIFO");
        }
        std::thread::sleep(Duration::from_millis(10));
    }
}

#[test]
fn power_fsm_bounds_identifiers_and_projected_actions() {
    let b = Bench::new("power-fsm-budget");
    for name in ["core", "rst_n", "a"] {
        b.put(
            "long.json",
            &POWER_FSM.replace(
                &format!(r#""{name}""#),
                &format!(r#""{}""#, "x".repeat(257)),
            ),
        );
        b.run(&["study", "power-fsm", "long.json"], 3);
    }
    // Even a quiet rail must fit the worst-case clamp/release budget.
    let ports = (0..4096)
        .map(|i| format!(r#""p{i}":true"#))
        .collect::<Vec<_>>()
        .join(",");
    let samples = (0..1000)
        .map(|i| format!("[{i},0]"))
        .collect::<Vec<_>>()
        .join(",");
    b.put("many.json", &format!(r#"{{"schema":"zams.power_fsm/1","domains":[{{"name":"d","v_off":0.5,"v_rec":0.75,"v_on":1,"isolation":{{{ports}}}}}],"samples":[{samples}]}}"#));
    b.run(&["study", "power-fsm", "many.json"], 3);
}

#[test]
fn power_fsm_timeline_limits_apply_only_with_output() {
    let b = Bench::new("power-fsm-timeline");
    // All domains change on every tick. First exceed the entry limit,
    // then exceed only the byte limit using long but valid names.
    for (width, ticks) in [(4, 501), (256, 260)] {
        let domains = (0..1000)
            .map(|i| {
                let name = format!("d{i:03}{}", "x".repeat(width - 4));
                format!(r#"{{"name":"{name}","v_off":0.5,"v_rec":0.75,"v_on":1}}"#)
            })
            .collect::<Vec<_>>()
            .join(",");
        let samples = (0..ticks)
            .map(|i| {
                let rail = if i % 2 == 0 { ",1" } else { ",0" };
                format!("[{i}{}]", rail.repeat(1000))
            })
            .collect::<Vec<_>>()
            .join(",");
        b.put(
            "large.json",
            &format!(
                r#"{{"schema":"zams.power_fsm/1","domains":[{domains}],"samples":[{samples}]}}"#
            ),
        );
        b.run(&["study", "power-fsm", "large.json"], 0);
        b.run(
            &["study", "power-fsm", "large.json", "--out", "large.ptl"],
            3,
        );
        assert!(!b.0.join("large.ptl").exists());
    }
}

#[test]
fn psrr_bias_with_startup_pulse() {
    let b = Bench::new("psrr-bias");
    b.put(
        "plan.json",
        r#"{"schema":"zams.pmic/1","tests":[
        {"name":"rail","kind":"psrr","netlist":"reg.sp","source":"Vin",
         "probe":"v(o)","frequencies":[1000],"limits":{"min_db":40}}]}"#,
    );
    let deck = "pass device
Vin in 0 DC 3.3 AC 1
Vg g 0 1.8
M1 o g in in pm w=1000u l=1u
.model pm pmos level=1 vto=-0.7 kp=50u lambda=0.05
C1 o 0 1u
RL o 0 1k
.end";
    b.put("reg.sp", deck);
    let run = |n| b.run(&["study", "pmic", "plan.json", "--threads", n], 1);
    let dc = run("1");
    let db: f64 = dc.split_whitespace().nth(2).unwrap().parse().unwrap();
    assert!((db + 0.60536).abs() < 1e-4, "{dc}");
    b.put(
        "reg.sp",
        &deck.replace("AC 1", "AC 1 PULSE(0 3.3 0 10u 1u 1 2)"),
    );
    assert_eq!(dc, run("1"));
    assert_eq!(dc, run("4"));
    assert_eq!(dc, b.run(&["pmic", "plan.json"], 1));
}

#[test]
fn fra_keeps_the_clock_with_explicit_dc() {
    let b = Bench::new("fra-clock");
    let loop_body = "B1 0 x I=(1m+2m*v(ck)**2)*(0-v(fb))
Rx x 0 1k
Cx x 0 10n
Vp x fb 0
.tran 5n 3u 0 5n
.end";
    let args = [
        "stb",
        "--fra",
        "--netlist",
        "loop.sp",
        "--probe",
        "Vp",
        "--start",
        "10k",
    ];
    let run = |n| {
        b.run(
            &[&args[..], &["--period", "1u", "--threads", n]].concat(),
            0,
        )
    };
    b.put(
        "loop.sp",
        &format!("clock\nVclk ck 0 SIN(0 0.5 1meg)\n{loop_body}"),
    );
    let clocked = run("1");
    let data = row(clocked.lines().nth(1).unwrap());
    // gm averages 1.25 mS against a 1 kohm, 10 us load.
    ratio(
        Z::new(data[1], data[2]),
        Z::new(1.25, 0.) / Z::new(1., std::f64::consts::TAU * 0.1),
        0.001,
        0.01,
    );
    for source in [
        "clock\nVclk ck 0 DC 0 SIN(0 0.5 1meg)",
        "simulator lang=spectre\nVclk (ck 0) vsource dc=0 type=sine sinedc=0 ampl=0.5 freq=1M\nsimulator lang=spice",
    ] {
        b.put("loop.sp", &format!("{source}\n{loop_body}"));
        assert_eq!(clocked, run("1"));
        assert_eq!(clocked, run("4"));
        b.run(&args, 4);
    }
    b.put(
        "loop.sp",
        "unstable
Vlo lo 0 DC 0 SIN(0 2.0 10meg)
Vin in 0 1.0
Vp x fb 0
Bmix n1 0 V={v(fb) * (1 + 1.5 * v(lo) * v(lo))}
R1 n1 x 1k
C1 x 0 15.9155p
Rfb fb in 1k
.tran 1n 100n
.end",
    );
    let unstable = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args(&args[..6])
        .args(["--start", "100k", "--fra-volts", "1m", "--period", "100n"])
        .output()
        .unwrap();
    assert_eq!(unstable.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&unstable.stderr).contains("UNSTABLE lambda="));
}

#[test]
fn study_pmic_uses_nominal_draws_for_transient_and_ac() {
    let b = Bench::new("nominal");
    b.put(
        "plan.json",
        r#"{"schema":"zams.pmic/1","tests":[
        {"name":"rail","netlist":"supply.sp","kind":"soa",
         "devices":[{"name":"load","voltage":"v(out)","max_v":0.55}]},
        {"name":"gain","netlist":"supply.sp","kind":"psrr","source":"Vin",
         "probe":"v(out)","frequencies":[1000],"limits":{"min_db":6}}]}"#,
    );
    let deck = "Divider
.param drive=1
Vin in 0 {drive} AC 1
R1 in out 1k
R2 out 0 1k
.tran 1n 10n
.end";
    b.put("supply.sp", deck);
    let run = |n| b.run(&["study", "pmic", "plan.json", "--threads", n], 0);
    let nominal = run("1");
    let varied = deck
        .replace("drive=1", "drive=agauss(max(1,0),0.1)")
        .replace("in out 1k", "in out {agauss(1k,100,3)}");
    b.put("supply.sp", &varied);
    for n in ["1", "4", "8"] {
        assert_eq!(nominal, run(n));
    }
}

#[test]
fn pmic_and_shooting_publish_binding_assertions() {
    let b = Bench::new("assertions");
    b.put("plan.json", r#"{"schema":"zams.pmic/1","tests":[
{"name":"ls","kind":"load_step","netlist":"a.sp","probe":"v(out)","target":2.5,"band":0.6,"limits":{"max_overshoot_v":0.7}},
{"name":"s","kind":"soa","netlist":"a.sp","devices":[{"name":"r2","voltage":"v(out)","max_v":10}]},
{"name":"p","kind":"psrr","netlist":"a.sp","source":"vdd","probe":"v(out)","frequencies":[100],"limits":{"min_db":1}}]}"#);
    for (limit, exit, status) in [(1, 1, "FAIL"), (3, 0, "PASS")] {
        b.put(
            "a.sp",
            &format!(
                "binding ceiling
Vdd in 0 DC 5 SIN(5 0.1 1k) AC 1
R1 in out 1k
R2 out 0 1k
C1 out 0 1u
.assert v(out) max={limit}
.tran 1u 1m
.end"
            ),
        );
        let check = format!(r#""kind":"assert","status":"{status}","binding":true"#);
        let report = b.run(&["study", "pmic", "plan.json", "--json"], exit);
        assert_eq!(report.matches(&check).count(), 3, "{report}");
        if exit == 1 {
            let table = b.run(&["study", "pmic", "plan.json"], exit);
            for name in ["ls", "s", "p"] {
                assert!(table.contains(&format!("FAIL {name}.assert")), "{table}");
            }
        }
        for mode in [&[][..], &["--poincare"], &["--pac", "--frequency", "100"]] {
            let args = [
                "pss",
                "--netlist",
                "a.sp",
                "--period",
                "1m",
                "--probe",
                "v(out)",
                "--json",
            ];
            let report = b.run(&[args.as_slice(), mode].concat(), exit);
            assert_eq!(report.matches(&check).count(), 1, "{report}");
        }
    }
}

#[test]
fn issue_972_ac_coupling_retains_crossing_on_a_wide_sweep() {
    let b = Bench::new("low-gain");
    let deck = include_str!("../../../../tests/fixtures/issues/0972/amp.sp");
    b.put("amp.sp", deck);
    b.put("short.sp", &deck.replace("10k 10g", "10k 100meg"));
    for mode in [vec![], vec!["--tian"]] {
        let crossing = |file: &str| {
            let mut args = vec!["stb", "--netlist", file];
            args.extend_from_slice(&mode);
            let csv = b.run(&args, 0);
            let mut hits = csv.lines().skip(1).filter_map(|line| {
                let mut fields = line.split(',').skip(5);
                Some((
                    fields.next()?.parse::<f64>().ok()?,
                    fields.next()?.parse::<f64>().ok()?,
                ))
            });
            let point = hits.next().unwrap();
            assert!(hits.next().is_none());
            point
        };
        let (hz, margin) = crossing("amp.sp");
        assert!((hz - 14.203e6).abs() < 2e3 && (margin + 150.6).abs() < 0.02);
        let short = crossing("short.sp");
        assert!((hz - short.0).abs() < 1. && (margin - short.1).abs() < 1e-4);
    }
}

fn first_tian_gain(csv: &str) -> (f64, Z) {
    let fields: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    let (freq, real) = if csv.starts_with("record,") {
        assert_eq!(fields[0], "\"tian_sideband_0\"");
        (1, 2)
    } else {
        (0, 3)
    };
    let value = |i: usize| fields[i].parse::<f64>().unwrap();
    (value(freq), Z::new(value(real), value(real + 1)))
}

#[test]
fn issue_1034_startup_strobe_for_discontinuous_conduction() {
    let b = Bench::new("startup");
    b.put(
        "dcm.sp",
        include_str!("../../../../tests/fixtures/issues/1034/dcm.sp"),
    );
    let gain = |mode: &str| {
        let csv = b.run(
            &[
                "stb",
                mode,
                "--netlist",
                "dcm.sp",
                "--probe",
                "Vprobe",
                "--period",
                "1u",
                "--startup",
                "100u",
                "--start",
                "20k",
            ],
            0,
        );
        let (hz, gain) = first_tian_gain(&csv);
        assert_eq!(hz, 20e3);
        gain
    };
    let periodic = gain("--periodic");
    ratio(periodic, Z::new(0.00051574, -0.00970408), 0.01, 0.02);
    ratio(gain("--fra"), periodic, 0.01, 0.02);
    for args in [
        &["--startup", "1u"][..],
        &["--fra", "--startup", "1u"],
        &["--periodic", "--period", "1u", "--startup", "-1u"],
    ] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args(["stb", "dcm.sp", "--probe", "Vprobe", "--start", "20k"])
            .args(args)
            .output()
            .unwrap();
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("--startup"),
            "{out:?}"
        );
    }
}

#[test]
fn issue_981_pwm_fra_lands_across_tones_and_steps() {
    let b = Bench::new("pwm");
    let source = include_str!("../../../../tests/fixtures/issues/0981/pwm.sp");
    for (step, tone, volts) in [("10n", "100k", "1m"), ("4n", "300k", "10m")] {
        b.put(
            "pwm.sp",
            &source.replace(".tran 10n", &format!(".tran {step}")),
        );
        let args = [
            "--netlist",
            "pwm.sp",
            "--period",
            "1u",
            "--probe",
            "Vp",
            "--start",
            tone,
        ];
        let periodic = b.run(&[&["stb", "--periodic"][..], &args].concat(), 0);
        let fra = b.run(
            &[&["stb", "--fra", "--fra-volts", volts][..], &args].concat(),
            0,
        );
        let (hz, reference) = first_tian_gain(&periodic);
        let (measured_hz, gain) = first_tian_gain(&fra);
        assert_eq!(measured_hz, hz);
        ratio(gain, reference, 0.01, 0.02);
    }
}

#[test]
fn issue_968_event_shooting_preserves_charge_with_constrained_plates() {
    let b = Bench::new("source-plate");
    let source = include_str!("../../../../tests/fixtures/issues/0968/cin.sp");
    // In each half cycle the load sees the switch plus 100 uS to ground.
    // The switches and this load determine the single RC multiplier.
    for (caps, nf) in [
        ("Cin in 0 10u", 2.),
        ("Csw b in 1n", 3.),
        ("Cc ck x 1p\nRx x 0 1k", 2.),
        ("E1 e 0 b 0 1\nCe e 0 1n", 2.),
        ("Vp b a 0\nC2 a 0 1n", 3.),
    ] {
        b.put("rc.sp", &source.replace("Cin in 0 10u", caps));
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args([
                "pss",
                "--poincare",
                "--netlist",
                "rc.sp",
                "--period",
                "1u",
                "--probe",
                "v(b)",
            ])
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{caps}: {log}");
        let lambda = log
            .split_once("STABLE lambda=")
            .unwrap()
            .1
            .split('+')
            .next()
            .unwrap()
            .parse::<f64>()
            .unwrap();
        let exact = (-0.5e-6_f64 * (1.1e-3 + 0.101e-3) / (nf * 1e-9)).exp();
        assert!((lambda - exact).abs() < 1e-6, "{caps}: {log}");
    }
    let pac = |caps, probe| {
        b.put("rc.sp", &source.replace("Cin in 0 10u", caps));
        let csv = b.run(
            &[
                "pss",
                "--pac",
                "--netlist",
                "rc.sp",
                "--period",
                "1u",
                "--probe",
                probe,
                "--source",
                "Vin",
                "--frequency",
                "100k",
            ],
            0,
        );
        row(csv.lines().nth(1).unwrap())
    };
    let (a, b) = (pac("", "v(b)"), pac("Cin in 0 10u", "v(b)"));
    for i in 3..7 {
        assert!((a[i] - b[i]).abs() < 1e-9, "{a:?} {b:?}");
    }
    // The added supply current is -j*2*pi*f*C per volt of PAC drive.
    let (a, b) = (pac("", "i(Vin)"), pac("Cin in 0 10u", "i(Vin)"));
    let current = Z::new(b[3] - a[3], b[4] - a[4]);
    let expected = Z::new(0., -std::f64::consts::TAU * 1e5 * 10e-6);
    assert!((current - expected).abs() < 5e-6, "{current:?}");
}

#[test]
fn issue_973_pmic_limits_use_solved_sine_peaks() {
    let b = Bench::new("solved-peaks");
    b.put("pmic.json",r#"{"schema":"zams.pmic/1","tests":[
{"name":"start","kind":"soft_start","netlist":"d.sp","probe":"v(out)","current":"i(vin)","target":1,"band":0.5,"limits":{"max_inrush_a":0.095}},
{"name":"load","kind":"load_step","netlist":"d.sp","probe":"v(out)","target":1,"band":0.5,"limits":{"max_undershoot_v":0.095,"max_overshoot_v":0.005}},
{"name":"line","kind":"line_step","netlist":"d.sp","probe":"v(out)","target":1,"band":0.5,"limits":{"max_undershoot_v":0.095,"max_overshoot_v":0.005}}]}"#);
    for (method, vto, width) in [("trap", "0.9", "10000u"), ("gear", "0.99", "1000000u")] {
        // Both saturated devices draw 0.5 * kp * W/L * (1 - Vto)^2 = 0.1 A.
        b.put(
            "d.sp",
            &format!(
                "Sine-gated load
Vin in 0 1
Rin in out 1
Vck g 0 SIN(0 1 10meg)
.model mn nmos level=1 vto={vto} kp=2m
M1 out g 0 0 mn w={width} l=1u
.options method={method}
.tran 10n 500n
.end"
            ),
        );
        let report = b.run(&["study", "pmic", "pmic.json", "--threads", "1"], 1);
        for (name, status, expected) in [
            ("start.max_drop_v", "PASS", 0.1),
            ("start.max_inrush_a", "FAIL", 0.1),
            ("load.max_undershoot_v", "FAIL", 0.1),
            ("load.max_overshoot_v", "PASS", 0.),
            ("line.max_undershoot_v", "FAIL", 0.1),
            ("line.max_overshoot_v", "PASS", 0.),
        ] {
            let line = report.lines().find(|line| line.contains(name)).unwrap();
            assert!(line.starts_with(status), "{report}");
            let value = line
                .split_whitespace()
                .nth(2)
                .unwrap()
                .parse::<f64>()
                .unwrap();
            assert!((value - expected).abs() < 1e-8, "{report}");
        }
    }
}
