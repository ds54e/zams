#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};
use zams_solve::{linear::Backend, CircuitBuilder, Config, Method, Simulator, Source, GROUND};

#[test]
fn pdn_100k_emir() -> zams_solve::Result<()> {
    check_pdn(400)
}

#[test]
fn m35_1_pdn_109k() -> zams_solve::Result<()> {
    check_pdn(426)
}

fn check_pdn(meshes: usize) -> zams_solve::Result<()> {
    let h = 2_f64.powi(-35);
    let wave = [
        (0., 0.),
        (32., 1.),
        (64., 0.),
        (65., 8.),
        (66., 0.),
        (67., -8.),
        (68., 0.),
        (100., -1.),
        (132., 0.),
    ];
    let mut reference = None;
    for workers in [1, 8, 20] {
        let mut b = CircuitBuilder::new();
        let pad = b.node("pad");
        let input = b.node("input");
        let sink = b.node("sink");
        let supply = b.voltage(pad, GROUND, Source::Dc(1.));
        b.resistor(pad, input, 0.125);
        let mut edges = vec![(pad, input, 0.125)];
        // Parallel 16x16 square meshes share two bus bars.
        for _ in 0..meshes {
            let grid: Vec<_> = (0..256).map(|_| b.private_node()).collect();
            for (i, &p) in grid.iter().enumerate() {
                if i % 16 != 0 {
                    edges.push((p, grid[i - 1], 1.));
                }
                if i >= 16 {
                    edges.push((p, grid[i - 16], 1.));
                }
            }
            edges.push((input, grid[0], 1.));
            edges.push((grid[255], sink, 1.));
        }
        for &(p, n, r) in &edges[1..] {
            b.resistor(p, n, r);
        }
        b.current(
            sink,
            GROUND,
            Source::Pwl(wave.map(|(t, i)| (t * h, i)).to_vec()),
        );
        // A nonreciprocal heat drive couples the tile to the mesh.
        // T = 8 K/W * (2 W + 1 W/V * (Vpad - Vin)).
        let tile = b.thermal_node("tile");
        b.rth(tile, GROUND, 8.)?;
        b.current(GROUND, tile, Source::Dc(2.));
        b.vccs(GROUND, tile, pad, input, 1.);
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let sens = c.dc_sensitivity((tile, GROUND), &Backend::Auto)?;
        let gradient = &sens.points[0].derivatives;
        assert!((gradient[0].re - 2.).abs() < 1e-9);
        assert!((gradient[1].re - 8.).abs() < 1e-9);
        assert!(c.initial().len() >= meshes * 256);
        let mut traces = c.wire_traces(&edges);
        let cfg = Config {
            method: Method::BackwardEuler,
            backend: Backend::Auto,
            osdi_workers: workers,
            adaptive: false,
            initial_step: 32. * h,
            max_step: 32. * h,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        let stop = 132. * h;
        let mut gamma = 0;
        for (t, load) in &wave[1..] {
            let end = t * h;
            while sim.time < end {
                assert!(sim.emir_time_resolved());
                let (s, _) = sim.step(end)?;
                gamma = gamma.max(sim.stats.last_linear.gamma_dim);
                for trace in &mut traces {
                    trace.observe(&s, &sim.x, pad);
                }
            }
            assert!((sim.x[tile.0] - (16. + load)).abs() < 1e-8);
            assert!(
                (sim.x[supply.0] + load).abs() < 1e-8,
                "{} vs {load}",
                sim.x[supply.0]
            );
        }
        assert!(gamma > 0);
        let (avg, rms) = traces[0].moments(stop);
        assert!(
            avg.abs() < 1e-9
                && (rms - (384_f64 / 396.).sqrt()).abs() < 1e-9
                && (traces[0].peak - 8.).abs() < 1e-9,
            "{avg} {rms} {}",
            traces[0].peak
        );
        let bits: Vec<_> = traces
            .iter()
            .map(|m| {
                let (a, r) = m.moments(stop);
                [a, r, m.peak, m.drop_v].map(f64::to_bits)
            })
            .collect();
        if let Some(first) = &reference {
            assert!(&bits == first, "worker drift at {workers}");
        } else {
            reference = Some(bits);
        }
    }
    Ok(())
}

fn run(dir: &Path, args: &[&str], ok: bool) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap();
    let text = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        out.status.success(),
        ok,
        "{args:?} {text} {}",
        String::from_utf8_lossy(&out.stderr)
    );
    text
}

fn em_at_average_limit(peak_ma: &str) -> json::Json {
    let dir = test_dir::create("emir-interval");
    fs::write(
        dir.join("d.sp"),
        "Supply\nVp pad 0 1\nI1 x 0 sin(1m 1m 1meg)\nI2 y 0 0.25m\n.tran 10n 1u\n.end\n",
    )
    .unwrap();
    fs::write(
        dir.join("r.dspf"),
        "R1 pad x 10 W=1u layer=M1\nR2 pad y 10 W=1u layer=M1\n",
    )
    .unwrap();
    fs::write(
        dir.join("l.toml"),
        format!("[M1]\navg=\"1 mA/um\"\nrms=\"2 mA/um\"\npeak=\"{peak_ma} mA/um\"\n"),
    )
    .unwrap();
    let report = run(
        &dir,
        &[
            "emir", "d.sp", "--pad", "pad", "--dspf", "r.dspf", "--limits", "l.toml", "--json",
        ],
        false,
    );
    fs::remove_dir_all(dir).unwrap();
    json::parse(&report)
}

#[test]
fn em_peak_violation_does_not_promote_uncertain_average_to_failure() {
    // Exactly one cycle. The 1 mA average is at its limit and only the
    // 2 mA peak is a proven excess, even on a mesh rounding the mean up.
    let doc = em_at_average_limit("1.5");
    assert_eq!(doc["checks"].array().len(), 2, "{doc:?}");
    assert_eq!(doc["checks"].array()[1]["name"].string(), "pad/R1.peak");
    assert_eq!(doc["diagnostics"].array().len(), 1);
}

#[test]
fn em_limit_overlap_does_not_invalidate_other_wires() {
    let doc = em_at_average_limit("3");
    assert_eq!(doc["exit_code"].number(), 5.);
    assert_eq!(
        doc["checks"].array()[0]["reason"].string(),
        "1 inconclusive segments"
    );
    let wires = doc["summary"]["segments"].array();
    assert_eq!(wires[0]["status"].string(), "INCONCLUSIVE");
    assert_eq!(wires[1]["status"].string(), "PASS");
}

#[test]
fn em_voltage_cancellation_cannot_certify_a_limit() {
    let dir = test_dir::create("emir-cancellation");
    // At 1 V, 2 pA through 1.1 µΩ is invisible in the node voltages.
    // At 1 µΩ the solver has an independent current row and sees the excess.
    // Conversely, (1 - 0.99) / 10 rounds above the exact 1 mA boundary.
    let tran = ".tran 1n 5n";
    for (r, load, limit_ma, analysis, expected) in [
        ("1e-6", "2p", "1e-9", tran, "FAIL"),
        ("1.1e-6", "2u", "0.001", tran, "FAIL"),
        ("1.1e-6", "0.5u", "0.001", tran, "PASS"),
        ("1.1e-6", "2p", "1e-9", tran, "INCONCLUSIVE"),
        ("1.1e-6", "sin(2p 1p 1meg)", "1e-9", tran, "INCONCLUSIVE"),
        ("10", "1m", "1", tran, "INCONCLUSIVE"),
        ("10", "1m", "1", "", "INCONCLUSIVE"),
    ] {
        fs::write(
            dir.join("d.sp"),
            format!("Supply\nVp pad 0 1\nI1 x 0 {load}\n{analysis}\n.end\n"),
        )
        .unwrap();
        fs::write(dir.join("r.dspf"), format!("R1 pad x {r} W=1u layer=M1\n")).unwrap();
        let l = format!("\"{limit_ma} mA/um\"");
        fs::write(
            dir.join("l.toml"),
            format!("[M1]\navg={l}\nrms={l}\npeak={l}\n"),
        )
        .unwrap();
        let report = run(
            &dir,
            &[
                "emir", "d.sp", "--pad", "pad", "--dspf", "r.dspf", "--limits", "l.toml", "--json",
            ],
            expected == "PASS",
        );
        let doc = json::parse(&report);
        assert_eq!(
            doc["summary"]["segments"].array()[0]["status"].string(),
            expected,
            "{report}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn em_unknown_never_pass() {
    let dir = test_dir::create("emir");
    let deck = "Supply\nVp pad 0 1\nIload out 0 1m\n.tran 1n 5n\n.end\n";
    let good = "[M1]\navg=\"1 mA/um\"\nrms=\"1 mA/um\"\npeak=\"1 mA/um\"\n";
    let spef="*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*PORTS\npad I\nout O\n*D_NET pad 0\n*RES\n1 pad out 10 W=2u L=3u layer=M1\n*END\n";
    for case in [
        "file",
        "layer",
        "width",
        "rms",
        "NaN",
        "short",
        "dc",
        "unresolved",
        "violation",
        "pass",
        "dspf",
        "branch",
    ] {
        let mut d = deck.to_owned();
        let mut s = spef.to_owned();
        let mut l = good.to_owned();
        match case {
            "layer" => s = s.replace(" layer=M1", ""),
            "width" => s = s.replace(" W=2u", ""),
            "rms" => l = l.replace("rms=\"1 mA/um\"", ""),
            "NaN" => l = l.replace("1 mA", "NaN mA"),
            "short" => s = s.replace("out 10", "out 0"),
            "dc" => d = d.replace(".tran 1n 5n", ""),
            "unresolved" => {
                d = d.replace(
                    "1m\n",
                    "pulse(0 1m 1n 1n 1n 1n 5n)\nD1 out 0 dd\n.model dd d(is=1e-22)\n",
                )
            }
            "violation" => {
                s = s.replace("*END", "2 pad pad:x 0\n*END");
                l = l.replace("1 mA", "0.1 mA");
            }
            "dspf" => s = "R1 pad out 10 W=2u L=3u layer=M1\n".into(),
            "branch" => s = s.replace("out 10", "out 1e-7"),
            _ => {}
        }
        let file = if case == "dspf" { "r.dspf" } else { "r.spef" };
        fs::write(dir.join(file), s).unwrap();
        fs::write(dir.join("d.sp"), d).unwrap();
        if case != "file" {
            fs::write(dir.join("l.toml"), l).unwrap();
        }
        let expected = match case {
            "pass" | "dspf" | "branch" => "PASS",
            "violation" => "FAIL",
            "file" | "NaN" => "ERROR",
            _ => "INCONCLUSIVE",
        };
        let report = run(
            &dir,
            &[
                "emir",
                "d.sp",
                "--parasitics",
                file,
                "--limits",
                "l.toml",
                "--pad",
                "pad",
                "--rth-wire",
                "100",
                "--tile-k",
                "2",
                "--json",
            ],
            expected == "PASS",
        );
        let doc = json::parse(&report);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["status"].string(), expected, "{case} {report}");
        let limit = if expected == "ERROR" {
            "INCONCLUSIVE"
        } else {
            expected
        };
        assert_eq!(doc["checks"].array()[0]["status"].string(), limit);
        if case == "unresolved" {
            assert!(report.contains("\"time_resolved\":false"));
        }
        if case == "short" {
            assert!(report.contains("\"i_avg_a\":null"));
        }
        if case == "branch" {
            assert!(report.contains("\"i_avg_a\":0.001,"));
        }
        if case == "pass" || case == "dspf" {
            assert!(
                report.contains("\"width_m\":0.000002") && report.contains("\"length_m\":0.000003")
            );
            assert!(report.contains("\"delta_t_k\":2.001"));
            let alias = if case == "pass" { "--spef" } else { "--dspf" };
            let with_alias = run(
                &dir,
                &[
                    "emir",
                    "d.sp",
                    alias,
                    file,
                    "--limits",
                    "l.toml",
                    "--pad",
                    "pad",
                    "--wire-rth",
                    "100",
                    "--tile-k",
                    "2",
                    "--json",
                ],
                true,
            );
            assert_eq!(report, with_alias);
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn isolated_storage_cannot_certify_cmos_shoot_through() {
    // An unrelated RC pair cannot guarantee a sample during conduction.
    check_cmos_shoot_through(
        "Vin in 0 pwl(0 0 10n 1)\nCdummy dummy 0 1f\nRdummy dummy 0 1k",
        "10n",
    );
}

#[test]
fn dc_sources_cannot_certify_cmos_shoot_through_from_ic() {
    // The input charges through 10 kΩ from 0 V. A 1 ps step reveals a 4.24 µA peak.
    check_cmos_shoot_through(
        "Vin src 0 1\nRin src in 10k\nCin in 0 1p\n.ic v(in)=0",
        "40n",
    );
}

fn check_cmos_shoot_through(input: &str, stop: &str) {
    let dir = test_dir::create("emir-peak");
    fs::write(dir.join("r.dspf"), "R1 pad vdd 1 W=1u L=1u layer=M1\n").unwrap();
    // At 1 um width the peak limit is 1 uA. Only the peak can fail.
    fs::write(
        dir.join("l.toml"),
        "[M1]\navg=\"1 mA/um\"\nrms=\"1 mA/um\"\npeak=\"1 A/m\"\n",
    )
    .unwrap();
    // The thresholds overlap by only 0.1 mV.
    for (max_step, expected) in [("", "FAIL"), (" 0 1p", "FAIL")] {
        let deck = format!(
            "CMOS shoot-through
Vdd pad 0 1
{input}
Mn out in 0 0 n w=1u l=1u
Mp out in vdd vdd p w=1u l=1u
.model n nmos level=1 vto=0.49995 kp=3700
.model p pmos level=1 vto=-0.49995 kp=3700
.tran 1.01n {stop}{max_step}
.end
"
        );
        fs::write(dir.join("d.sp"), deck).unwrap();
        let report = run(
            &dir,
            &[
                "emir",
                "d.sp",
                "--parasitics",
                "r.dspf",
                "--limits",
                "l.toml",
                "--pad",
                "pad",
            ],
            false,
        );
        assert!(report.contains("\"time_resolved\":false"), "{report}");
        assert_eq!(
            report
                .matches(&format!("\"status\":\"{expected}\""))
                .count(),
            2,
            "{report}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

fn mock_heater() -> PathBuf {
    let dso = native::build_dir().join("et.osdi");
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_et.c"),
        &dso,
        &[],
    );
    dso
}

const HEATER: &str = "heater\nVc c 0 2\nN1 c 0 t dut\n.model dut et rth=1000\nRdie t 0 500";

#[test]
fn spectre_emir_uses_dc_for_the_wire_and_thermal_audit() {
    let dir = test_dir::create("emir-bias");
    fs::write(dir.join("wire.dspf"), "R1 vdd load 10 W=1u layer=M1\n").unwrap();
    fs::write(dir.join("metal.toml"), "[M1]\navg=\"2 mA/um\"\n").unwrap();
    fs::write(dir.join("load.scs"), "simulator lang=spectre
Vpad (vdd 0) vsource dc=1
Iload (load 0) isource dc=3m type=pulse val0=1m val1=5m delay=1n rise=0.2n fall=0.2n width=1n period=4n
op1 dc").unwrap();
    let check = |args: &[&str], code: i32| {
        let solve = |n| {
            run(
                &dir,
                &[args, &["--json", "--threads", n]].concat(),
                code == 0,
            )
        };
        let text = solve("1");
        assert_eq!(
            text,
            solve("4").replacen(r#""threads":4"#, r#""threads":1"#, 1)
        );
        let report = json::parse(&text);
        assert_eq!(report["exit_code"].number(), f64::from(code));
        report
    };
    let wire = [
        "emir",
        "load.scs",
        "--parasitics",
        "wire.dspf",
        "--pad",
        "vdd",
        "--limits",
        "metal.toml",
    ];
    for mode in [&[][..], &["--pdn-solver", "ldlt"], &["--pdn-solver", "amg"]] {
        let report = check(&[&wire[..], mode].concat(), 1);
        let segment = &report["summary"]["segments"].array()[0];
        assert_eq!(segment["status"].string(), "FAIL");
        assert!((segment["i_avg_a"].number() - 3e-3).abs() < 1e-12);
        assert!((segment["v_drop_v"].number() - 0.03).abs() < 1e-12);
    }

    let heater = mock_heater();
    fs::write(
        dir.join("heat.scs"),
        "simulator lang=spectre
Vc (c 0) vsource dc=2 type=pulse val0=1 val1=5 delay=1n rise=1n fall=1n width=1n period=9n
N1 (c 0 t) dut
model dut et rth=1000
Rdie (t 0) resistor r=500
op1 dc",
    )
    .unwrap();
    let report = check(
        &[
            "emir",
            "heat.scs",
            "--thermal-audit",
            "--osdi",
            heater.to_str().unwrap(),
        ],
        0,
    );
    let device = &report["summary"]["thermal"].array()[0];
    // The mock has G = 1 mS + 20 uS/K * delta_t and thermal conductance 3 mW/K.
    let power = 0.004 / (1. - 80e-6 / 0.003);
    assert!((device["p_elec_w"].number() - power).abs() < 1e-10);
    assert!((device["delta_t_k"].number() - power / 0.003).abs() < 1e-7);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn zero_heat_under_bias_disables_thermal_audit() {
    let dir = test_dir::create("emir-disabled");
    let dso = mock_heater();
    let args = [
        "emir",
        "d.sp",
        "--thermal-audit",
        "--osdi",
        dso.to_str().unwrap(),
    ];
    // The model draws 2 mA at 2 V but generates no heat at rth=0.
    let cold = HEATER.replace("rth=1000", "rth=0");
    fs::write(dir.join("d.sp"), format!("{cold}\n.end\n")).unwrap();
    let report = run(&dir, &args, false);
    assert!(report.contains("\"status\":\"UNKNOWN\""), "{report}");
    assert!(
        report.contains("\"status\":\"disabled\",\"delta_t_k\":null"),
        "{report}"
    );

    // Zero power alone does not establish that dissipation is disabled.
    let idle = HEATER.replace("Vc c 0 2", "Vc c 0 0");
    fs::write(dir.join("d.sp"), format!("{idle}\n.end\n")).unwrap();
    assert!(run(&dir, &args, true).contains("\"status\":\"modeled\""));
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn passing_thermal_audit_cannot_skip_wire_flags() {
    let dir = test_dir::create("emir-missing-rc");
    let dso = mock_heater();
    fs::write(dir.join("d.sp"), format!("{HEATER}\n.end\n")).unwrap();
    let args = [
        "emir",
        "--netlist",
        "d.sp",
        "--thermal-audit",
        "--osdi",
        dso.to_str().unwrap(),
    ];
    assert!(run(&dir, &args, true).contains("\"status\":\"PASS\""));
    for flags in [
        &["--limits", "missing.toml", "--pad", "bogus"][..],
        &["--limits", "missing.toml"],
        &["--pad", "bogus"],
        &["--ground", "0"],
        &["--rth-wire", "100"],
        &["--wire-rth", "100"],
        &["--tile-k", "0"],
        &["--tc1", "0"],
        &["--reduction", "none"],
        &["--peak-basis", "refined"],
    ] {
        let report = run(&dir, &[&args[..], flags].concat(), false);
        assert!(report.contains("\"status\":\"UNKNOWN\""), "{report}");
        assert!(report.contains("require --parasitics"), "{report}");
    }
    fs::remove_dir_all(dir).unwrap();
}

fn bundle(paths: &[&str]) -> Option<PathBuf> {
    let mut roots = vec![Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi")];
    if let Ok(p) = zams_cli::env_compat::osdi_dir(None) {
        roots.push(p);
    }
    for var in ["ZAMS_OSDI_DIR", "PDK_ROOT"] {
        if let Some(p) = std::env::var_os(var) {
            roots.push(p.into());
        }
    }
    roots.extend(
        [
            "/usr/local/share/pdk",
            "/usr/share/pdk",
            "/opt/pdk",
            "/opt/ihp-sg13g2",
        ]
        .map(PathBuf::from),
    );
    for root in roots {
        for sub in [
            "",
            "..",
            "osdi",
            "ihp-sg13g2/libs.tech/ngspice",
            "libs.tech/ngspice",
            "ihp-sg13g2/libs.tech/ngspice/osdi",
            "libs.tech/ngspice/osdi",
        ] {
            let base = root.join(sub);
            for path in paths {
                if let Ok(p) = zams_api::clean_canonicalize(&base.join(path)) {
                    return Some(p);
                }
                if let Some(example) = path.strip_prefix("pdk_models/examples/") {
                    let nested = fs::read_dir(base.join("pdk_models"))
                        .into_iter()
                        .flatten()
                        .flatten()
                        .map(|e| e.path().join("examples").join(example))
                        .filter(|p| p.is_file())
                        .min();
                    if nested.is_some() {
                        return nested;
                    }
                }
            }
        }
    }
    eprintln!("UNKNOWN optional model asset {paths:?}");
    None
}

#[test]
fn hbt_et_halves_error() {
    let dir = test_dir::create("hbt-et");
    let check = |dso: &Path, hot: &str, cold: &str, pin: f64, tol: f64| {
        let op = |deck: &str| {
            fs::write(dir.join("h.sp"), format!("{deck}\n.end\n")).unwrap();
            run(
                &dir,
                &[
                    "dc",
                    "h.sp",
                    "--osdi",
                    dso.to_str().unwrap(),
                    "--probe",
                    "i(vc)",
                ],
                true,
            )
            .lines()
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
        };
        let iso = (op(cold) - pin).abs();
        let et = (op(hot) - pin).abs();
        assert!(
            iso >= 10. * tol && et <= 0.5 * iso && et <= tol,
            "{dso:?} hot error {et}, cold error {iso}"
        );
    };
    let audit = |dso: &Path, deck: &str, status: &str| {
        fs::write(dir.join("h.sp"), format!("{deck}\n.end\n")).unwrap();
        let json = run(
            &dir,
            &[
                "emir",
                "h.sp",
                "--thermal-audit",
                "--osdi",
                dso.to_str().unwrap(),
            ],
            status == "modeled",
        );
        assert!(json.contains(&format!("\"status\":\"{status}\"")), "{json}");
        if matches!(status, "disabled" | "not modeled") {
            assert!(json.contains("\"delta_t_k\":null"));
        }
    };
    // ngspice 47 behavioral-source oracle at 2 V, I=V*(1m+20u*T),
    // P=V*I, 1k and 500 K/W in parallel. Always exercised.
    let dso = mock_heater();
    let heater = HEATER;
    check(
        &dso,
        heater,
        &heater.replace("0 t dut", "0 0 dut"),
        -2.0547945205479454e-3,
        1e-10,
    );
    audit(&dso, heater, "modeled");
    audit(&dso, &heater.replace("0 t dut", "0 0 dut"), "disabled");
    if let Some(psp) = bundle(&["psp103t.osdi"]) {
        audit(
            &psp,
            "PSP default heating\nVd d 0 1.2\nVg g 0 1\nN1 d g 0 0 t dut w=1u l=130n\n.model dut PSP103TVA\nRdie t 0 500",
            "disabled",
        );
    }
    audit(
        &dso,
        "MOS\nVd d 0 1\nM1 d d 0 0 n w=1u l=1u\n.model n nmos level=1",
        "not modeled",
    );
    let bias = "HBT\nVc c 0 1.2\nVb b 0 0.8\nN1 c b 0 0";
    // ngspice 47 pre_osdi, same 27 C core card and bias as v016_hbt_cert.
    if let Some(vbic) = bundle(&["vbic_1p3.osdi"]) {
        let core = include_str!("../../../../tests/real_circuits/sg13g2_lna/npn13g2.inc");
        let hot = format!("{bias} dut sw_et=1\n{core}");
        let cold = hot.replace("sw_et=1", "sw_et=0");
        check(&vbic, &hot, &cold, -1.4143200151135605e-4, 1e-9);
        audit(&vbic, &cold, "disabled");
        audit(&vbic, &hot, "modeled");
    }
    if let (Some(hi), Some(card)) = (
        bundle(&["hicumL2.osdi"]),
        bundle(&[
            "models/hicum2/examples_va.lib",
            "pdk_models/hicum2/Modelcards/examples_va.lib",
            "hicum2/Modelcards/examples_va.lib",
            "pdk_models/examples/hicum2/Modelcards/examples_va.lib",
        ]),
    ) {
        let text = fs::read_to_string(card).unwrap();
        let params = text
            .lines()
            .filter(|l| l.starts_with('+'))
            .collect::<Vec<_>>()
            .join("\n")
            .replace(" = ", "=");
        let cold = format!("{bias} t dut\n.model dut hicumL2va\n{params}");
        check(
            &hi,
            &cold.replace("flsh=0", "flsh=2"),
            &cold,
            -0.0017122203023944712,
            1e-9,
        );
        audit(&hi, &cold, "disabled");
        audit(&hi, &cold.replace("flsh=0", "flsh=1"), "partial");
    }
    fs::remove_dir_all(dir).unwrap();
}
