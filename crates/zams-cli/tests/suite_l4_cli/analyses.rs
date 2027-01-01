#[allow(unused_imports)]
use crate::json;
#[path = "../analysis/mc.rs"]
mod mc;

use std::f64::consts::TAU;
use std::process::{Command, Output};

fn run(analysis: &str, deck: &str, probe: &str, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/analysis"))
        .args([analysis, "--netlist", deck, "--probe", probe])
        .args(args)
        .output()
        .unwrap()
}

fn success(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} vs {expected}"
    );
}

// Compare the full result files, including rows beyond the console limit.
// The requested worker count is the only expected difference.
fn deterministic_deck(deck: &str, args: &[&str], exit: i32) -> json::Json {
    let dir = crate::test_dir::create("spice-analysis");
    std::fs::write(dir.join("test.sp"), deck).unwrap();
    let run = |threads: &str| {
        let file = format!("result-{threads}.json");
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .env("RAYON_NUM_THREADS", threads)
            .args(args)
            .args((!args.is_empty()).then_some("--netlist"))
            .args(["test.sp", "--threads", threads, "--json", "-o", &file])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(exit), "{out:?}");
        std::fs::read_to_string(dir.join(file)).unwrap()
    };
    let serial = run("1");
    let parallel = run("4");
    std::fs::remove_dir_all(dir).unwrap();
    assert!(parallel.contains(r#""threads":4}"#));
    assert_eq!(serial, crate::result::serial_provenance(&parallel));
    json::parse(&serial)
}

#[test]
fn issue_2040_cell_analysis_cards_do_not_change_the_top_level_grid() {
    fn only_run(report: &json::Json) -> &json::Json {
        let runs = report["runs"].array();
        assert_eq!(runs.len(), 1);
        &runs[0]
    }

    let tran = "Cell with a leftover test bench
V1 a 0 PULSE(0 1 1u 1u 1u 4u 20u)
.tran 0.1u 20u
X1 a o cell
.meas tran vavg avg v(o)
.meas tran vmin min v(o) from=6u
.subckt cell a b
R1 a b 1k
C1 b 0 1n
.tran 0.1u 7u
.ends
.end";
    // UIC also exercises startup collection during CLI specialization.
    for deck in [tran, &tran.replace("7u", "7u uic")] {
        let direct = deterministic_deck(deck, &[], 0);
        let run = only_run(&direct);
        assert_eq!(run["points"].number(), 201.);
        close(run["measurements"]["vavg"].number(), 0.25, 1e-6);
        close(run["measurements"]["vmin"].number(), 1.405e-6, 1e-9);
        let sim = deterministic_deck(deck, &["sim", "--probe", "v(o)"], 0);
        assert_eq!(only_run(&sim)["t_last"].number(), 20e-6);
    }

    let ac = "AC grid
V1 a 0 AC 1
.ac dec 2 1k 1meg
X1 a o cell
.meas ac g min vm(o)
.subckt cell a b
R1 a b 1k
C1 b 0 1n
.ac dec 1 1k 10k
.ends
.end";
    for args in [&[][..], &["ac", "--probe", "v(o)"]] {
        let report = deterministic_deck(ac, args, 0);
        let run = only_run(&report);
        assert_eq!(run["table"]["rows"].array().len(), 7);
        close(run["measurements"]["g"].number(), 1. / TAU.hypot(1.), 1e-14);
    }

    let dc = "DC grid
V1 a 0 0
.dc V1 0 2 1
X1 a o cell
.print dc v(o)
.subckt cell a b
Vref ref 0 0
R1 a b 1k
R2 b ref 1k
.dc Vref 0 1 1
.ends
.end";
    for deck in [dc, &dc.replace("Vref 0 1 1", "Vref list 0 1")] {
        for args in [&[][..], &["dc"]] {
            let report = deterministic_deck(deck, args, 0);
            let rows = only_run(&report)["table"]["rows"].array();
            assert_eq!(rows.len(), 3);
            assert_eq!([rows[2].at(0), rows[2].at(1)], [2., 1.]);
        }
    }
}

#[test]
fn issue_2041_param_does_not_substitute_a_measurement_from_another_plot_or_later_card() {
    let deck = |cards: &str| {
        format!(
            "Divider
.param vout=1.8
V1 a 0 {{vout}} AC 1
R1 a o 1k
R2 o 0 1k
.tran 1n 100n
{cards}
.end"
        )
    };
    let find = ".measure tran Vout find v(o) at=50n";
    let err = ".meas tran err param='vout-0.9'";
    let later = deck(&format!("{err}\n{find}"));
    let cross = deck(&format!(
        "{find}\n.ac lin 1 1k 1k\n.meas ac g find vm(o) at=1k\n.meas ac r param='g/vout'"
    ));
    let same_name =
        deck(".meas tran vout find v(o) at=50n\n.ac lin 1 1k 1k\n.meas ac vout param='vout'");
    let cross_param = same_name.replace("find v(o) at=50n", "param='0.9'");
    // The standalone reader also accepts '=' between name and operation.
    let equals = later.replace("Vout find", "Vout=find");
    for (input, args, earlier) in [
        (&later, &[][..], "tran"),
        (&equals, &["sim", "--probe", "v(o)"], "tran"),
        (&cross, &[], "ac"),
        (&same_name, &[], "ac"),
        (&cross_param, &[], "ac"),
    ] {
        let report = deterministic_deck(input, args, 3);
        let reason = report["diagnostics"].array()[0]["message"].string();
        assert!(
            reason.contains(&format!("requires an earlier {earlier} measurement vout")),
            "{reason}"
        );
    }
    let valid = deterministic_deck(&deck(&format!("{find}\n{err}")), &[], 0);
    close(
        valid["runs"].array()[0]["measurements"]["err"].number(),
        0.,
        1e-15,
    );
    let inactive = deterministic_deck(&deck(&format!("{err}\n.if 0\n{find}\n.endif")), &[], 0);
    close(
        inactive["runs"].array()[0]["measurements"]["err"].number(),
        0.9,
        1e-15,
    );
}

#[test]
fn issue_2041_param_can_read_the_deck_parameter_with_its_own_name() {
    let deck = "Supply
.param vdd=1.8
V1 a 0 {vdd}
R1 a 0 1k
.tran 1n 2n
.meas tran half param='vdd/2'
.meas tran vdd param='vdd'
.end";
    let report = deterministic_deck(deck, &[], 0);
    let values = &report["runs"].array()[0]["measurements"];
    assert_eq!(values["half"].number(), 0.9);
    assert_eq!(values["vdd"].number(), 1.8);

    // Once an earlier PARAM has produced a reading, it takes precedence.
    let prior = deck.replace(
        "vdd param='vdd'",
        "vdd param='1'\n.meas tran after param='vdd'",
    );
    let report = deterministic_deck(&prior, &[], 0);
    let values = &report["runs"].array()[0]["measurements"];
    assert_eq!(values["after"].number(), 1.);
}

#[test]
fn issue_2041_cell_measurements_shadow_parameters_only_in_their_instance() {
    let deck = "Local measurements
.param sample=9
V1 a 0 1.25
X1 a cell
.tran 1n 2n
.meas tran outside param='sample'
.subckt cell in
R1 in 0 1k
.meas tran Sample find v(in) at=1n
.meas tran twice param='2*sample'
.ends
.end";
    let report = deterministic_deck(deck, &[], 0);
    let values = &report["runs"].array()[0]["measurements"];
    assert_eq!(values["outside"].number(), 9.);
    assert_eq!(values["x1.twice"].number(), 2.5);

    let forward = deck.replace("R1 in 0 1k", "R1 in 0 1k\n.meas tran early param='sample'");
    let report = deterministic_deck(&forward, &[], 3);
    assert!(report["diagnostics"].array()[0]["message"]
        .string()
        .contains("requires an earlier tran measurement x1.sample"));
}

#[test]
fn issue_2041_alter_reserves_only_the_selected_measurements() {
    let deck = "Independent cases
.param sample=9
V1 a 0 1.25
R1 a 0 1k
.tran 1n 2n
.alter reading
.meas tran sample find v(a) at=1n
.meas tran result param='sample'
.alter parameter
.meas tran result param='sample'
.end";
    let report = deterministic_deck(deck, &[], 0);
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 3);
    assert_eq!(runs[1]["measurements"]["result"].number(), 1.25);
    assert_eq!(runs[2]["measurements"]["result"].number(), 9.);
}

#[test]
fn issue_2041_op_supplies_dc_measurements_only_without_a_sweep() {
    let deck = "Operating point
V1 a 0 1.25
R1 a 0 1k
.op
.meas dc sample find v(a) at=0
.end";
    let report = deterministic_deck(deck, &[], 0);
    let op = &report["runs"].array()[0];
    assert_eq!(op["analysis"].string(), "op");
    assert_eq!(op["measurements"]["sample"].number(), 1.25);

    let swept = deterministic_deck(&deck.replace(".op", ".op\n.dc V1 0 1 1"), &[], 0);
    let runs = swept["runs"].array();
    assert!(matches!(&runs[0]["measurements"], json::Json::Object(m) if m.is_empty()));
    assert_eq!(runs[1]["measurements"]["sample"].number(), 0.);
}

#[test]
fn issue_2042_numeric_vector_substitution_reads_the_node() {
    let deck = "Numeric node
V1 5 0 3.25
R1 5 0 1k
V2 3v3 0 2.75
V3 5v 0 4.5
V9 z 0 0
Rz z 0 1k
.control
op
echo $&5 $&5[0] $&v(5)
echo $&3v3 $&3v3[0] $&5v
if $&5 > 4
  echo above
else
  echo below
end
alter v9 = $&5
op
print v(z)
.endc
.end";
    let report = deterministic_deck(deck, &[], 0);
    let text = report["summary"]["console"].string();
    assert!(
        text.starts_with("3.25 3.25 3.25\n2.75 2.75 4.5\nbelow\n"),
        "{text}"
    );
    assert_eq!(
        report["runs"].array()[1]["table"]["rows"].array()[0].at(1),
        3.25
    );
    let missing = deterministic_deck(&deck.replace("$&5", "$&99"), &[], 3);
    assert!(missing["diagnostics"].array()[0]["message"]
        .string()
        .contains("unknown vector"));
}

#[test]
fn issue_2073_control_accepts_quoted_probe_arguments() {
    let deck = r#"Quoted probes
V1 /net 0 3.25
R1 /net 0 1k
.control
op
let z = v("/net")*2
print z v("/net") op1.v("/net","0") i("V1")
.endc
.end"#;
    let report = deterministic_deck(deck, &[], 0);
    let console = report["summary"]["console"].string();
    let values: Vec<f64> = console
        .lines()
        .map(|line| line.split_once(" = ").unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(&values[..3], &[6.5, 3.25, 3.25]);
    close(values[3], -0.00325, 1e-15);
}

#[test]
fn issue_2043_dc_units_apply_only_to_values_on_both_axes() {
    for name in ["V:5V", "V#5V", "V:5ohm"] {
        let short = &name[..3];
        let deck = format!(
            "Two supplies
{short} a 0 5
R1 a 0 1k
{name} b 0 5
R2 b 0 1k
.dc {name} 1V 2V 1V
.print dc v(a) v(b)
.end"
        );
        let report = deterministic_deck(&deck, &["dc"], 0);
        let rows = report["runs"].array()[0]["table"]["rows"].array();
        assert_eq!(rows.len(), 2);
        for (row, value) in rows.iter().zip([1., 2.]) {
            assert_eq!([row.at(1), row.at(2)], [5., value]);
        }
    }
    let nested = deterministic_deck(
        "Nested supplies
V:5V a 0 5
V#5V b 0 5
.dc V:5V 0V + 1V 2V 1V V#5V 3V 4V 1V
.print dc v(a) v(b)
.end",
        &["dc"],
        0,
    );
    let rows = nested["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows.len(), 4);
    for row in rows {
        assert_eq!([row.at(2), row.at(3)], [row.at(1), row.at(0)]);
    }
}

#[test]
fn dc_operating_point_and_sweep_follow_the_deck() {
    let op = success(run("dc", "rc.sp", "V(OUT)", &[]));
    assert_eq!(op, "v(out)\n2\n");
    let output = success(run("dc", "divider.sp", "i(Vbias)", &["--json"]));
    let data = json::parse(&output);
    let data = &data["runs"].array()[0]["table"];
    assert_eq!(data["columns"].array()[1]["name"].string(), "i(vbias)");
    let rows = data["rows"].array();
    assert_eq!(rows.len(), 5);
    for (row, source) in rows.iter().zip([0.3, 0.2, 0.1, 0., -0.1]) {
        close(row.at(0), source, 1e-15);
        close(row.at(1), -source / 3000., 1e-15);
    }
    assert_eq!(rows.last().unwrap().at(0), -0.1);

    // The override stops at 0.9, the last grid point in range.
    let csv = success(run(
        "dc",
        "divider.sp",
        "v(out)",
        &[
            "--source", "VBIAS", "--start", "0", "--stop", "1", "--step", "0.3",
        ],
    ));
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("source_value,v(out)"));
    let rows: Vec<_> = lines.map(|s| s.split_once(',').unwrap()).collect();
    assert_eq!(rows.len(), 4);
    for ((input, out), source) in rows.iter().zip([0., 0.3, 0.6, 0.9]) {
        close(input.parse().unwrap(), source, 1e-15);
        close(out.parse().unwrap(), source * 2. / 3., 1e-12);
    }
}

#[test]
fn ac_complex_response_matches_an_rc_low_pass() {
    for (scale, middle) in [("lin", 505.), ("log", 100.)] {
        let output = success(run(
            "ac",
            "rc.sp",
            "v(out)",
            &[
                "--source", "Vin", "--start", "10", "--stop", "1000", "--points", "3", "--scale",
                scale, "--json",
            ],
        ));
        let data = crate::table(&output);
        assert_eq!(
            data["columns"]
                .array()
                .iter()
                .map(|s| s["name"].string())
                .collect::<Vec<_>>(),
            [
                "frequency_hz",
                "real(v(out))",
                "imag(v(out))",
                "magnitude",
                "phase_deg"
            ]
        );
        let rows = data["rows"].array();
        assert_eq!(rows.len(), 3);
        for (row, f) in rows.iter().zip([10., middle, 1000.]) {
            let wrc = TAU * f * 1e-3;
            close(row.at(0), f, 1e-12);
            close(row.at(1), 1. / (1. + wrc * wrc), 1e-12);
            close(row.at(2), -wrc / (1. + wrc * wrc), 1e-12);
            close(row.at(3), 1. / wrc.hypot(1.), 1e-12);
            close(row.at(4), -wrc.atan().to_degrees(), 1e-9);
        }
    }
}

#[test]
fn ac_linearizes_the_diode_at_its_solved_bias() {
    let csv = success(run(
        "ac",
        "diode.sp",
        "v(out)",
        &["--source", "Itest", "--start", "1"],
    ));
    let mut lines = csv.lines();
    assert_eq!(
        lines.next(),
        Some("frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg")
    );
    let row: Vec<f64> = lines
        .next()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(row.len(), 5);
    // A unit AC sink sees minus the diode's differential resistance.
    close(row[1], -0.025 / (1e-3 + 1e-12), 1e-6);
    close(row[2], 0., 1e-12);
    assert!(lines.next().is_none());
}

#[test]
fn mc_replays_the_seed_and_solves_every_draw() {
    let sample = |seed, sigma, format| {
        let mut args = vec![
            "--source", "Vbias", "--mean", "0.75", "--sigma", sigma, "--runs", "8", "--seed", seed,
        ];
        if format == "json" {
            args.push("--json");
        }
        success(run("mc", "divider.sp", "v(out)", &args))
    };
    let first = sample("123", "0.05", "json");
    assert_eq!(first, sample("123", "0.05", "json"));
    let explicit = run(
        "mc",
        "divider.sp",
        "v(out)",
        &[
            "--analysis",
            "op",
            "--source",
            "Vbias",
            "--mean",
            "0.75",
            "--sigma",
            "0.05",
            "--runs",
            "8",
            "--seed",
            "123",
            "--json",
            "--jobs",
            "auto",
        ],
    );
    assert_eq!(first, success(explicit));
    assert_ne!(first, sample("124", "0.05", "json"));
    let data = crate::table(&first);
    let rows = data["rows"].array();
    assert_eq!(rows.len(), 8);
    assert!(rows.windows(2).any(|w| w[0].at(1) != w[1].at(1)));
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.at(0), i as f64);
        close(row.at(2), row.at(1) * 2. / 3., 1e-12);
    }
    let csv = sample("0", "0", "csv");
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("run,source_value,v(out)"));
    for i in 0..8 {
        assert_eq!(lines.next().unwrap(), format!("{i},0.75,0.5"));
    }
    assert!(lines.next().is_none());
}

#[test]
fn controlled_switch_settles_for_dc_ac_and_mc() {
    let run_switch = |analysis, args: &[&str]| {
        let output = success(run(analysis, "switch.sp", "v(out)", args));
        output
            .lines()
            .skip(1)
            .map(|row| {
                row.split(',')
                    .map(|v| v.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let on = 1000. / 1001.;
    let off = 1000. / 1_001_000.;
    close(run_switch("dc", &[])[0][0], on, 1e-12);
    close(
        run_switch("ac", &["--source", "Vrail", "--start", "1"])[0][1],
        on,
        1e-12,
    );
    let rows = run_switch(
        "mc",
        &[
            "--source", "Vgate", "--mean", "1", "--sigma", "0", "--runs", "2",
        ],
    );
    assert_eq!(rows.len(), 2);
    for row in rows {
        close(row[2], on, 1e-12);
    }
    let rows = run_switch(
        "dc",
        &[
            "--source", "Vgate", "--start", "1", "--stop", "0", "--step", "-0.25",
        ],
    );
    assert_eq!(rows.len(), 5);
    // On the way down the contact stays closed through the deadband.
    for (row, expected) in rows.iter().zip([on, on, on, on, off]) {
        close(row[1], expected, 1e-12);
    }
}

#[test]
fn errors_exit_nonzero_with_clean_stdout() {
    for (analysis, probe, args, diagnostic) in [
        ("dc", "v(no_such_node)", vec![], "unknown probe"),
        (
            "mc",
            "v(no_such_node)",
            vec!["--analysis", "dc", "--runs", "2"],
            "unknown probe",
        ),
        ("dc", "v(out)", vec!["--step", "0.1"], "missing --source"),
        (
            "dc",
            "v(out)",
            vec![
                "--source", "Vin", "--start", "0", "--stop", "1", "--step", "-1",
            ],
            "invalid DC sweep",
        ),
        (
            "ac",
            "v(out)",
            vec!["--source", "R1", "--start", "1"],
            "unknown independent source",
        ),
        (
            "ac",
            "v(out)",
            vec!["--source", "Vin", "--start", "nan"],
            "finite number",
        ),
        (
            "ac",
            "v(out)",
            vec![
                "--source", "Vin", "--start", "1", "--stop", "10", "--points", "1",
            ],
            "AC requires",
        ),
        (
            "mc",
            "v(out)",
            vec![
                "--source", "Vin", "--mean", "0", "--sigma", "-1", "--runs", "1",
            ],
            "--sigma",
        ),
        (
            "mc",
            "v(out)",
            vec![
                "--source", "Vin", "--mean", "0", "--sigma", "0", "--runs", "0",
            ],
            "--runs",
        ),
        ("dc", "v(out)", vec!["--format", "yaml"], "--format"),
    ] {
        let output = run(analysis, "rc.sp", probe, &args);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && stderr.contains(diagnostic),
            "{stderr}"
        );
        assert!(output.stdout.is_empty(), "{:?}", output.stdout);
    }
}

fn sim_report(deck: &str) -> json::Json {
    let output = success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/analysis"))
            .args(["sim", "--netlist", deck, "--json"])
            .output()
            .unwrap(),
    );
    json::parse(&output)
}

#[test]
fn issue_1547_meyer_histories_start_at_the_clamped_dc_bias() {
    let stage = "* gate IC
Vdd dd 0 3.3
R1 dd b 100k
R4 b 0 30k
M3 out b s1 0 nn w=40u l=2u
Rs s1 0 5.4k
Rd dd out 20k
.ic v(b)=0.9
.tran 100n 300n 0 100n";
    let ota = "* output IC
Vdd dd 0 3.3
Vp ip 0 1.6
Vn in 0 1.6
M1 x ip t 0 nn w=20u l=1u
M2 out in t 0 nn w=20u l=1u
M3 x x dd dd pp w=20u l=1u
M4 out x dd dd pp w=20u l=1u
M5 t bn 0 0 nn w=10u l=2u
M6 bn bn 0 0 nn w=10u l=2u
Ib dd bn 20u
CL out 0 1p
.model pp pmos(level=1 vto=-0.6 kp=40u lambda=0.05 tox=8n)
.ic v(out)=1
.tran 10n 300n 0 1n";
    // ngspice-47 reference voltages at 20 ns and 200 ns.
    for (stage, early, late) in [(stage, 2.82244, 2.82221), (ota, 1.08738, 1.32492)] {
        let deck = format!(
            "{stage}
.model nn nmos(level=1 vto=0.5 kp=120u lambda=0.05 tox=8n)
.meas tran v20 find v(out) at=20n
.meas tran v200 find v(out) at=200n
.end"
        );
        let report = deterministic_deck(&deck, &["sim", "--probe", "v(out)"], 0);
        let m = &report["runs"].array()[0]["measurements"];
        close(m["v20"].number(), early, 5e-4);
        close(m["v200"].number(), late, 5e-4);
    }
}

#[test]
fn swept_rc_measurements_match_charge_decay_and_restart_each_corner() {
    let report = sim_report("k4_rc.sp");
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 6);
    for (i, run) in runs.iter().enumerate() {
        let r = [1000., 2000., 1000.][i / 2];
        let temp = [-20., 80.][i % 2];
        assert_eq!(run["coordinates"]["resistance"].number(), r);
        assert_eq!(run["coordinates"]["temp"].number(), temp);
        assert_eq!(run["index"].number(), i as f64);
        let tau = r * 1e-6;
        let initial = 1. + temp / 100.;
        let voltage = |t: f64| initial * (-t / tau).exp();
        let (a, b) = (133e-6, 2119e-6);
        let m = &run["measurements"];
        close(m["interval"].number(), tau * 2_f64.ln(), 5e-9);
        close(m["area"].number(), tau * (voltage(a) - voltage(b)), 5e-9);
        close(
            m["effective"].number(),
            (tau * (voltage(a).powi(2) - voltage(b).powi(2)) / (2. * (b - a))).sqrt(),
            3e-6,
        );
        close(m["slope"].number(), -voltage(712.5e-6) / tau, 1.);
        if i >= 4 {
            for name in ["interval", "area", "effective", "slope"] {
                assert_eq!(m[name].number(), runs[i - 4]["measurements"][name].number());
            }
        }
    }
}

#[test]
fn critically_damped_rlc_matches_forced_response_and_slew() {
    let report = sim_report("k4_rlc.sp");
    let m = &report["runs"].array()[0]["measurements"];
    close(m["final_cross"].number(), 5. * TAU / 12. - 0.1, 1e-6);
    let t = 2.075_f64;
    close(
        m["gain"].number(),
        0.5 * ((1. + t) * (-t).exp() - t.cos()),
        2e-6,
    );
    let derivative = |t: f64| 0.5 * (t.sin() - t * (-t).exp());
    close(m["slew"].number(), derivative(t), 0.0004);
    close(m["slew_when"].number(), derivative(TAU / 12.), 0.0004);
}

#[test]
fn parallel_rc_branch_currents_follow_analytic_source_derivatives() {
    let report = sim_report("k4_modulated.sp");
    let t = 0.211 - 0.013;
    let (m, dm) = (TAU * t).sin_cos();
    let (s, c) = (5. * TAU * t).sin_cos();
    let (fm, dfm) = (5. * TAU * t + 0.7 * m).sin_cos();
    let up = (-t / 0.1).exp();
    let down = (-(0.211_f64 - 0.17) / 0.2).exp();
    for (name, value, slope) in [
        ("fm", fm, dfm * TAU * (5. + 0.7 * dm)),
        (
            "am",
            (1. + 0.5 * m) * s,
            TAU * (0.5 * dm * s + 5. * (1. + 0.5 * m) * c),
        ),
        ("ex", down - up, up / 0.1 - down / 0.2),
    ] {
        close(
            report["runs"].array()[0]["measurements"][name].number(),
            -value / 2. - 0.02 * slope,
            5e-5,
        );
    }
}

#[test]
fn dcmatch_correlated_and_sg13g2() {
    let oracle = zams_cli::env_compat::osdi_dir(None).unwrap();
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/dcmatch.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(oracle)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    eprint!("{}", String::from_utf8_lossy(&out.stdout));
}

#[test]
fn acmatch_rc_cancellation_and_mc() {
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-B", "-E", "-s"])
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/acmatch.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/acmatch.scs"))
        .output()
        .unwrap();
    eprint!("{}", success(out));
}

#[test]
fn tranmatch_stbmatch_and_acmatch_ratios_sg13g2() {
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-B", "-E", "-s"])
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/mismatch.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(zams_cli::env_compat::osdi_dir(None).unwrap())
        .output()
        .unwrap();
    eprint!("{}", success(out));
}

#[test]
fn hbmatch_correlated_and_sg13g2_mc_ngspice() {
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-B", "-E", "-s"])
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/hbmatch.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(zams_cli::env_compat::osdi_dir(None).unwrap())
        .output()
        .unwrap();
    eprint!("{}", success(out));
}

#[test]
fn screening_exports_are_bit_exact_at_one_and_twenty_threads() {
    let out = Command::new(if cfg!(windows) { "python" } else { "python3" })
        .args(["-I", "-B"])
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/analysis/screening.py"
        ))
        .arg(env!("CARGO_BIN_EXE_zams"))
        .output()
        .unwrap();
    success(out);
}

#[test]
fn raw_output_keeps_analysis_reports_and_rejects_conflicting_paths() {
    let dir = crate::test_dir::create("raw cli");
    let path = dir.join("result.raw");
    let raw = path.to_str().unwrap();
    for (cmd, deck, extra) in [
        ("dc", "divider.sp", &[][..]),
        ("ac", "rc.sp", &["--source", "Vin", "--start", "100"][..]),
    ] {
        let args = [&["--json"][..], extra].concat();
        let expected = success(run(cmd, deck, "v(out)", &args));
        let actual = success(run(
            cmd,
            deck,
            "v(out)",
            &[&args[..], &["--raw-out", raw]].concat(),
        ));
        {
            // The result also records the newly published RAW artifact.
            assert_eq!(
                actual.split_once(r#","artifacts":"#).unwrap().0,
                expected.split_once(r#","artifacts":"#).unwrap().0
            );
            let report = json::parse(&actual);
            assert_eq!(report["artifacts"].array().len(), 1);
        }
        assert!(std::fs::read(&path).unwrap().starts_with(b"Title: "));
    }
    let input = dir.join("input.sp");
    let deck = "test\nVin in 0 1 ac 1\nR1 in out 1k\nR2 out 0 1k\n.dc Vin 0 1 1\n.ac lin 3 10 100\n.tran 1u 3u\n.end\n";
    std::fs::write(&input, deck).unwrap();
    let name = input.to_str().unwrap();
    let original = std::fs::read(&path).unwrap();
    for cmd in ["sim", "ac", "dc"] {
        for args in [
            &["--raw-ascii"][..],
            &["--raw-out", name],
            &["--raw-out", raw, "--raw-out", raw],
        ] {
            let output = run(cmd, name, "v(out)", args);
            assert!(
                !output.status.success() && output.stdout.is_empty(),
                "{output:?}"
            );
            assert_eq!(std::fs::read_to_string(&input).unwrap(), deck);
        }
        let output = run(cmd, name, "v(out),V(OUT)", &["--raw-out", raw]);
        assert!(!output.status.success(), "{output:?}");
        assert!(String::from_utf8_lossy(&output.stderr).contains("ambiguous RAW"));
    }
    let output = run(
        "sim",
        name,
        "v(out)",
        &["--raw-out", raw, "--wave-out", raw],
    );
    assert!(!output.status.success());
    assert_eq!(std::fs::read(&path).unwrap(), original);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn control_wrdata_without_raw_repeats_scales_and_preserves_vector_order() {
    let dir = crate::test_dir::create("control wrdata");
    let invoke = |cmd: &str, args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([cmd, "--netlist", "input.sp"])
            .args(args)
            .output()
            .unwrap()
    };
    for (cmd, analysis) in [
        ("sim", "tran 1u 4u"),
        ("dc", "dc Vin 0 1 0.25"),
        ("ac", "ac lin 5 10 1000"),
    ] {
        let deck = format!(
            "test
Vin in 0 1 ac 1
R1 in out 1k
R2 out 0 2k
C1 out 0 1n
.control
{analysis}
wrdata out.dat v(out) i(Vin) v(in,out)
quit
.endc
.end"
        );
        std::fs::write(dir.join("input.sp"), deck).unwrap();
        let file = dir.join("out.dat");
        success(invoke(cmd, &["--probe", "v(out)"]));
        assert!(!file.exists());
        let mut reference = None;
        for threads in ["1", "20"] {
            success(invoke(cmd, &["--threads", threads]));
            let data = std::fs::read_to_string(&file).unwrap();
            std::fs::remove_file(&file).unwrap();
            assert_eq!(reference.get_or_insert_with(|| data.clone()), &data);
            assert_eq!(data.lines().count(), 5);
            for line in data.lines() {
                let row: Vec<f64> = line
                    .split_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect();
                let width = if cmd == "ac" { 3 } else { 2 };
                assert_eq!(row.len(), 3 * width);
                assert_eq!(row[0].to_bits(), row[width].to_bits());
                assert_eq!(row[0].to_bits(), row[2 * width].to_bits());
                close(row[width + 1], -row[2 * width + 1] / 1000., 1e-12);
                close(
                    row[1] + row[2 * width + 1],
                    if cmd == "dc" { row[0] } else { 1. },
                    1e-12,
                );
                if cmd == "ac" {
                    close(row[2], -row[8], 1e-12);
                    assert!(row[2] < 0.);
                }
            }
        }
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn control_outputs_are_staged_and_protect_inputs_on_all_three_commands() {
    let dir = crate::test_dir::create("control staging");
    let raw = dir.join("prior.raw");
    let path = dir.join("deck.sp");
    std::fs::write(&raw, "old result").unwrap();
    for cmd in ["sim", "dc", "ac"] {
        for bad in [
            "wrdata deck.sp v(out)",
            "wrdata ./prior.raw v(out)",
            "wrdata bad.dat v(missing)",
        ] {
            let deck = format!(
                "test
Vin out 0 1 ac 1
R1 out 0 1k
.dc Vin 0 1 1
.ac lin 3 10 100
.tran 1u 3u
.control
run
write prior.raw
{bad}
.endc
.end"
            );
            std::fs::write(&path, &deck).unwrap();
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&dir)
                .args([cmd, "--netlist", "deck.sp"])
                .output()
                .unwrap();
            assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
            assert_eq!(std::fs::read_to_string(&path).unwrap(), deck);
            assert_eq!(std::fs::read_to_string(&raw).unwrap(), "old result");
            assert!(!dir.join("bad.dat").exists());
        }
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn control_op_wrdata_uses_the_circuit_scale_even_for_a_single_current() {
    let dir = crate::test_dir::create("control op");
    std::fs::write(
        dir.join("bias.sp"),
        "bias
Vin in 0 2
R1 in 0 1k
.control
set wr_vecnames
op
wrdata bias.dat i(Vin)
.endc
.end",
    )
    .unwrap();
    success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["dc", "--netlist", "bias.sp"])
            .output()
            .unwrap(),
    );
    let text = std::fs::read_to_string(dir.join("bias.dat")).unwrap();
    let mut rows = text.lines();
    assert_eq!(rows.next(), Some("in i(Vin)"));
    let row = rows
        .next()
        .unwrap()
        .split_whitespace()
        .map(|v| v.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(row[0], 2.);
    close(row[1], -0.002, 1e-14);
    assert!(rows.next().is_none());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn control_write_and_wrdata_check_deck_boundary_and_inputs_before_publication() {
    use std::fs;
    let dir = crate::test_dir::create("control outputs");
    let root = dir.join("deck");
    fs::create_dir_all(root.join("results")).unwrap();
    let input = root.join("input.sp");
    let include = root.join("load.raw");
    let load = "R1 out 0 1k\n";
    fs::write(&include, load).unwrap();
    let report = dir.join("cli.raw");
    let invoke = |cmd: &str, overridden: bool| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        command
            .current_dir(&root)
            .args([cmd, "--netlist"])
            .arg(&input);
        if overridden {
            command
                .current_dir(&dir)
                .args(["--probe", "v(out)", "--raw-out", "cli.raw"]);
        }
        command.output().unwrap()
    };
    let deck = |header: &str, request: &str| {
        format!("{header}\nV1 out 0 1 ac 1\n.include load.raw\n.tran 1n 2n\n.ac lin 2 1 2\n.control\nrun\n{request}\n.endc\n.end\n")
    };
    let absolute = format!("write \"{}\"", report.display());
    let invalid = "(expected a relative output path without parent traversal)";
    let overwrite = "output would overwrite input";
    let requests = [
        (absolute.as_str(), invalid),
        ("write ../escape.raw", invalid),
        ("write /* before path */ ../escape.raw", invalid),
        ("wrdata \"../escape file\" v(out)", invalid),
        ("write results/../load.raw", invalid),
        ("wrdata input.sp v(out)", overwrite),
        ("write ./load.raw", overwrite),
        ("WrDaTa \\\n+ load.raw v(out)", overwrite),
    ];
    #[cfg(unix)]
    let requests = {
        use std::os::unix::fs::symlink;
        symlink(&dir, root.join("results/link")).unwrap();
        symlink(&input, root.join("alias.raw")).unwrap();
        symlink(&report, root.join("external.raw")).unwrap();
        symlink(dir.join("missing"), root.join("dangling")).unwrap();
        fs::hard_link(&include, root.join("hardlink.raw")).unwrap();
        let outside = "output outside the allowed directory";
        let mut requests = requests.to_vec();
        requests.extend([
            ("write results/link/new.raw", outside),
            ("wrdata results/link/escape v(out)", outside),
            ("write alias.raw", overwrite),
            ("write external.raw", outside),
            ("wrdata dangling v(out)", "output must be a regular file"),
            (
                "write hardlink.raw",
                "hard-linked output could overwrite input",
            ),
        ]);
        requests
    };
    for (header, overridden) in [
        ("test", true),
        ("simulator lang=spice", true),
        ("test", false),
    ] {
        for cmd in ["sim", "dc", "ac"] {
            fs::write(&report, "previous").unwrap();
            for &(request, reason) in &requests {
                let source = deck(header, request);
                fs::write(&input, &source).unwrap();
                let output = invoke(cmd, overridden);
                let error = String::from_utf8_lossy(&output.stderr);
                assert!(
                    !output.status.success() && error.trim_end().ends_with(reason),
                    "{cmd} {request}: {error}"
                );
                assert_eq!(fs::read_to_string(&input).unwrap(), source);
                assert_eq!(fs::read_to_string(&include).unwrap(), load);
                assert_eq!(fs::read_to_string(&report).unwrap(), "previous");
            }
            let mut valid =
                String::from("write\nwrite \"results/ok file.raw\"\nwrdata results/ok.dat v(out)");
            if overridden {
                #[cfg(unix)]
                {
                    fs::write(&input, deck(header, "write results/link/missing/out.raw")).unwrap();
                    let output = invoke(cmd, true);
                    let error = String::from_utf8_lossy(&output.stderr);
                    assert!(
                        !output.status.success()
                            && error
                                .trim_end()
                                .ends_with("output outside the allowed directory"),
                        "{cmd}: {error}"
                    );
                }
                valid.push_str("\nwrite missing/subdir/out.raw");
            }
            fs::write(&input, deck(header, &valid)).unwrap();
            success(invoke(cmd, overridden));
            let raw = root.join("results/ok file.raw");
            let data = root.join("results/ok.dat");
            if overridden {
                assert!(fs::read(&report).unwrap().starts_with(b"Title: "));
                assert!(!raw.exists() && !data.exists() && !root.join("missing").exists());
            } else {
                assert!(fs::read(&raw).unwrap().starts_with(b"Title: "));
                assert!(!fs::read(&data).unwrap().is_empty());
                fs::remove_file(raw).unwrap();
                fs::remove_file(data).unwrap();
            }
        }
    }
    for file in ["escape.raw", "escape file", "new.raw", "escape", "missing"] {
        assert!(!dir.join(file).exists());
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn control_destination_cannot_replace_an_input_selected_at_a_later_point() {
    use std::fs;
    let dir = crate::test_dir::create("control deferred input");
    let input = dir.join("input.sp");
    let late = dir.join("late.raw");
    let load = "R2 out 0 2k\n";
    fs::write(&late, load).unwrap();
    fs::write(
        dir.join("commands.inc"),
        ".control\nrun\nwrite late.raw v(out)\n.endc",
    )
    .unwrap();
    fs::write(
        &input,
        "delayed input\nV1 out 0 1 ac 1\nR1 out 0 1k\n.tran 1n 2n\n.ac lin 2 1 2\n.step param enabled list 0 1\n.if enabled\n.include late.raw\n.endif\n.include commands.inc\n.end",
    )
    .unwrap();
    for cmd in ["sim", "dc", "ac"] {
        for args in [&[][..], &["--probe", "v(out)"]] {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&dir)
                .args([cmd, "--netlist", "input.sp"])
                .args(args)
                .output()
                .unwrap();
            let err = String::from_utf8_lossy(&out.stderr);
            let expected = format!(
                "output would overwrite input {}",
                zams_api::clean_canonicalize(&late).unwrap().display()
            );
            assert!(
                !out.status.success() && err.trim_end().ends_with(&expected),
                "{cmd} {args:?}: {err}"
            );
            assert_eq!(fs::read_to_string(&late).unwrap(), load);
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn control_transient_runs_with_alter_fail_before_replacing_any_output() {
    use std::fs;
    let dir = crate::test_dir::create("control transient alter");
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["sim", "--netlist", "deck.sp"])
            .args(args)
            .output()
            .unwrap()
    };
    fs::write(dir.join("first.raw"), "prior result").unwrap();
    fs::write(
        dir.join("deck.sp"),
        "transient cases
V1 out 0 1
R1 out 0 1k
.tran 1u 2u
.control
run
write first.raw
tran 1u 3u
wrdata second.dat v(out)
tran 1u 4u
write third.raw
.endc
.ALTER changed
V1 out 0 2
.end",
    )
    .unwrap();
    let output = run(&[]);
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(
        !output.status.success() && output.stdout.is_empty(),
        "{output:?}"
    );
    assert!(
        error.contains(".control") && error.contains(".alter"),
        "{error}"
    );
    // An explicit destination doesn't route by control run.
    success(run(&["--raw-out", "all.raw"]));
    assert!(fs::metadata(dir.join("all.raw")).unwrap().len() > 0);
    assert_eq!(
        fs::read_to_string(dir.join("first.raw")).unwrap(),
        "prior result"
    );
    assert!(!dir.join("second.dat").exists());
    assert!(!dir.join("third.raw").exists());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn ac_default_raw_keeps_json_phasors_aligned_when_a_branch_appears() {
    use std::fs;
    let dir = crate::test_dir::create("ac raw branches");
    fs::write(
        dir.join("deck.sp"),
        "branch currents
.option savecurrents
V1 a 0 ac 1
R1 a 0 1k
.ac lin 1 10 10
.alter expanded
V2 b 0 ac 2
R2 b 0 1k
.end",
    )
    .unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "ac",
                "--netlist",
                "deck.sp",
                "--json",
                "--raw-out",
                "ac.raw",
            ])
            .args(args)
            .output()
            .unwrap()
    };
    let report = success(run(&[]));
    assert!(
        report.contains(r#""name":"magnitude(i(v1))""#)
            && report.contains(r#""name":"phase_deg(i(v1))""#),
        "{report}"
    );
    assert!(!report.contains(r#""magnitude""#), "{report}");
    assert!(report.contains(",null,null,null,null]"), "{report}");
    let path = dir.join("ac.raw");
    let prior = fs::read(&path).unwrap();
    assert!(!prior.is_empty());
    // Explicit probes must still resolve at every point.
    let output = run(&["--probe", "i(v2)"]);
    assert_eq!(output.status.code(), Some(3));
    let failure = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    assert_eq!(failure["exit_code"].number(), 3.);
    assert!(failure["runs"].array().is_empty());
    assert!(failure["diagnostics"].array()[0]["message"]
        .string()
        .contains("unknown probe i(v2)"));
    assert_eq!(fs::read(path).unwrap(), prior);
    fs::remove_dir_all(dir).unwrap();
}
