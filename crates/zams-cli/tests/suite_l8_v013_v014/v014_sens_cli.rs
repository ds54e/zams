use std::{
    fs,
    process::{Command, Output},
};
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/result.rs"]
mod result;
use zams_solve::{parse_netlist, Config, Method, Simulator};

#[path = "../support/test_dir.rs"]
mod test_dir;

const VALUES: [f64; 5] = [0.75, 700., 0.4e-12, 1200., 0.6e-12];
const NAMES: [&str; 5] = ["vbias.dc", "r1", "c1", "r2", "c2"];

fn ladder([v, r1, c1, r2, c2]: [f64; 5]) -> String {
    format!(
        "* RC ladder with initial bias and ramp current
Vbias in 0 {v}
Iin 0 mid PWL(0 0 2n 0.6m)
R1 in mid {r1}
C1 mid 0 {c1}
R2 mid out {r2}
C2 out 0 {c2}"
    )
}

fn deck() -> String {
    format!(
        "{}
.tran 62.5p 2n
.options method=trbdf2 reltol=1e-10 vntol=1e-13
.sens V(out)
.end",
        ladder(VALUES)
    )
}

fn run(src: &str, args: &[&str]) -> Output {
    run_analysis("sens", src, args)
}

fn run_analysis(command: &str, src: &str, args: &[&str]) -> Output {
    let dir = test_dir::create("zams-sens");
    fs::write(dir.join("test.sp"), src).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args([command, "--netlist", "test.sp"])
        .args(args)
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    result
}

fn success(src: &str, args: &[&str]) -> String {
    let out = run(src, args);
    assert!(
        out.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

// Independently resolve the forward finite differences on a fine uniform mesh.
fn terminal(p: [f64; 5]) -> f64 {
    terminal_voltage(&ladder(p))
}

fn terminal_voltage(src: &str) -> f64 {
    let c = parse_netlist(src).unwrap();
    let out = c.node("out").unwrap();
    let config = Config {
        method: Method::TrBdf2,
        initial_step: 2e-9 / 1024.,
        max_step: 2e-9 / 1024.,
        adaptive: false,
        rtol: 1e-10,
        atol: 1e-13,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, config, vec![], true).unwrap();
    sim.advance(2e-9).unwrap();
    sim.voltage(out)
}

fn check_combined_source(waveform: &str) {
    let rc = |source: &str, r: f64| {
        format!("* driven RC\nVin in 0 {source}\nR1 in out {r}\nC1 out 0 1p")
    };
    let src = format!(
        "{}
.tran 62.5p 2n
.options method=trbdf2 reltol=1e-10 vntol=1e-13
.sens V(out)
.end",
        rc(&format!("DC 0 {waveform}"), 1000.)
    );
    // The forward oracle uses only the waveform, independent of how the
    // CLI chooses between the DC and transient operands.
    let (hi, lo) = (1000.01, 999.99);
    let fd =
        (terminal_voltage(&rc(waveform, hi)) - terminal_voltage(&rc(waveform, lo))) / (hi - lo);
    assert!(fd.is_finite() && fd != 0.);
    for probe in ["tran()", "tran(checkpoints=4)"] {
        let csv = success(&src, &["--probe", probe]);
        let gradient = csv
            .lines()
            .find_map(|line| line.strip_prefix("\"r1\","))
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap();
        assert!(
            ((gradient - fd) / fd).abs() <= 1e-4,
            "{waveform} {probe}: {gradient} vs FD {fd}"
        );
    }
    assert_eq!(success(&src, &[]), success(&src.replace(waveform, ""), &[]));
}

#[test]
fn dc_with_pwl_matches_transient_central_difference() {
    check_combined_source("PWL(0 0 2n 1)");
}

#[test]
fn dc_with_sin_matches_transient_central_difference() {
    check_combined_source("SIN(0 1 125meg)");
}

#[test]
fn transient_drive_preserves_extracted_sensitivity_parameters() {
    let dir = test_dir::create("zams-sens-rc");
    let path = dir.join("wire.dspf");
    let wire = "Rwire in out 1k\nCwire out 0 1p";
    fs::write(&path, wire).unwrap();
    let host = "* wire\nVin in 0 DC 0 PWL(0 0 2n 1)\n.tran 62.5p 2n\n.sens V(out)";
    let extracted = success(
        host,
        &["--analysis", "tran", "--parasitics", path.to_str().unwrap()],
    );
    fs::remove_dir_all(dir).unwrap();
    let inline = format!("{}\n{wire}", host.replace("DC 0 ", ""));
    assert_eq!(extracted, success(&inline, &["--analysis", "tran"]));
}

#[test]
fn trbdf2_terminal_gradient_is_independent_of_print_interval() {
    let solve = |step, tmax, threads, extra: &[&str]| {
        let src = format!(
            "* NRZ through a 2 ns RC
Vin in 0 PWL(0 0 10n 0 10.1n 1 20n 1 20.1n 0 30n 0 30.1n 1)
R1 in out 1k
C1 out 0 2p
.options method=trbdf2 reltol=1e-6 vntol=1e-9
.tran {step} 40n{tmax}
.sens v(out)
.end"
        );
        success(
            &src,
            &[&["--analysis", "tran", "--threads", threads][..], extra].concat(),
        )
    };
    // Differentiate the three superposed 0.1 ns ramp responses at 40 ns.
    let term = |t: f64| (1. + t / 2.) * (-t / 2.).exp();
    let ramp = |t| (term(t) - term(t - 0.1)) * 20. / 1000.;
    let expected = ramp(30.) - ramp(20.) + ramp(10.);
    for tmax in ["", " 0 20p"] {
        let fine = solve("0.1n", tmax, "1", &[]);
        let dr = sensitivity_row(&fine, "r1")[1];
        assert!((dr / expected - 1.).abs() < 1e-3, "{dr} vs {expected}");
        for threads in ["1", "4", "8"] {
            assert_eq!(solve("10n", tmax, threads, &[]), fine);
            assert_eq!(solve("10n", tmax, threads, &["--checkpoints", "4"]), fine);
        }
    }
}

fn sensitivity_row(csv: &str, key: &str) -> Vec<f64> {
    let label = format!("\"{key}\",");
    csv.lines()
        .find_map(|s| s.split_once(&label))
        .unwrap()
        .1
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect()
}

#[test]
fn dae_ir_mixed_dc_sens_matches_design_and_preserves_csv_bits() {
    use zams_solve::{linear::Backend, GROUND};
    let mut deck = String::from(
        "* Mixed DC sensitivity
Vdd supply 0 0.6
Vg gate 0 0.75
L1 supply rail 1u
R1 rail out 1k
C1 out 0 1p
D1 out 0 1e-14 0.026
M1 out gate 0 0 nch w=2u l=1u
.model nch NMOS(level=1 vto=0.4 kp=100u lambda=0.02)
",
    );
    for i in 0..4100 {
        deck.push_str(&format!("Rload{i} out 0 1e8\n"));
    }
    // dc_design retains the original multi-output solve and card stamps.
    let circuit = parse_netlist(&deck).unwrap();
    let out = circuit.node("out").unwrap();
    let legacy = circuit.dc_design(&[(out, GROUND)], &Backend::Auto).unwrap();
    deck.push_str(".sens V(out)\n.end");
    let csv = success(&deck, &["--threads", "1"]);
    for threads in ["4", "8"] {
        assert_eq!(csv, success(&deck, &["--threads", threads]));
    }
    let mut rows = csv.lines();
    assert_eq!(rows.next(), Some("parameter,value,derivative"));
    assert_eq!(rows.clone().count(), legacy.parameters.len());
    for (row, ((name, _), expected)) in
        rows.zip(legacy.parameters.iter().zip(&legacy.points[0].derivatives))
    {
        let (key, fields) = row.split_once(',').unwrap();
        assert_eq!(key.trim_matches('"'), name);
        let got: f64 = fields.split_once(',').unwrap().1.parse().unwrap();
        assert!(
            (got - expected.re).abs() <= 1e-10 * expected.re.abs().max(1.),
            "{row} vs {expected:?}"
        );
    }
    assert_ne!(sensitivity_row(&csv, "m1.kp")[1], 0.);
}

#[test]
fn multiplied_current_sensitivity_matches_four_parallel_cards() {
    let solve = |sources: &str, args: &[&str], threads: &str| {
        let src =
            format!("* Parallel drive\n{sources}\nR1 out 0 1k\n.tran 1n 40n\n.sens v(out)\n.end");
        success(&src, &[args, &["--threads", threads]].concat())
    };
    for (drive, args, axes) in [
        ("1m", &[][..], &["dc"][..]),
        ("1m", &["--analysis", "tran"], &["dc"]),
        (
            "SIN(1m 2m 1meg)",
            &["--analysis", "tran", "--checkpoints", "4"],
            &["offset"],
        ),
        (
            "DC 1m AC 2m 30",
            &["--start", "1k"],
            &["dc", "acmag", "acphase"],
        ),
    ] {
        let copies = (1..=4)
            .map(|i| format!("I{i} 0 out {drive}"))
            .collect::<Vec<_>>()
            .join("\n");
        let parallel = solve(&copies, args, "1");
        for (prefix, sources) in [
            ("i1", format!("I1 0 out {drive} m=4")),
            (
                "x1.i1",
                format!(".subckt drive p\nI1 0 p {drive}\n.ends\nX1 out drive m=4"),
            ),
            (
                "x1.i1",
                format!(".subckt drive p\nI1 0 p {drive} m=2\n.ends\nX1 out drive m=2"),
            ),
        ] {
            let one = solve(&sources, args, "1");
            for threads in ["4", "8"] {
                assert_eq!(one, solve(&sources, args, threads));
            }
            for axis in axes {
                let single = sensitivity_row(&one, &format!("{prefix}.{axis}"));
                let copies =
                    [1, 2, 3, 4].map(|i| sensitivity_row(&parallel, &format!("i{i}.{axis}")));
                assert_eq!(single[0], copies[0][0]);
                for (j, &slope) in single.iter().enumerate().skip(1) {
                    assert_eq!(
                        slope,
                        copies.iter().map(|r| r[j]).sum::<f64>(),
                        "{drive}: {one}"
                    );
                }
            }
        }
    }
}

#[test]
fn multiplied_switch_resistances_match_four_parallel_subcircuits() {
    let src = "* Parallel contacts, S on and W off
V1 a 0 1
R0 b 0 1k
.model sw SW (Ron=1k Roff=1meg Vt=0.5 Vh=0.1)
.model other CSW (Ron=1k Roff=1meg It=0.5m Ih=0.1m)
.subckt cell a b
Vctrl p 0 0
Ictrl 0 p 0
S1 a b a 0 sw
W1 a b Vctrl other
.ends cell
X1 a b cell m=4
.sens v(b)
.end";
    let copies = src.replace(" m=4", "\nX2 a b cell\nX3 a b cell\nX4 a b cell");
    let parallel = success(&copies, &["--threads", "1"]);
    let single = success(src, &["--threads", "1"]);
    for threads in ["4", "8"] {
        assert_eq!(single, success(src, &["--threads", threads]));
    }
    for axis in ["s1.ron", "w1.roff"] {
        let actual = sensitivity_row(&single, &format!("x1.{axis}"));
        let rows = [1, 2, 3, 4].map(|i| sensitivity_row(&parallel, &format!("x{i}.{axis}")));
        assert_eq!(actual[0], rows[0][0]);
        let expected = rows.iter().map(|r| r[1]).sum::<f64>();
        assert!((actual[1] / expected - 1.).abs() < 1e-12);
    }
}

#[test]
fn native_spectre_current_inherits_the_subcircuit_multiplier() {
    let src = "simulator lang=spectre
subckt cell (p)
I1 (0 p) isource dc=1m
ends cell
X1 (out) cell m=4
R1 (out 0) resistor r=1k
tr tran step=1n stop=40n";
    for analysis in [&[][..], &["--analysis", "tran"]] {
        let run = |threads| {
            success(
                src,
                &[analysis, &["--probe", "v(out)", "--threads", threads]].concat(),
            )
        };
        let csv = run("1");
        assert_eq!(csv.lines().nth(1), Some("\"x1.i1.dc\",0.001,4000"));
        assert_eq!(run("4"), csv);
        assert_eq!(run("8"), csv);
    }
}

fn stable_csv(command: &str, deck: &str, args: &[&str]) -> String {
    let solve = |threads| {
        let out = run_analysis(command, deck, &[args, &["--threads", threads]].concat());
        assert!(
            out.status.success(),
            "{deck}\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    };
    let serial = solve("1");
    for threads in ["4", "8"] {
        assert_eq!(serial, solve(threads), "{deck}");
    }
    serial
}

fn four_cards(card: &str) -> String {
    ["1", "2", "3", "4"]
        .map(|id| card.replace('@', id))
        .join("\n")
}

fn check_four_copies(circuit: &str, card: &str, axes: &[&str], args: &[&str]) {
    let single = format!("{circuit}\n{} m=4", card.replace('@', "1"));
    let parallel = format!("{circuit}\n{}", four_cards(card));
    check_sensitivities(&single, &parallel, axes, args);
}

// A card perturbation moves all four copies together. Their partials add,
// while the reported nominal stays in the units of one copy.
fn check_sensitivities(single: &str, parallel: &str, axes: &[&str], args: &[&str]) {
    let args = [args, &["--probe", "v(out)"]].concat();
    let single = stable_csv("sens", single, &args);
    let parallel = stable_csv("sens", parallel, &args);
    for axis in axes {
        let rows =
            ["1", "2", "3", "4"].map(|id| sensitivity_row(&parallel, &axis.replace('@', id)));
        let actual = sensitivity_row(&single, &axis.replace('@', "1"));
        assert_eq!(actual[0].to_bits(), rows[0][0].to_bits(), "{single}");
        assert!(actual[1..].iter().any(|&v| v != 0.), "{single}");
        for (i, &derivative) in actual.iter().enumerate().skip(1) {
            let sum = rows.iter().map(|r| r[i]).sum::<f64>();
            // Separate branches can change the order of the linear solve.
            assert!(
                (derivative - sum).abs() <= 1e-12 * sum.abs(),
                "{single}\n{parallel}"
            );
        }
    }
}

#[test]
fn coupled_inductor_sensitivity_uses_the_original_l_and_k_cards() {
    let circuit = "R1 in p 100\nL2 out 0 2m\nR2 out 0 100";
    let drive = "V1 in 0 SIN(0 1 10k) AC 1";
    let copies = four_cards("L1@ p 0 1m\nK1@ L1@ L2 0.4");
    let parallel = format!("* parallel\n{drive}\n{circuit}\n{copies}");
    let spice = "L11 p 0 1m m=4\nK11 L11 L2 0.4";
    let spectre = "simulator lang=spectre\nV1 (in 0) vsource type=sine ampl=1 freq=10k mag=1";
    for single in [
        format!("* one winding\n{drive}\n{circuit}\n{spice}"),
        format!("{spectre}\nsimulator lang=spice\n{circuit}\n{spice}"),
        format!("{spectre}\nL11 (p 0) inductor l=1m m=4\nsimulator lang=spice\n{circuit}\nK11 L11 L2 0.4"),
    ] {
        check_sensitivities(&single, &parallel, &["l1@", "k1@"], &["--start", "10k"]);
        // A unit sine has normalized positive-frequency coefficient -j/2.
        let ac = stable_csv("sens", &single, &["--probe", "v(out)", "--start", "10k"]);
        let hb = stable_csv("hb", &single, &["--sens", "v(out)", "--fund", "10k"]);
        for axis in ["l11", "k11"] {
            let d = sensitivity_row(&ac, axis);
            let h = sensitivity_row(&hb, axis);
            assert_eq!(h[0], d[0]);
            assert!((h[3] - 0.5 * d[2]).abs() < 1e-12, "{hb}");
            assert!((h[4] + 0.5 * d[1]).abs() < 1e-12, "{hb}");
        }
    }
}

fn check_gain_copies(single: &str, parallel: &str, axis: &str) {
    for (command, args, columns) in [
        ("op", &[][..], &["v(out)"][..]),
        (
            "ac",
            &["--probe", "v(out)", "--start", "1k"],
            &["real(v(out))", "imag(v(out))"],
        ),
    ] {
        let actual = stable_csv(command, single, args);
        let expected = stable_csv(command, parallel, args);
        for &column in columns {
            let value = |csv: &str| {
                let (header, row) = csv.split_once('\n').unwrap();
                let i = header.split(',').position(|name| name == column).unwrap();
                row.trim()
                    .split(',')
                    .nth(i)
                    .unwrap()
                    .parse::<f64>()
                    .unwrap()
            };
            assert!(
                (value(&actual) - value(&expected)).abs() < 1e-12,
                "{actual}\n{expected}"
            );
        }
    }
    for args in [&[][..], &["--start", "1k"]] {
        check_sensitivities(single, parallel, &[axis], args);
    }
}

#[test]
fn current_controlled_gains_share_the_probe_inside_multiplied_cells() {
    for (gain, spice_gain, axis) in [
        (
            "F1 (0 p) cccs probe=Vprobe gain=2",
            "F1 0 p Vprobe 2",
            "x@.f1",
        ),
        (
            "H1 (mid 0) ccvs probe=Vprobe rm=200\nRunit (mid p) resistor r=1k",
            "H1 mid 0 Vprobe 200 m=4\nRunit mid p 1k",
            "x@.h1",
        ),
    ] {
        let circuit = format!(
            "simulator lang=spectre
subckt cell (p)
Vprobe (ctrl 0) vsource dc=0
Itest (0 ctrl) isource dc=1m mag=2m
{gain}
ends cell
Rload (out 0) resistor r=1k"
        );
        let parallel = format!("{circuit}\n{}", four_cards("X@ (out) cell"));
        let single = format!("{circuit}\nX1 (out) cell m=4");
        check_gain_copies(&single, &parallel, axis);
        let spice = format!(
            "* shared probe
.subckt cell p
Vprobe ctrl 0 0
Itest 0 ctrl DC 1m AC 2m
{spice_gain}
.ends cell
Rload out 0 1k
X1 out cell m=4"
        );
        check_gain_copies(&spice, &parallel, axis);
    }
}

#[test]
fn local_h_copies_share_the_same_voltage() {
    // Isolate the ideal voltage sources with four parallel 4k paths.
    // Together they drive the load through the same 1k as the single H.
    let circuit = "simulator lang=spectre
Vprobe (ctrl 0) vsource dc=0
Itest (0 ctrl) isource dc=1m mag=2m
Rload (out 0) resistor r=1k";
    let card = "H@ (mid@ 0) ccvs probe=Vprobe rm=200\nR@ (mid@ out) resistor r=4k";
    let parallel = format!("{circuit}\n{}", four_cards(card));
    let single =
        format!("{circuit}\nH1 (mid 0) ccvs probe=Vprobe rm=200 m=4\nR1 (mid out) resistor r=1k");
    check_gain_copies(&single, &parallel, "h@");
    let spice = "* local H
Vprobe ctrl 0 0
Itest 0 ctrl DC 1m AC 2m
H1 mid 0 Vprobe 200 m=4
R1 mid out 1k
Rload out 0 1k";
    check_gain_copies(spice, &parallel, "h@");
}

#[test]
fn native_spectre_sensitivities_match_parallel_passives_and_gains() {
    let ac = "simulator lang=spectre
Vin (in 0) vsource dc=1 mag=1
R1 (in out) resistor r=1k";
    for (card, name) in [
        ("C@ (out 0) capacitor c=1u", "c@"),
        ("L@ (out 0) inductor l=1m", "l@"),
    ] {
        check_four_copies(ac, card, &[name], &["--start", "1k"]);
    }
    check_four_copies(
        "simulator lang=spectre
Vin (in 0) vsource dc=1
Rin (in 0) resistor r=1k
R1 (out 0) resistor r=1k",
        "F@ (0 out) cccs probe=Vin gain=2",
        &["f@"],
        &[],
    );
    check_four_copies(
        "simulator lang=spectre
Vin (in 0) vsource type=pulse val0=0 val1=1 rise=10n width=1 period=2
R1 (in out) resistor r=1k
tr tran step=1n stop=40n",
        "C@ (out 0) capacitor c=1n ic=0",
        &["c@"],
        &["--analysis", "tran"],
    );
    check_four_copies(
        "simulator lang=spectre
Vin (in 0) vsource type=pulse val0=0 val1=1 rise=10n width=1 period=2
subckt cell (a b)
G1 (0 b a 0) vccs gm=1m
C1 (b 0) capacitor c=1n
ends cell
R1 (out 0) resistor r=1k
tr tran step=1n stop=40n",
        "X@ (in out) cell",
        &["x@.g1", "x@.c1"],
        &["--analysis", "tran"],
    );
}

#[test]
fn diode_sensitivities_distinguish_model_area_from_inline_vt() {
    let solve = |fields: &str, threads| {
        let deck = format!(
            "* positional diode parameters
.step param bias list 0.7 0.8 0.9 1
V1 a 0 {{bias}}
R1 b 0 1k
D1 a b {fields}
.model dmod d(is=1p)
.sens v(b)
.end"
        );
        success(&deck, &["--threads", threads])
    };
    for (positional, named) in [
        ("dmod 2", "dmod area=2"),
        ("dmod 2 m=4", "dmod area=2 m=4"),
        ("1p 26m m=4", "is=1p vt=26m m=4"),
    ] {
        let expected = solve(named, "1");
        for axis in ["d1.is", "d1.vt"] {
            assert_ne!(sensitivity_row(&expected, axis)[1], 0., "{expected}");
        }
        for threads in ["1", "4"] {
            assert_eq!(solve(positional, threads), expected, "{positional}");
        }
    }
}

#[test]
fn inline_diode_sensitivities_match_parallel_junctions() {
    let src = "* inline junction
V1 in 0 1
R1 in out 1k
.options gmin=0 reltol=1e-10 vntol=1e-12 abstol=1e-16
.tran 1n 10n";
    for card in ["D@ out 0 1p 26m", "D@ out 0 is=1p vt=26m"] {
        for args in [&[][..], &["--analysis", "tran"]] {
            check_four_copies(src, card, &["d@.is", "d@.vt"], args);
        }
    }
}

#[test]
fn checkpointed_csv_matches_full_tape_at_zero_ulp_and_central_differences() {
    let src = deck();
    let full = success(&src, &["--probe", "tran()", "--threads", "1"]);
    for threads in ["1", "4"] {
        let csv = success(
            &src,
            &["--probe", "tran(checkpoints=4)", "--threads", threads],
        );
        assert_eq!(csv, full, "{threads} threads");
    }
    let mut lines = full.lines();
    assert_eq!(lines.next(), Some("parameter,value,derivative"));
    for (i, name) in NAMES.iter().enumerate() {
        let mut fields = lines.next().unwrap().split(',');
        assert_eq!(fields.next().unwrap(), format!("\"{name}\""));
        let value = fields.next().unwrap().parse::<f64>().unwrap();
        assert_eq!(value.to_bits(), VALUES[i].to_bits());
        let derivative = fields.next().unwrap().parse::<f64>().unwrap();
        assert!(fields.next().is_none());
        let mut plus = VALUES;
        let mut minus = VALUES;
        plus[i] += value * 1e-5;
        minus[i] -= value * 1e-5;
        let fd = (terminal(plus) - terminal(minus)) / (plus[i] - minus[i]);
        let relative = ((derivative - fd) / fd).abs();
        assert!(
            relative < 1e-4,
            "{name}: {derivative} vs FD {fd}, relative {relative}"
        );
    }
    assert!(lines.next().is_none());
}

#[test]
fn adaptive_terminal_replay_matches_unlimited_storage_at_zero_ulp() {
    let src = "* RLC filter with diode diffusion
V1 in 0 PULSE(0 5 100n 10n 10n 5u 10u)
R1 in b 10
C1 b 0 10n
L1 b out 1u
D1 out 0 dm
.model dm d(is=1e-12 cjo=100p tt=10n)
.temp 27
.options reltol=1e-6
.tran 10n 3.75u
.sens V(out)
.end";
    // Adaptive runs contract in reverse order even when every step fits.
    let full = success(
        src,
        &["--checkpoints", &usize::MAX.to_string(), "--threads", "1"],
    );
    assert_eq!(full.lines().count(), 6);
    for threads in ["1", "4"] {
        for [flag, value] in [["--analysis", "tran"], ["--probe", "tran(v(out))"]] {
            let csv = success(src, &[flag, value, "--threads", threads]);
            assert_eq!(csv, full, "{flag} {value}, {threads} threads");
        }
    }
}

#[test]
fn checkpointed_json_has_ordered_rows_and_actual_peak_usage() {
    let src = deck().replace(".sens V(out)", "");
    let report = |threads| {
        success(
            &src,
            &[
                "--probe",
                "tran(v(out),checkpoints=4)",
                "--json",
                "--threads",
                threads,
            ],
        )
    };
    let output = report("1");
    assert_eq!(output, result::serial_provenance(&report("4")));
    let csv = success(&src, &["--probe", "tran(v(out))"]);
    let rows = json_rows(
        &output,
        &["parameter", "value", "derivative", "checkpoints_used"],
    );
    assert_eq!(rows.len(), NAMES.len());
    for (row, line) in rows.iter().zip(csv.lines().skip(1)) {
        assert_eq!(row.join(","), format!("{line},4"));
    }
    // End before the ramp. An explicit TMAX seeds two 0.5 ns steps
    // without depending on the print interval or requiring LTE cutbacks.
    let short = success(
        &src.replace("2n 0.6m", "1n 0 2n 0.6m")
            .replace("62.5p 2n", "62.5p 1n 0 50n"),
        &["--probe", "tran(v(out),checkpoints=64)", "--json"],
    );
    let rows = json_rows(
        &short,
        &["parameter", "value", "derivative", "checkpoints_used"],
    );
    assert_eq!(rows.len(), NAMES.len());
    assert!(rows.iter().all(|row| row[3] == "2"));
}

fn json_rows(output: &str, columns: &[&str]) -> Vec<Vec<String>> {
    let doc = json::parse(output);
    assert_eq!(doc["schema"].string(), "zams.result/3");
    let mut rows = Vec::new();
    for run in doc["runs"].array() {
        let table = &run["table"];
        assert!(matches!(table["truncated"], json::Json::False));
        let labels: Vec<_> = table["columns"]
            .array()
            .iter()
            .map(|c| c["name"].string())
            .collect();
        assert_eq!(labels, columns);
        for row in table["rows"].array() {
            assert_eq!(row.array().len(), columns.len());
            rows.push(
                row.array()
                    .iter()
                    .map(|value| match value {
                        json::Json::String(text) => format!("\"{text}\""),
                        _ => value.number().to_string(),
                    })
                    .collect(),
            );
        }
    }
    rows
}

#[test]
fn invalid_checkpoint_budgets_fail_before_loading_the_deck() {
    // A missing .tran or voltage must not mask a bad budget.
    for budget in ["0", "-1", "1.5"] {
        let out = run(
            "missing transient inputs\nR1 in 0 1k\n.end",
            &[
                "--probe",
                &format!("tran(checkpoints={budget})"),
                "-o",
                "failure.json",
            ],
        );
        let error = String::from_utf8(out.stderr).unwrap();
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            error.contains("checkpoint") && !error.contains("panicked"),
            "{error}"
        );
    }
}

#[test]
fn transient_is_opt_in_even_with_a_tran_card() {
    let src = deck();
    let dc = success(&src, &["--json"]);
    assert_eq!(dc, success(&src.replace(".tran 62.5p 2n", ""), &["--json"]));
    assert!(!dc.contains("checkpoints_used"));
    let ac = run(&src, &["--start", "1k", "--probe", "tran(checkpoints=4)"]);
    assert!(!ac.status.success() && ac.stdout.is_empty());
    assert!(String::from_utf8_lossy(&ac.stderr).contains("AC sweep"));
}

#[test]
fn swept_json_preserves_order_and_uses_peak_across_points() {
    // Sweep the horizon across the ramp onset so only one run fills the budget.
    let src = deck()
        .replace("2n 0.6m", "1n 0 2n 0.6m")
        .replace(
            ".tran 62.5p 2n",
            ".step param h list 2n 1n\n.tran 62.5p {h} 0 50n",
        )
        .replace("R1 in mid", "E1 drive 0 in 0 2\nR1 drive mid");
    let report =
        |workers, probe| success(&src, &["--threads", workers, "--probe", probe, "--json"]);
    let output = report("1", "tran(checkpoints=4)");
    assert_eq!(
        output,
        result::serial_provenance(&report("4", "tran(checkpoints=4)"))
    );
    let cols = ["h", "parameter", "value", "derivative", "checkpoints_used"];
    let rows = json_rows(&output, &cols);
    let full = json_rows(&report("1", "tran()"), &cols);
    assert_eq!(rows.len(), 12);
    assert_eq!(rows.len(), full.len());
    for (i, (point, reference)) in rows.iter().zip(full).enumerate() {
        assert_eq!(point[..4], reference[..4]);
        assert_eq!(point[4], if i < 6 { "4" } else { "2" });
        assert_eq!(reference[4], "0");
    }
}

#[test]
fn transient_requires_a_tran_card_and_a_ground_referenced_voltage() {
    let src = deck();
    // A single branch current is a supported transient objective. A DC
    // common-mode shift cannot change current through this linear ladder.
    let branch = success(&src, &["--probe", "tran(i(vbias),checkpoints=4)"]);
    assert_eq!(branch, success(&src, &["--probe", "tran(i(vbias))"]));
    let bias = branch
        .lines()
        .nth(1)
        .unwrap()
        .strip_prefix("\"vbias.dc\",0.75,")
        .unwrap();
    assert!(bias.parse::<f64>().unwrap().abs() < 1e-12);
    for (text, probe, message) in [
        (src.replace(".tran 62.5p 2n", ""), "v(out)", ".tran"),
        (src.clone(), "v(0)", "V(node)"),
        (src.clone(), "i(missing)", "unknown probe"),
        (src.clone(), "i(vbias,mid)", "exactly one branch"),
        (src.clone(), "v(out,mid)", "ground"),
    ] {
        let out = run(&text, &["--probe", &format!("tran({probe},checkpoints=4)")]);
        let error = String::from_utf8(out.stderr).unwrap();
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(error.contains(message), "{error}");
    }
    // A settled branch current is valid for the adjoint. The ngspice
    // exporter still requires a ground-referenced voltage.
    let probe = ["--probe", "tran(i(vbias),checkpoints=4)"];
    let current = success(&src, &probe);
    assert_eq!(current, success(&src, &["--probe", "tran(i(vbias))"]));
    assert!(sensitivity_row(&current, "vbias.dc")[1].abs() < 1e-12);
    assert!(sensitivity_row(&current, "r1")[1] < 0.);
    let out = run(&src, &[&probe[..], &["--emit-ngspice", "."]].concat());
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(String::from_utf8(out.stderr).unwrap().contains("V(node)"));
}

fn assert_startup_rejected(src: &str, expected: &str) {
    for args in [
        ["--probe", "tran()"],
        ["--checkpoints", "4"],
        ["--probe", "tran(v(out),checkpoints=4)"],
    ] {
        let out = run(src, &args);
        let error = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{args:?}: {error}");
        assert!(out.stdout.is_empty(), "{args:?}");
        assert!(
            error.contains("transient sens") && error.contains(expected),
            "{args:?}: {error}"
        );
    }
}

#[test]
fn transient_rejects_spice_uic() {
    let src = "* skip DC
I1 0 out 1m
R1 out 0 1k
.tran 1n 1n UIC
.sens V(out)
.end";
    assert_startup_rejected(src, "UIC");
}

#[test]
fn transient_rejects_spectre_skipdc() {
    let src = "simulator lang=spectre
I1 (0 out) isource dc=1m
R1 (out 0) resistor r=1k
tr tran step=1n stop=1n skipdc=yes
simulator lang=spice
.sens V(out)
.end";
    assert_startup_rejected(src, "skipdc=yes");
}

#[test]
fn transient_rejects_dc_clamp_release() {
    let src = "* clamp release
I1 0 out 1m
R1 out 0 1k
.ic V(out)=0
.tran 1n 1n
.sens V(out)
.end";
    assert_startup_rejected(src, ".ic");
}

#[test]
fn standalone_and_inline_budgets_emit_named_mos1_gradients() {
    let src = "* MOS1 gain stage
Vdd dd 0 1.5
Vg in 0 PWL(0 .35 1n .85)
R1 dd out 4k
Mn out in 0 0 nch W=4u L=1u m=2 ad=2p pd=6u
.model nch nmos(level=1 vto=.42 kp=120u lambda=.02 cox=3m cj=.002 cjsw=.2n)
Cload out 0 100f
.options method=trbdf2 reltol=1e-10 vntol=1e-13
.tran 62.5p 1n
.sens v(out)
.end";
    let full = success(src, &["--probe", "tran(v(out))"]);
    for args in [
        &["--checkpoints", "4"][..],
        &["--probe", "v(out)", "--checkpoints", "4"],
        &["--probe", "tran(v(out),checkpoints=4)"],
        &["--probe", "tran(v(out))", "--checkpoints", "4"],
        &["--analysis", "tran", "--checkpoints", "4", "--threads", "8"],
    ] {
        assert_eq!(success(src, args), full);
    }
    for (axis, literal, nominal) in [
        ("w", "W=4u", 4e-6),
        ("l", "L=1u", 1e-6),
        ("m", "m=2", 2.),
        ("vto", "vto=.42", 0.42),
        ("kp", "kp=120u", 120e-6),
    ] {
        let prefix = format!("\"mn.{axis}\",");
        let mut matches = full.lines().filter_map(|line| line.strip_prefix(&prefix));
        let (value, gradient) = matches.next().unwrap().split_once(',').unwrap();
        assert!(matches.next().is_none());
        assert!((value.parse::<f64>().unwrap() / nominal - 1.).abs() < 1e-12);
        let d = gradient.parse::<f64>().unwrap();
        // Perturb the input card, including the multiplier on junction charges.
        let solve = |v| {
            let changed = src.replace(literal, &format!("{axis}={v}"));
            let circuit = parse_netlist(&changed).unwrap();
            let out = circuit.node("out").unwrap();
            let deck = zams_solve::parse_spice_str(&changed, None).unwrap();
            let mut cfg = deck.transient_config().unwrap();
            // Hold the independent FD mesh fixed and resolve the turn-on
            // much more finely than the sixteen requested print intervals.
            cfg.adaptive = false;
            cfg.max_step = deck.tran.unwrap().1 / 1024.;
            cfg.initial_step = cfg.max_step;
            let mut sim = Simulator::new(circuit, cfg, vec![], true).unwrap();
            sim.advance(deck.tran.unwrap().1).unwrap();
            sim.voltage(out)
        };
        let (hi, lo) = (nominal * (1. + 1e-5), nominal * (1. - 1e-5));
        let fd = (solve(hi) - solve(lo)) / (hi - lo);
        assert!(((d - fd) / fd).abs() <= 1e-4, "{axis}: {d} vs {fd}");
    }
}

#[test]
fn unsupported_checkpoint_requests_fail_without_partial_rows() {
    let switched = deck().replace(
        "R1 in mid",
        "S1 in mid in 0 sw1\n.model sw1 sw(ron=10 roff=1meg vt=.5 vh=.1)\nR1 in mid",
    );
    // The switch stays on, so the general tape can handle the default request.
    let plain = |threads| success(&switched, &["--analysis", "tran", "--threads", threads]);
    assert_eq!(plain("1"), plain("4"));
    for (src, extra, expected) in [
        (switched, &[][..], "switch"),
        (deck(), &["--preset", "mx"], "--preset requires cx or ax"),
        (deck(), &["--checkpoints", "2"], "checkpoints"),
        (
            deck(),
            &["--probe", "tran(v(out),checkpoints=2)"],
            "repeated",
        ),
    ] {
        let args = [&["--checkpoints", "4", "-o", "failure.json"][..], extra].concat();
        let out = run(&src, &args);
        let diagnostic = String::from_utf8(out.stderr).unwrap();
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            diagnostic.contains(expected) && !diagnostic.contains("panicked"),
            "{diagnostic}"
        );
    }
}

#[test]
fn spectre_mos1_uses_instance_name_for_transient_only() {
    let src = "simulator lang=spectre
model nch mos1 type=n vto=0.42 kp=120u lambda=0.02 cox=3m
Mstage (out in 0 0) nch w=4u l=1u m=2
simulator lang=spice
Vdd dd 0 1.5
Vg in 0 PWL(0 .35 1n .85)
R1 dd out 4k
Cload out 0 100f
.tran 62.5p 1n
.sens v(out)
.end";
    let dc = success(src, &[]);
    // Both analyses now use the instance name.
    assert!(dc.contains("\"mstage.w\","), "{dc}");
    let tran = success(src, &["--checkpoints", "4", "--preset", "ax"]);
    assert!(tran.contains("\"mstage.m\",2,"), "{tran}");
    assert_eq!(
        tran,
        success(src, &["--probe", "tran(v(out))", "--preset", "ax"])
    );
}

#[test]
fn transient_sens_includes_switch_series_and_transistor_axes() {
    for (load, axes, expected) in [
        (
            "S1 b 0 in 0 sm\n.model sm sw(ron=500 roff=1g vt=1 vh=0)",
            &["s1.ron", "s1.roff"][..],
            8.88889e-4,
        ),
        (
            "S1 b 0 in 0 sm\n.model sm sw(ron=500 roff=2k vt=3 vh=0)\n.option switch=branch",
            &["s1.roff", "s1.ron"],
            2.22222e-4,
        ),
        (
            "S1 b 0 in 0 sm\n.model sm sw(ron=500 roff=2k vt=2 vh=-0.5)",
            &["s1.ron", "s1.roff"],
            7.90123e-4,
        ),
        (
            "W1 b 0 Vctrl sm\nVctrl c 0 0\nIctl 0 c 2m\n.model sm csw(ron=500 roff=1g it=1m ih=0)",
            &["w1.ron", "w1.roff"],
            8.88889e-4,
        ),
        (
            "D1 b 0 dm\n.model dm d(is=1e-14 rs=200)",
            &["d1.rs", "d1.is", "d1.vt"],
            9.143e-4,
        ),
        (
            "J1 b g 0 jm\n.model jm njf(vto=-2 beta=0.3m)",
            &["j1.vto", "j1.beta", "j1.lambda", "j1.is"],
            0.7273,
        ),
        (
            "Q1 b q 0 qm\nRb in q 200k\n.model qm npn(is=1e-16 bf=100)",
            &["q1.bf", "q1.is", "q1.br"],
            -6.06e-3,
        ),
    ] {
        let deck = format!(
            "* steady transient
V1 in 0 DC 2
R1 in b 1k
C1 b 0 1p
{load}
Vg g 0 -0.5
Rg g 0 1k
.tran 1n 20n
.sens v(b)
.end"
        );
        let report = |threads| success(&deck, &["--analysis", "tran", "--threads", threads]);
        let csv = report("1");
        for axis in axes {
            assert!(csv.contains(&format!("\"{axis}\",")), "{load}: {csv}");
        }
        let d = sensitivity_row(&csv, axes[0])[1];
        assert!((d / expected - 1.).abs() < 0.002, "{load}: {csv}");
        if load.starts_with(['S', 'W']) {
            let ranked = success(&deck, &["--analysis", "tran", "--top-k", "3"]);
            assert!(ranked.contains(axes[0]), "{ranked}");
        } else {
            assert_eq!(
                csv,
                success(&deck, &["--analysis", "tran", "--checkpoints", "4"])
            );
        }
        for threads in ["4", "8"] {
            assert_eq!(report(threads), csv);
        }
    }
}

#[test]
fn transient_sens_omits_infinite_switch_resistance_only() {
    // All literals are finite. The default Roff = 1/Gmin overflows.
    for (vt, derivative) in [(0.5, -0.5), (3., 0.)] {
        let deck = format!(
            "* ideal open contact
V1 in 0 2
S1 in out in 0 contact
R1 out 0 1
.model contact sw(ron=1 vt={vt})
.option gmin=1e-310
.sens V(out)
.tran 1n 20n
.end"
        );
        let csv = stable_csv("sens", &deck, &["--analysis", "tran", "--top-k", "4"]);
        assert!(!csv.contains("s1.roff"), "{csv}");
        assert_eq!(sensitivity_row(&csv, "s1.ron"), [1., derivative]);
        assert_eq!(sensitivity_row(&csv, "r1"), [1., -derivative]);
    }
}

#[test]
fn transient_sens_switches_require_full_tape_before_axis_selection() {
    for vh in ["0", "-0.5"] {
        let deck = format!(
            "* fixed or smooth contact
V1 in 0 2
S1 in out in 0 contact
R1 out 0 1
.model contact sw(ron=1 roff=1k vt=1 vh={vh})
.sens V(out)
.tran 1n 20n
.end"
        );
        assert!(success(&deck, &["--analysis", "tran"]).contains("s1.roff"));
        for args in [
            ["--checkpoints", "2"],
            ["--probe", "tran(v(out),checkpoints=2)"],
        ] {
            let out = run(&deck, &args);
            let error = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(3), "{error}");
            assert!(out.stdout.is_empty());
            assert!(
                error.contains("switches") && error.contains("omit --checkpoints"),
                "{error}"
            );
        }
    }
}
