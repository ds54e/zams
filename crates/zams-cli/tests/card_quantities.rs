//! Card values and physical totals at public command boundaries.
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{fs, process::Command};

fn run(deck: &str, args: &[&str]) -> String {
    let dir = test_dir::create("card-quantities");
    fs::write(dir.join("case.sp"), deck).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(args)
        .current_dir(&dir)
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    assert!(output.status.success(), "{args:?} {output:?}");
    String::from_utf8(output.stdout).unwrap()
}

fn close(got: f64, expected: f64, tol: f64) {
    assert!(
        (got - expected).abs() <= tol * expected.abs(),
        "{got} vs {expected}"
    );
}

#[test]
fn resistor_readback_preserves_card_and_total_laws() {
    for (part, name, effective) in [
        ("R1 in o 1k m=2", "r1", 500.),
        ("X1 in o cell m=2", "r.x1.r1", 500.),
        ("R1 in o 1k tc1=5m", "r1", 1500.),
        ("R1 in o 1k tc2=1e-4 m=4", "r1", 500.),
    ] {
        let deck = format!(
            "readback
V1 in 0 1
{part}
R2 o 0 1k
.subckt cell p q
R1 p q 1k
.ends
.temp 127
.control
op
print v(o) @{name}[resistance] @{name}[r] @{name}[g] @{name}[i] @{name}[p]
let r0=@{name}[resistance]
alter @{name}[resistance]=r0
op
print v(o)
.endc
.end"
        );
        let text = run(&deck, &["case.sp"]);
        let values = text
            .lines()
            .filter_map(|s| s.split_once(" = ")?.1.trim().parse::<f64>().ok())
            .collect::<Vec<_>>();
        let current = 1. / (1000. + effective);
        let v = 1000. * current;
        let expected = [
            v,
            1000.,
            1000.,
            0.001,
            current,
            current * current * effective,
            v,
        ];
        assert_eq!(values.len(), expected.len(), "{text}");
        for (x, y) in values.into_iter().zip(expected) {
            close(x, y, 1e-5);
        }
    }
}

#[test]
fn aging_passive_temperature_matches_reloaded_decks() {
    for card in [
        "1k tc1=3m",
        "1k tc2=30u",
        "2k m=2 tc1=3m tc2=30u",
        "film",
        "1k tc1=3m temp=60",
        "1k tc1=3m dtemp=10",
    ] {
        let solve = |temp: f64, threads| {
            let text = run(
                &format!(
                    "aging
Vdd rail 0 1.5
Vg g 0 1
Rs rail src {card}
.model film r res=1k tc1=3m tc2=30u
Rl src out 1k
Mtop out g 0 0 nch w=1u l=1u
.model nch NMOS(level=1 vto=0.4 kp=200u lambda=0.05)
.temp {temp}
.op
.end"
                ),
                &[
                    "aging",
                    "--sens",
                    "--netlist",
                    "case.sp",
                    "--threads",
                    threads,
                ],
            );
            let metrics = text
                .lines()
                .find(|s| s.starts_with("delta_metric="))
                .unwrap()
                .split_whitespace()
                .map(|s| s.split_once('=').unwrap().1.parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            let row = text
                .lines()
                .find(|s| s.starts_with("temperature_k "))
                .unwrap()
                .split_whitespace()
                .collect::<Vec<_>>();
            (
                metrics,
                [2, 4, 5, 6, 7].map(|i| row[i].parse::<f64>().unwrap()),
            )
        };
        let center = solve(60., "1");
        assert_eq!(center, solve(60., "4"));
        let lo = solve(59.75, "1").0;
        let hi = solve(60.25, "1").0;
        for (i, slope) in center.1.into_iter().enumerate() {
            close(slope, (hi[i] - lo[i]) / 0.5, 5e-4);
        }
    }
}

#[test]
fn osdi_default_copies_compose_with_nested_instances() {
    for key in ["m", "$mfactor"] {
        for (local, copies) in [("", "12"), ("m=5", "30"), ("$mfactor=4", "24")] {
            for part in ["N1 p 0", "M1 p p 0 0"] {
                let deck = zams_solve::parse_spice_str(
                    &format!(
                        "copies
.param copies=2
.model md rva {key}={{copies}}
.subckt cell p params: copies=8
{part} md {local}
.ends
.subckt outer p
Xinner p cell m=2
.ends
Xtop x outer m=3
.end"
                    ),
                    None,
                )
                .unwrap();
                let args = &deck.elements()[0].args;
                assert_eq!(
                    args.last().unwrap(),
                    copies,
                    "{key} {part} {local} {args:?}"
                );
            }
        }
    }
}

#[test]
fn psp_saved_quantities_match_native_parallel_model() {
    let Some(dir) = std::env::var_os("ZAMS_OSDI_DIR").map(std::path::PathBuf::from) else {
        return;
    };
    let Some(lib) = [dir.join("osdi/psp103.osdi"), dir.join("psp103.osdi")]
        .into_iter()
        .find(|p| p.is_file())
    else {
        return;
    };
    let measure = |local: &str, inherited: usize| {
        let keys = "id ids ide is ise gm gds cgg rout sid sfl sig beff vgs vth leff";
        let save = keys
            .split_whitespace()
            .map(|k| format!("@m.x1.m1[{k}]"))
            .collect::<Vec<_>>()
            .join(" ");
        let csv = run(
            &format!(
                "PSP copies
.model np psp103va type=1
.subckt cell d g
M1 d g 0 0 np w=10u l=1u {local}
.ends
Vd d 0 1.2
Vg g 0 0.8
X1 d g cell m={inherited}
.save i(Vd) {save}
.op
.end"
            ),
            &["op", "case.sp", "--osdi", lib.to_str().unwrap()],
        );
        csv.lines()
            .last()
            .unwrap()
            .split(',')
            .map(|x| x.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let reference = measure("mult=3", 1);
    for values in [measure("m=3", 1), measure("", 3), measure("mult=1.5", 2)] {
        close(values[1], -values[0], 1e-8);
        close(values[7] * values[9], 1., 1e-8);
        for (&got, &expected) in values.iter().zip(&reference) {
            close(got, expected, 1e-8);
        }
    }
}

#[test]
fn native_mos_current_charge_and_derivatives_follow_copy_count() {
    let Some(dir) = std::env::var_os("ZAMS_OSDI_DIR").map(std::path::PathBuf::from) else {
        return;
    };
    for (library, model) in [
        ("bsimbulk", "bsimbulk"),
        ("bsimcmg", "bsimcmg_va"),
        ("bsimsoi", "bsimsoi_va"),
    ] {
        let path = format!("{library}.osdi");
        let Some(lib) = [dir.join("osdi").join(&path), dir.join(&path)]
            .into_iter()
            .find(|p| p.is_file())
        else {
            continue;
        };
        let measure = |copies| {
            let csv = run(
                &format!(
                    "native
.model np {model}
Vd d 0 1.2
Vg g 0 0.8
M1 d g 0 0 np m={copies}
.save i(Vd) @m1[ids] @m1[cgg] @m1[qg] @m1[gm] @m1[gds]
.op
.end"
                ),
                &["op", "case.sp", "--osdi", lib.to_str().unwrap()],
            );
            csv.lines()
                .last()
                .unwrap()
                .split(',')
                .map(|x| x.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        for (total, single) in measure(3).into_iter().zip(measure(1)) {
            close(total, 3. * single, 1e-10);
        }
    }
}

fn csv_fields<'a>(csv: &'a str, pattern: &str) -> Vec<&'a str> {
    csv.lines()
        .find(|line| line.contains(pattern))
        .unwrap_or_else(|| panic!("missing {pattern} in {csv}"))
        .split(',')
        .collect()
}

#[test]
fn rf_card_columns_agree_with_noise_adjoint_and_complex_difference() {
    let deck = "coupled noise
V1 in 0 DC 0 AC 1
R1 in a 1k m=2
L1 a out 100u m=2
L2 b 0 1m
R2 b out 2k
K1 L1 L2 0.3
G1 out 0 out 0 1m m=2
C1 out 0 1n m=3
.noise V(out) V1 LIN 1 100k 100k
.end";
    let reported = run(deck, &["noise", "case.sp", "--sens"]);
    let reference = run(deck, &["sens", "case.sp", "--analysis", "noise"]);
    for (name, value) in [
        ("r1", 1000.),
        ("l1", 1e-4),
        ("c1", 1e-9),
        ("g1", 1e-3),
        ("k1", 0.3),
    ] {
        let row = csv_fields(&reported, name);
        close(row[5].parse().unwrap(), value, 1e-13);
        close(
            row[6].parse().unwrap(),
            csv_fields(&reference, name)[3].parse().unwrap(),
            1e-11,
        );
    }
    let deck = "ports
P1 a 0 port=1 z0=50
P2 b 0 port=2 z0=50
R1 a b 10
C1 b 0 1p m=2
.sp LIN 1 1g 1g
.end";
    let s = run(deck, &["sp", "case.sp", "--sens"]);
    let row = s
        .lines()
        .find(|line| line.contains("s11") && line.contains("c1"))
        .unwrap()
        .split(',')
        .collect::<Vec<_>>();
    close(row[7].parse().unwrap(), 1e-12, 1e-14);
    let response = |v| {
        let s = run(&deck.replace("1p", v), &["sp", "case.sp"]);
        let cells = s.lines().last().unwrap().split(',').collect::<Vec<_>>();
        [1, 2].map(|i| cells[i].parse::<f64>().unwrap())
    };
    let (a, b) = (response("0.999p"), response("1.001p"));
    for i in 0..2 {
        close(row[8 + i].parse().unwrap(), (b[i] - a[i]) / 2e-15, 1e-6);
    }
}

#[test]
fn switched_and_analog_card_gradients_match_perturbations() {
    let sw = "switched RC
Vin vin 0 1
Vg g 0 pulse(0 1 0 20n 20n 400n 1u)
S1 vin out g 0 sm
R1 out 0 4k m=4
C1 out 0 50p m=2
.model sm sw(ron=1k roff=1meg vt=0.5 vh=0)
.tran 2n 100n
.end";
    let amp = "Asymmetric MOS amplifier
Vdd dd 0 1.8
Vss ss 0 0
Vp ip 0 .75
Vn in 0 .72
M1 out ip ss ss n w=12u l=1u
M2 out in ss ss n w=3u l=1u
Rload dd out 10k m=2
Cout out ss 1p m=2
.model n nmos(level=1 vto=0.4 kp=180u lambda=0.08)
.end";
    for (deck, args, metric, params) in [
        (
            sw,
            &["swcap", "case.sp"][..],
            "saltation",
            [("r1", "4k", 4000.), ("c1", "50p", 5e-11)],
        ),
        (
            amp,
            &[
                "fom",
                "analog",
                "case.sp",
                "--freq",
                "1meg",
                "--param",
                "Rload,Cout",
            ][..],
            "\ngain_db",
            [("rload", "10k", 1e4), ("cout", "1p", 1e-12)],
        ),
    ] {
        let text = run(deck, args);
        for (name, literal, value) in params {
            let row = text
                .split_once(metric)
                .unwrap()
                .1
                .lines()
                .find(|line| line.trim_start().starts_with(name))
                .unwrap()
                .split_whitespace()
                .collect::<Vec<_>>();
            close(row[1].parse().unwrap(), value, 1e-12);
            let side = |scale: f64| {
                let t = run(
                    &deck.replace(literal, &format!("{:e}", value * scale)),
                    args,
                );
                t.split_once(metric)
                    .unwrap()
                    .1
                    .split_once('=')
                    .unwrap()
                    .1
                    .split_whitespace()
                    .next()
                    .unwrap()
                    .parse::<f64>()
                    .unwrap()
            };
            close(
                row[2].parse().unwrap(),
                (side(1.001) - side(0.999)) / (0.002 * value),
                5e-5,
            );
        }
    }
}

#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

fn rpc(calls: &str) -> json::Json {
    let mut server = zams_cli::rpc_core::RpcServer::new();
    let mut reply = String::new();
    for line in calls.trim().lines() {
        reply = server.handle_line(line).unwrap();
        assert!(!reply.contains(r#""error":"#), "{reply}");
    }
    json::parse(&reply)
}

#[test]
fn multiplied_current_uses_one_card_in_sens_hb_and_rpc() {
    let circuit = "I1 0 out 1m m=3\nR1 out 0 1k";
    let deck = format!("* parallel drive\n{circuit}\n.tran 1n 10n\n.sens v(out)\n.end");
    for args in [
        &["sens", "case.sp"][..],
        &["sens", "case.sp", "--analysis", "tran"],
    ] {
        let csv = run(&deck, args);
        assert_eq!(csv_fields(&csv, "i1.dc"), [r#""i1.dc""#, "0.001", "3000"]);
    }

    // At harmonic zero the Fourier coefficient is the DC voltage.
    let hb = run(
        &format!("* driven HB\n{circuit}\nV1 in 0 sin(0 1 1k)\nR2 in 0 1k\n.end"),
        &[
            "hb",
            "case.sp",
            "--fund",
            "1k",
            "--sens",
            "v(out)",
            "--sens-harmonics",
            "0",
        ],
    );
    let row = csv_fields(&hb, "i1.dc");
    assert_eq!([row[4], row[7]], ["0.001", "3000"]);

    for (drive, analysis, name, card) in [
        ("1m", "op", "i1.dc", 0.001),
        ("1m", "tran", "I1.DC", 0.001),
        ("DC 1m SIN(2m 1m 1meg)", "op", "i1.dc", 0.001),
        ("DC 1m SIN(2m 1m 1meg)", "tran", "i1.offset", 0.002),
        ("SIN(1m 2m 1meg)", "tran", "i1", 0.001),
        ("PULSE(1m 2m 1n 1n 1n 2n 20n)", "tran", "i1.lo", 0.001),
    ] {
        let deck = zams_cli::quote_json(&format!("{}\n.tran 1n 10n", circuit.replace("1m", drive)));
        let report = rpc(&format!(
            r#"
{{"jsonrpc":"2.0","id":1,"method":"session.open"}}
{{"jsonrpc":"2.0","id":2,"method":"session.load_deck","params":{{"session":1,"deck":{deck}}}}}
{{"jsonrpc":"2.0","id":3,"method":"sens.gradient","params":{{"session":1,"analysis":"{analysis}","objective":"v(out)","parameters":["{name}"]}}}}"#
        ));
        let result = &report["result"];
        assert_eq!(result["nominal"][name].number(), card, "{report:?}");
        assert_eq!(result["gradients"][name].number(), 3000., "{report:?}");
        if drive == "1m" {
            assert_eq!(result["objective"].number(), 3.);
        }
    }
}

#[test]
fn multiplied_sine_scales_hb_amplitude_but_not_phase() {
    let csv = run(
        "* parallel sine\nI1 0 out sin(1m 2m 1k) m=3\nR1 out 0 1k\n.end",
        &["hb", "case.sp", "--fund", "1k", "--sens", "v(out)"],
    );
    // Positive-frequency coefficient of a sine is -j times half its peak.
    let amplitude = csv_fields(&csv, "i1.amplitude");
    assert_eq!([amplitude[4], amplitude[8]], ["0.002", "-1500"]);
    close(csv_fields(&csv, "i1.phase")[10].parse().unwrap(), 1., 1e-12);
}

#[test]
fn rpc_switch_resistance_uses_the_inherited_card_axis() {
    let report = rpc(r#"
{"jsonrpc":"2.0","id":1,"method":"session.open"}
{"jsonrpc":"2.0","id":2,"method":"session.load_deck","params":{"session":1,"deck":"V1 a 0 1\n.model sm sw(ron=1k roff=1meg vt=0.5 vh=0.1)\n.subckt cell p q\nS1 p q p 0 sm\n.ends\nX1 a out cell m=3\nR1 out 0 1k"}}
{"jsonrpc":"2.0","id":3,"method":"sens.gradient","params":{"session":1,"objective":"v(out)","parameters":["x1.s1.ron"]}}"#);
    // Vout = R1 / (R1 + Ron/3).
    let result = &report["result"];
    assert_eq!(result["nominal"]["x1.s1.ron"].number(), 1000.);
    close(result["gradients"]["x1.s1.ron"].number(), -0.0001875, 1e-12);
}

#[test]
fn rpc_transient_card_axes_match_perturbations() {
    let calls = r#"
{"jsonrpc":"2.0","id":1,"method":"session.open"}
{"jsonrpc":"2.0","id":2,"method":"session.load_deck","params":{"session":1,"deck":"V1 in 0 pwl(0 0 1n 1)\nR1 in a 1k m=2\nL1 a out 100n m=2\nC1 out 0 1p m=3\n.options method=trbdf2\n.tran 20p 3n"}}
{"jsonrpc":"2.0","id":3,"method":"sens.gradient","params":{"session":1,"objective":"v(out)","parameters":["r1","l1","c1"],"fixed_step":1e-11}}"#;
    let report = rpc(calls);
    for (name, literal, value) in [
        ("r1", "1k", 1000.),
        ("l1", "100n", 1e-7),
        ("c1", "1p", 1e-12),
    ] {
        let side = |scale: f64| {
            rpc(&calls.replace(literal, &format!("{:e}", value * scale)))["result"]["objective"]
                .number()
        };
        close(report["result"]["nominal"][name].number(), value, 1e-14);
        close(
            report["result"]["gradients"][name].number(),
            (side(1.001) - side(0.999)) / (0.002 * value),
            1e-5,
        );
    }
}

#[test]
fn pjf_bias_and_transient_currents_are_positive_into_each_pin() {
    let deck = "* P-channel JFET
Vd d 0 -5
Vg g 0 0
Vs s 0 0
J1 d g s jm
.model jm pjf(vto=-1 beta=1m is=1n)
.save i(Vd) i(Vg) i(Vs) @j1[id] @j1[ig] @j1[is]";
    for (mode, card) in [("op", ".op"), ("sim", ".tran 1n 5n")] {
        let csv = run(&format!("{deck}\n{card}\n.end"), &[mode, "case.sp"]);
        let row = csv.lines().last().unwrap().split(',').collect::<Vec<_>>();
        let values = &row[usize::from(mode == "sim")..];
        let [vd, vg, vs, id, ig, is] =
            [0, 1, 2, 3, 4, 5].map(|i| values[i].parse::<f64>().unwrap());
        // The channel conducts from source to drain. Each isolated pin
        // must balance its own voltage source, including gate leakage.
        assert!(id < 0. && ig > 0. && is > 0., "{csv}");
        for (pin, branch) in [(id, vd), (ig, vg), (is, vs)] {
            close(pin, -branch, 1e-10);
        }
    }
}

#[test]
fn junction_currents_follow_bias_and_savecurrents() {
    let deck = "bias
Vc c 0 5
Vb b 0 0.65 ac 1
Q1 c b 0 qm
D1 b 0 dm
J1 c 0 0 jm
.model qm npn(is=1e-15 bf=100)
.model dm d(is=1e-15)
.model jm njf(vto=-1)
.options savecurrents";
    for (mode, card) in [
        ("op", ".op"),
        ("dc", ".dc Vb 0.6 0.65 0.05"),
        ("ac", ".ac dec 1 1k 1k"),
    ] {
        let csv = run(&format!("{deck}\n{card}\n.end"), &[mode, "case.sp"]);
        let header = csv.lines().next().unwrap().split(',').collect::<Vec<_>>();
        let row = csv.lines().last().unwrap().split(',').collect::<Vec<_>>();
        let current = |name| {
            let i = header
                .iter()
                .position(|label| label.contains(name))
                .unwrap_or_else(|| panic!("missing {name} in {csv}"));
            row[i].parse::<f64>().unwrap()
        };
        let q = ["@q1[ic]", "@q1[ib]", "@q1[ie]", "@q1[is]"].map(current);
        let j = ["@j1[id]", "@j1[ig]", "@j1[is]"].map(current);
        close(current("@d1[id]"), 8.204694e-5, 1e-6);
        close(q[0], 8.204694e-5, 1e-6);
        close(j[0], 1e-4, 1e-6);
        assert!(q.iter().sum::<f64>().abs() < 1e-15 && j.iter().sum::<f64>().abs() < 1e-15);
    }
    for (probe, expected) in [
        ("@q1[ic]", 8.204694e-5),
        ("@d1[id]", 8.204694e-5),
        ("@j1[id]", 1e-4),
    ] {
        for (analysis, measurement) in [
            (".dc Vb 0.6 0.65 0.05", format!(".meas dc x max {probe}")),
            (".ac dec 1 1k 1k", format!(".meas ac x find {probe} at=1k")),
            (".tran 1n 10n", format!(".meas tran x max {probe}")),
        ] {
            let text = run(
                &format!(
                    "{}\n{analysis}\n{measurement}\n.end",
                    deck.replace(".options savecurrents", "")
                ),
                &["case.sp"],
            );
            let value = text
                .split_once("x = ")
                .unwrap()
                .1
                .split_whitespace()
                .next()
                .unwrap();
            close(value.parse().unwrap(), expected, 1e-6);
        }
    }
}
