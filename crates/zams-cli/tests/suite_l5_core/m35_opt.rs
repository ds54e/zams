#[path = "../../../../bench/opt/mod.rs"]
mod driver;
use driver::*;
use zams_cli::campaign::StartMode;
const WEIGHTS: [f64; 4] = [1., 2., 0.5, 0.125];

fn fixture(src: &str, row: &str) -> (Temp, Case) {
    let temp = Temp::write(&format!(
        "* adversarial\n.param proc=1 rail=1.8\n{src}\n.end\n"
    ));
    let c = Case::new(&temp.0, row, WEIGHTS);
    (temp, c)
}
const RC: &str = ".param rr=1k
V1 in 0 pulse(0 1 0.1n 0.1n 0.1n 20n 40n)
R1 in out {rr}
C1 out 0 1p
.tran 0.4n 3n";
const DIVIDER: &str = ".param rr=1k
V1 in 0 {rail}
R1 in out {rr}
R2 out 0 1k";

#[test]
fn adaptive_gradient_noise_never_causes_false_stall() {
    let (_f, c) = fixture(
        RC,
        "adaptive tran rise(out,0.5);v(out) 0:8.415e-10 0.9429:1",
    );
    let r = c.invoke(&c.deck, 0, None, true).unwrap();
    assert!(r.work.rejected > 0);
    assert_eq!((r.work.taped, r.work.reverse, r.work.plain), (1, 2, 0));
    assert!(r.columns[0][0] > 0. && r.columns[0][1] < 0.);
    let o = optimize(&c, Method::Adjoint);
    assert!(o.initial > 0. && o.passed, "{}", o.status);
    assert_eq!(o.bits.len(), 18);
}

#[test]
fn nf_snap_across_bin_edge_reelaborates() {
    let src = ".param wo=4u nf=2
V1 dd 0 1.8
V2 g 0 0.8
R1 dd out 5k
.model nch.1 nmos level=1 lmin=0 lmax=2u wmin=0 wmax=2u vto=0.4 kp=100u
.model nch.2 nmos level=1 lmin=0 lmax=2u wmin=2u wmax=5u vto=0.6 kp=100u
M1 out g 0 0 nch w={wo/nf} l=1u m={nf}";
    let row = "snap dc v(out) 1.7:1.9";
    let (_f, c) = fixture(src, row);
    let at = c.start();
    for w in [4e-6_f64.next_down(), 4e-6, 4e-6_f64.next_up()] {
        let mut x = at.clone();
        x[0] = (w - 2e-6) / 6e-6;
        let r = c.invoke(&c.deck, 4, Some(&x), true).unwrap();
        // The router deliberately treats a few rounding units as equality.
        assert_eq!(r.cells[0].model, "nch.2");
        assert!((r.columns[0][0] + 1e4).abs() < 0.01);
    }
    let mut x = at;
    x[1] = 2. / 3.;
    let r = c.invoke(&c.deck, 4, Some(&x), true).unwrap();
    assert_eq!(r.cells[0].model, "nch.1");
    assert!(r.y[0] < 1.7);
    assert_eq!(r.methods, ["adjoint"]);
    assert!((r.columns[0][0] + 4e4).abs() < 0.01);
    for (edge, msg) in [("2.1u", "bin gap"), ("1.9u", "bin overlap")] {
        let s = src.replace("wmin=2u", &format!("wmin={edge}")).replace(
            "wmax=2u",
            if edge == "1.9u" {
                "wmax=2.1u"
            } else {
                "wmax=1.9u"
            },
        );
        let (_f, c) = fixture(&s, row);
        assert!(c
            .invoke(&c.deck, 4, None, true)
            .unwrap_err()
            .1
            .contains(msg));
    }
}

#[test]
fn dormant_corner_flips_after_snap() {
    let (_f, c) = fixture(
        ".param wo=1 m=2
V1 in 0 {0.6+0.1*m-0.1*proc-0.1*rail}
R1 in out {wo}
R2 out 0 1meg",
        "dormant dc v(out) 0.405:1",
    );
    let mut e = Evaluation::new(&c);
    let mut x = c.start();
    x[0] = 1. / 6.;
    let p = e.forward(&x, Phase::Initial).unwrap();
    assert!(p.closed() && !p.active(&c)[8]);
    let snaps = e.snaps(&p);
    assert_eq!(snaps.len(), 2);
    let bad = e.forward(&snaps[0], Phase::Snap).unwrap();
    assert_eq!(
        bad.g
            .as_chunks::<2>()
            .0
            .iter()
            .filter(|g| g[0] > 0.)
            .count(),
        1
    );
    assert!(bad.active(&c)[8]);
    assert!(!e.cold(&bad.x, StartMode::Cold).unwrap().closed());
    assert!(e.cold(&snaps[1], StartMode::Cold).unwrap().closed());
}

#[test]
fn unsupported_gradient_uses_charged_fd() {
    let (_f, c) = fixture(
        ".param beta=100u
V1 dd 0 1.8
V2 g 0 0.8
R1 dd out 5k
.model nch nmos level=1 vto=0.4 kp={beta}
M1 out g 0 0 nch w=4u l=1u",
        "unsupported dc v(out);i(v1) 1:1.9 -1:0",
    );
    let r = c.invoke(&c.deck, 4, None, true).unwrap();
    assert_eq!(r.methods, ["central_fd"]);
    assert_eq!(r.columns[0].len(), 2);
    assert!((r.columns[0][0] + 1600.).abs() < 0.01 && r.columns[0][1].abs() > 0.3);
    assert_eq!(
        (r.work.plain, r.work.central, r.work.reverse, r.work.stencil),
        (3, 2, 0, 2)
    );
    assert_eq!(r.work.cost(WEIGHTS), 3.25);
}

#[test]
fn ledger_and_cold_signoff_are_exact() {
    let (_f, mut c) = fixture(DIVIDER, "ledger dc v(out) 1:1.5");
    let mut ledger = Ledger::default();
    let plain = Count {
        plain: 1,
        ..Count::default()
    };
    ledger.charge(Phase::Trial, 0, plain, None);
    ledger.rejected += 1;
    ledger.charge(
        Phase::Trial,
        1,
        plain,
        Some("injected Newton failure".into()),
    );
    ledger.charge(
        Phase::Polish,
        0,
        Count {
            taped: 1,
            reverse: 2,
            stencil: 2,
            replay: 3,
            ..Count::default()
        },
        None,
    );
    ledger.charge(Phase::Signoff, 0, plain, None);
    assert_eq!(ledger.count.cost(WEIGHTS), 9.25);
    assert_eq!(ledger.failures.len(), 1);
    let mut e = Evaluation::new(&c);
    let x = c.start();
    let mut poison = e.forward(&x, Phase::Initial).unwrap();
    poison.g.fill(-1.);
    for r in &mut poison.readings {
        r.y.fill(1.2)
    }
    e.best = Some(poison);
    assert!(!e.cold(&x, StartMode::Cold).unwrap().closed());
    let reference = optimize(&c, Method::Adjoint);
    assert!(reference.passed, "{}", reference.status);
    assert_eq!(reference.fe, 9. * (1. + 1. + 0.5 + 0.25 + 1. + 1.));
    let sized = Temp::write(&reference.deck);
    for workers in 1..=20 {
        c.threads = workers;
        let o = optimize(&c, Method::Adjoint);
        assert_eq!(o.trace, reference.trace);
        assert_eq!(o.ledger, reference.ledger);
        assert_eq!(o.deck, reference.deck);
        assert_eq!(o.bits, reference.bits);
        for (k, bits) in o.bits.iter().enumerate() {
            let r = c.invoke(&sized.0, k, None, false).unwrap();
            assert_eq!(r.y[0].to_bits(), *bits);
        }
    }
}

#[test]
fn adjoint_search_is_bit_exact_on_the_suite_at_one_through_twenty_workers() {
    let mut updated = false;
    for mut c in Case::suite() {
        let reference = optimize(&c, Method::Adjoint);
        updated |= reference
            .trace
            .iter()
            .any(|t| t.starts_with("multipliers "));
        for workers in 2..=20 {
            c.threads = workers;
            let run = optimize(&c, Method::Adjoint);
            assert_eq!(run.trace, reference.trace, "{} at {workers}", c.name);
            assert_eq!(run.ledger, reference.ledger);
            assert_eq!(run.fe.to_bits(), reference.fe.to_bits());
            assert_eq!(run.status, reference.status);
            assert_eq!(run.deck, reference.deck);
            assert_eq!(run.bits, reference.bits);
        }
    }
    assert!(updated, "expected at least one multiplier update");
}

#[test]
fn exhausted_search_and_extraction_warning() {
    let (_f, mut c) = fixture(DIVIDER, "honesty dc v(out) 3:4");
    c.budget = 40.;
    let o = optimize(&c, Method::Adjoint);
    assert!(!o.passed && !o.status.to_ascii_lowercase().contains("infeasible"));
    for field in [
        "NO_FEASIBLE_POINT_FOUND",
        "worst=",
        "best=",
        "corner=",
        "spec=",
        "FE=",
        "stop=",
        "solver_failures=",
    ] {
        assert!(o.status.contains(field))
    }
    let dspf = Temp::write("*|NET out 0\nCwire out 0 1p\n");
    let path = dspf.0.with_extension("dspf");
    std::fs::rename(&dspf.0, &path).unwrap();
    let file = Temp(path);
    c.parasitics = Some(file.0.clone());
    c.limits = vec![[1., 1.5]];
    let o = optimize(&c, Method::Adjoint);
    assert!(o.passed, "{} {:?}", o.status, o.ledger.failures);
    assert!(
        o.status.contains("pre-layout")
            && o.status.contains("parasitics extracted from old geometry")
    );
}

fn median(mut values: VecF) -> f64 {
    values.sort_by(f64::total_cmp);
    (values[(values.len() - 1) / 2] + values[values.len() / 2]) * 0.5
}

fn score(o: &Outcome) -> f64 {
    if o.passed {
        o.fe
    } else {
        BUDGET
    }
}
fn campaign(c: Case) -> (String, [f64; 3], bool) {
    assert!((10..=40).contains(&c.vars.len()) && c.corners.len() >= 9);
    let opt = optimize(&c, Method::Adjoint);
    let sqp = optimize(&c, Method::FdSqp);
    let seeds: Vec<_> = (1..=5).map(|s| optimize(&c, Method::Cma(s))).collect();
    let mut log = String::new();
    for (i, o) in std::iter::once(&opt)
        .chain(std::iter::once(&sqp))
        .chain(&seeds)
        .enumerate()
    {
        assert_eq!(o.initial.to_bits(), opt.initial.to_bits());
        assert!(
            o.initial.is_finite() && o.initial > 0.,
            "{} {:?}",
            c.name,
            o.ledger.failures
        );
        assert_eq!(o.fe, o.ledger.count.cost(c.weights));
        if o.passed {
            assert_eq!(o.bits.len(), c.corners.len() * c.limits.len());
            assert!(o
                .ledger
                .records
                .iter()
                .rev()
                .take(c.corners.len())
                .all(|(p, _, _, fail)| *p == Phase::Signoff && !fail));
        }
        let count = o.ledger.count;
        let phases = [
            Phase::Initial,
            Phase::Gradient,
            Phase::Trial,
            Phase::ForwardFd,
            Phase::Edge,
            Phase::Snap,
            Phase::Polish,
            Phase::Signoff,
        ]
        .map(|phase| {
            o.ledger
                .records
                .iter()
                .filter(|(p, _, _, _)| *p == phase)
                .count()
        });
        log.push_str(&format!(
            "run {} {} {} {} {} {} {} {} {} {} {} {} {} {:?} {:?} {}\n",
            c.name,
            i,
            o.passed,
            o.fe,
            count.plain,
            count.taped,
            count.reverse,
            count.stencil,
            count.central,
            count.replay,
            count.accepted,
            count.rejected,
            o.ledger.rejected,
            phases,
            o.bits,
            o.status
        ));
    }
    let cma = median(seeds.iter().map(score).collect());
    let fd = score(&sqp);
    let ratios =
        [cma, fd, cma.min(fd)].map(|baseline| if opt.passed { baseline / opt.fe } else { 0. });
    log.push_str(&format!(
        "row {} {} {} {} {} {} {} {} {} {} {} {}\n",
        c.name,
        c.vars.len(),
        opt.passed,
        opt.fe,
        cma,
        fd,
        ratios[0],
        ratios[1],
        ratios[2],
        seeds.iter().filter(|o| o.passed).count(),
        sqp.passed,
        opt.initial
    ));
    (log, ratios, opt.passed)
}

#[test]
fn twelve_circuit_fe_benchmark() {
    let cases = Case::suite();
    assert_eq!(cases.len(), 12);
    let mut rows = Vec::new();
    for chunk in cases.chunks(6) {
        let joins: Vec<_> = chunk
            .iter()
            .cloned()
            .map(|c| std::thread::spawn(move || campaign(c)))
            .collect();
        for j in joins {
            let item = j.join().unwrap();
            print!("{}", item.0);
            rows.push(item);
        }
    }
    let closed = rows.iter().filter(|r| r.2).count();
    let ratios = [0, 1, 2].map(|i| median(rows.iter().map(|r| r.1[i]).collect()));
    let meets_speed_target = ratios.iter().all(|&r| r >= 5.);
    println!("gate {closed}/12 medians {ratios:?} meets_speed_target={meets_speed_target}");
    assert!(closed >= 10, "only {closed}/12 circuits closed");
    let zams = || std::process::Command::new(env!("CARGO_BIN_EXE_zams"));
    let help = zams().arg("--help").output().unwrap();
    let opt = std::str::from_utf8(&help.stdout)
        .unwrap()
        .lines()
        .find(|line| line.split_whitespace().next() == Some("opt"))
        .expect("opt missing from --help");
    assert!(opt.contains("adjoint gradients"), "{opt}");
    let out = zams().arg("opt").output().unwrap();
    assert_eq!(out.status.code(), Some(2), "{out:?}");
    assert!(out.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("missing SPICE deck"),
        "{out:?}"
    );
}

fn design(deck: &Temp, args: &[&str]) -> (Reading, String) {
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("sens")
        .arg(&deck.0)
        .arg("--design")
        .args(args)
        .args(["--threads", "1"])
        .output()
        .unwrap();
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{args:?} {stderr}");
    (
        read_report(std::str::from_utf8(&output.stdout).unwrap()).unwrap(),
        stderr,
    )
}

#[test]
fn design_crossings_include_the_right_limit_of_source_jumps() {
    let deck = Temp::write(
        "* divider with two jumps followed by a ramp
.param rr=1k
V1 in 0 PWL(0 0 1n 0 1n 1 2n 1 2n 0 3n 0 4n 1 5n 0)
R1 in x {rr}
R2 x 0 1k
.tran 1n 5n
.end\n",
    );
    let args = [
        "rr",
        "--analysis",
        "tran",
        "--probe",
        "rise(x,0.25);fall(x,0.25)",
    ];
    let (r, _) = design(&deck, &args);
    // Both sides of the resistor stencil cross at the source breakpoints.
    assert_eq!(r.y, [1e-9, 2e-9]);
    assert_eq!(r.columns[0], [0., 0.]);
    let (values, _) = design(&deck, &[&args[..], &["--values"]].concat());
    assert_eq!(values.y, r.y);
}

#[test]
fn design_phase_margin_keeps_the_turn_before_the_sweep() {
    // At nominal rr, T(s) = 8.85 / (1 + 0.001 s)^3. The sweep starts
    // after the negative-real crossing but before unity.
    let deck = Temp::write(
        "* three buffered poles
.param rr=1k
Rp p 0 {rr}
Rn n 0 1k
G1 0 a n 0 1m
R1 a 0 1k
C1 a 0 1u
G2 0 b a 0 1m
R2 b 0 1k
C2 b 0 1u
G3 p 0 b 0 17.7m
C3 p 0 2u
Vprobe p n 0
.stb Vprobe dec 100 280 1k
.end\n",
    );
    let args = ["rr", "--analysis", "stb", "--probe", "pm"];
    let w = (8.85_f64.powf(2. / 3.) - 1.).sqrt();
    let pm = 180. - 3. * w.atan().to_degrees();
    let (r, _) = design(&deck, &args);
    assert_eq!(r.methods, ["adjoint"]);
    assert!((r.y[0] - pm).abs() < 1e-9, "{r:?}");
    let at = |rr: &str| {
        design(&deck, &[&args[..], &["--values", "--set", rr]].concat())
            .0
            .y[0]
    };
    assert!((at("rr=1k") - pm).abs() < 1e-9);
    let fd = (at("rr=1000.01") - at("rr=999.99")) / 0.02;
    assert!((r.columns[0][0] / fd - 1.).abs() < 1e-7);
}

// The two reference runs each elaborate a fresh deck and adapt their own
// transient grid. Use the actual spacing of the representable endpoints.
fn resistor_fd(body: &str, args: &[&str]) -> (Reading, f64) {
    let deck = Temp::write(&format!("* pullback\n.param rr=1k\n{body}\n.end\n"));
    let side = |x: f64| {
        let set = format!("rr={x:e}");
        let mut flags = args.to_vec();
        flags.extend(["--values", "--set", &set]);
        design(&deck, &flags).0.y[0]
    };
    let (lo, hi) = (999.99, 1000.01);
    let fd = (side(hi) - side(lo)) / (hi - lo);
    assert_ne!(fd, 0., "{body}");
    (design(&deck, args).0, fd)
}

#[test]
fn scaled_resistors_use_effective_ohms_once() {
    let divider = "V1 in 0 1\nR2 out 0 1k\nR1 in out {rr}";
    let hot = ["rr", "--probe", "v(out)", "--temp", "100"];
    for (body, args) in [
        // Bare --design must omit both implicit temperature variables.
        (format!("{divider} m=3"), &["--probe", "v(out)"][..]),
        (format!("{divider} tc1=0.01 tc2=1e-4"), &hot),
        (format!("{divider} film\n.model film R(tc1=0.01)"), &hot),
        (
            "V1 in 0 pulse(0 1 0.1n 0.1n 0.1n 20n 40n)
R1 in out {rr} m=2
C1 out 0 1p
.tran 1p 1n"
                .into(),
            &["rr", "--analysis", "tran", "--probe", "v(out)"],
        ),
    ] {
        let (r, fd) = resistor_fd(&body, args);
        assert_eq!(r.methods, ["adjoint"], "{body}");
        assert_eq!(r.work.central, 0);
        let d = r.columns[0][0];
        assert!((d / fd - 1.).abs() <= 1e-6, "{body}: {d} vs {fd}");
    }
}

fn check_charged_fd(body: &str, args: &[&str]) {
    let (r, fd) = resistor_fd(body, args);
    assert_eq!(r.methods, ["central_fd"], "{body}");
    let w = r.work;
    assert_eq!(
        (w.plain, w.central, w.stencil, w.reverse, w.taped),
        (3, 2, 2, 0, 0),
        "{body}"
    );
    assert_eq!(r.columns[0][0], fd, "{body}");
}

#[test]
fn shared_resistor_and_source_or_coupling_charge_both_solves() {
    for source in [
        "B1 0 out i={rr*1e-6}",
        "G1 0 out in 0 {rr*1e-6}",
        "F1 out 0 V1 {rr/2000}",
        "H1 aux 0 V1 {rr/2}\nR3 out aux 1k",
    ] {
        check_charged_fd(
            &format!("V1 in 0 1\nRs in 0 1k\nR1 in out {{rr}}\nR2 out 0 1k\n{source}"),
            &["rr", "--probe", "v(out)"],
        );
    }
    let ac = [
        "rr",
        "--analysis",
        "ac",
        "--start",
        "1meg",
        "--probe",
        "v(out)",
    ];
    for winding in [
        "L1 a 0 100u\nK1 L1 L2 {rr/2000}",
        "L1 a 0 {rr*1e-7}\nK1 L1 L2 0.5",
    ] {
        check_charged_fd(
            &format!("Vin in 0 0 ac 1\nR1 in a {{rr}}\nL2 out 0 100u\nR2 out 0 1k\n{winding}"),
            &ac,
        );
    }
    check_charged_fd("Vin in 0 0 ac {rr/1000}\nR1 in out {rr}\nR2 out 0 1k", &ac);
}

#[test]
fn shared_resistor_and_stability_cards_charge_both_solves() {
    for (gain, start) in [("{rr/100}", "1k"), ("10", "{rr}")] {
        check_charged_fd(
            &format!(
                "Vprobe out fb 0
E1 a 0 0 fb {gain}
R1 a out {{rr}}
C1 out 0 1p
R2 fb 0 1meg
.stb Vprobe dec 10 {start} 100g"
            ),
            &["rr", "--analysis", "stb", "--probe", "ugbw"],
        );
    }
}

#[test]
fn shared_resistor_and_transient_inputs_charge_both_solves() {
    let pulse = "pulse(0 1 0.1n 0.1n 0.1n 20n 40n)";
    for (source, timing) in [
        ("1", ".ic v(out)={rr/3000}\n.tran 5p 1n"),
        (pulse, ".tran 5p {rr*1p}"),
        (pulse, ".tran 5p 1n 0 {rr*1f}"),
        ("pulse(0 {rr/1000} 0.1n 0.1n 0.1n 20n 40n)", ".tran 5p 1n"),
    ] {
        check_charged_fd(
            &format!("V1 in 0 {source}\nR1 in out {{rr}}\nC1 out 0 1p\n{timing}"),
            &["rr", "--analysis", "tran", "--probe", "v(out)"],
        );
    }
}

#[test]
fn spaced_design_names_and_unlisted_parasitic_override() {
    let deck = Temp::write(
        "* divider
.param ll=1k w1=2k rail=1
V1 in 0 {rail}
R1 in out {ll}
R2 out 0 {w1}
.end\n",
    );
    let dspf = Temp::write("*|NET out 0\nCwire out 0 1p\n");
    let path = dspf.0.with_extension("dspf");
    std::fs::rename(&dspf.0, &path).unwrap();
    let file = Temp(path);
    let (r, stderr) = design(
        &deck,
        &[
            "ll, w1",
            "--probe",
            "v(out)",
            "--parasitics",
            file.0.to_str().unwrap(),
            "--set",
            "rail=1.5",
        ],
    );
    assert_eq!(r.methods, ["adjoint"; 2]);
    assert!(r.columns[0][0] < 0. && r.columns[1][0] > 0.);
    assert!(stderr.contains("pre-layout: parasitics extracted from old geometry"));
}

#[test]
fn shared_parameter_ac_and_dc_match_independent_solves() {
    let (_f, mut c) = fixture(
        ".param rr=1k cc=10p
Vin in 0 1 ac 1
R1 in x {rr}
R2 x out {2*rr}
R3 out 0 3k
C1 out 0 {cc}",
        "shared dc v(out);v(x) 0:1 0:1",
    );
    for mode in ["dc", "ac"] {
        c.analysis = mode.into();
        let p = c.invoke(&c.deck, 4, None, true).unwrap();
        assert_eq!(p.methods, ["adjoint", "adjoint"]);
        assert_eq!((p.work.plain, p.work.reverse), (1, 2));
        for (i, col) in p.columns.iter().enumerate() {
            let side = |h: f64| {
                let mut x = c.start();
                x[i] += h;
                c.invoke(&c.deck, 4, Some(&x), false).unwrap().y
            };
            for ((hi, lo), d) in side(1e-4).iter().zip(side(-1e-4)).zip(col) {
                let fd = (hi - lo) / (2e-4 * (c.vars[i].hi - c.vars[i].lo));
                assert!((fd - d).abs() <= 1e-6 * d.abs().max(1e-9), "{fd} vs {d}");
            }
        }
    }
}

#[test]
fn moving_stability_crossing_uses_total_derivative() {
    let (_f, c) = fixture(
        ".param rr=1k cc=1p
Vprobe out fb 0
E1 a 0 0 fb 10
R1 a out {rr}
C1 out 0 {cc}
R2 fb 0 1meg
.stb Vprobe dec 10 1k 100g",
        "loop stb pm;ugbw 90:100 1e9:2e9",
    );
    let r = c.invoke(&c.deck, 4, None, true).unwrap();
    assert_eq!(r.methods, ["adjoint", "adjoint"]);
    assert!((r.columns[1][1] * 1e-12 / r.y[1] + 1.).abs() < 1e-12);
    assert!(r.columns[0][0] > 0.);
}

#[test]
fn full_tape_mos_geometry_matches_fd() {
    let (_f, c) = fixture(
        ".param wo=4u lo=1u
Vdd dd 0 1.8
Vg g 0 pulse(0 0.8 0.1n 0.1n 0.1n 2n 4n)
R1 dd out 5k
Cl out 0 1p
.model nch nmos level=1 kp=100u vto=0.4
M1 out g 0 0 nch w={wo} l={lo}
.tran 10p 1n",
        "mos tran v(out);v(out,g) 0:2 0:2",
    );
    let r = c.invoke(&c.deck, 4, None, true).unwrap();
    assert_eq!(r.methods, ["adjoint", "adjoint"]);
    assert_eq!((r.work.taped, r.work.reverse), (1, 2));
    for (i, col) in r.columns.iter().enumerate() {
        let side = |h: f64| {
            let mut x = c.start();
            x[i] += h;
            c.invoke(&c.deck, 4, Some(&x), false).unwrap().y[0]
        };
        let fd = (side(1e-3) - side(-1e-3)) / (2e-3 * (c.vars[i].hi - c.vars[i].lo));
        assert!(
            fd != 0. && (col[0] / fd - 1.).abs() < 0.01,
            "{col:?} vs {fd}"
        );
    }
}

#[test]
fn diffusion_fd_does_not_difference_across_a_model_cliff() {
    let (_f, c) = fixture(
        ".param wo=2u
Vdd dd 0 1.8
Vg g 0 0.8
R1 dd out 5k
.model nch.1 nmos level=1 lmin=0 lmax=2u wmin=0 wmax=2u vto=0.4 kp=100u
.model nch.2 nmos level=1 lmin=0 lmax=2u wmin=2u wmax=5u vto=0.6 kp=100u
M1 out g 0 0 nch w={wo} l=1u",
        "diffusion dc v(out) 0:1.9",
    );
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("sens")
        .arg(&c.deck)
        .args([
            "--design",
            "wo",
            "--diffusion-depth",
            "100n",
            "--probe",
            "v(out)",
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let r = driver::read_report(std::str::from_utf8(&output.stdout).unwrap()).unwrap();
    assert_eq!(r.methods, ["interior_fd"]);
    assert_eq!((r.work.central, r.work.plain, r.work.stencil), (2, 3, 3));
    assert!((r.columns[0][0] + 1e4).abs() < 0.01);
}

#[test]
fn snap_enumerates_both_neighbors_for_every_discrete_axis() {
    let (_f, c) = fixture(
        ".param wo=1 nf=2 m=2 nfin=2
V1 in 0 1
R1 in 0 {wo*nf*m*nfin}",
        "integer dc i(v1) -1:0",
    );
    let mut e = Evaluation::new(&c);
    let mut x = c.start();
    x[0] = 0.5;
    let p = e.forward(&x, Phase::Initial).unwrap();
    let choices = e.snaps(&p);
    assert_eq!(choices.len(), 8);
    let integers: std::collections::BTreeSet<Vec<u32>> = choices
        .iter()
        .map(|x| c.physical(x)[1..].iter().map(|&v| v as u32).collect())
        .collect();
    assert_eq!(integers.len(), 8);
    assert!(integers.iter().flatten().all(|n| matches!(n, 2 | 3)));
}

#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

fn native(deck: &Temp, axes: &str, args: &[&str]) -> Reading {
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("sens")
        .arg(&deck.0)
        .args([
            "--design",
            axes,
            "--probe",
            "v(out)",
            "--threads",
            "1",
            "--osdi",
        ])
        .arg(osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi"))
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    read_report(std::str::from_utf8(&output.stdout).unwrap()).unwrap()
}

#[test]
fn live_bsim4_per_finger_routing_and_noise_fallback() {
    if !osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi").is_file() {
        eprintln!("optional Berkeley BSIM4 library missing");
        return;
    }
    let deck = Temp::write(
        "* BSIM4
.param wt=4u fingers=2
Vdd dd 0 1.8
Vg g 0 0.9 ac 1
R1 dd out 5k
.model nch.1 nmos level=54 version=4.8.2 lmin=0.1u lmax=2u wmin=0.1u wmax=2u vth0=0.3
.model nch.2 nmos level=54 version=4.8.2 lmin=0.1u lmax=2u wmin=2u wmax=5u vth0=0.7
M1 out g 0 0 nch w={wt} nf={fingers} l=1u
.end\n",
    );
    let wide = native(&deck, "wt", &[]);
    let narrow = native(
        &deck,
        "wt",
        &["--set", "fingers=3", "--diffusion-depth", "100n"],
    );
    assert_eq!(wide.cells[0].model, "nch.2");
    assert_eq!(narrow.cells[0].model, "nch.1");
    assert!(wide.y[0] - narrow.y[0] > 0.5);
    assert_eq!(narrow.methods, ["adjoint"]);
    assert!((wide.columns[0][0] - narrow.columns[0][0]).abs() > 1e4);
    let r = native(
        &deck,
        "wt",
        &[
            "--set",
            "fingers=3",
            "--analysis",
            "noise",
            "--start",
            "10k",
            "--source",
            "Vg",
        ],
    );
    assert_eq!(r.methods, ["central_fd"]);
    assert_ne!(r.columns[0][0], 0.);
    // Include the rejected sensitivity request and ordinary nominal solve.
    assert_eq!(
        (r.work.plain, r.work.reverse, r.work.central, r.work.stencil),
        (4, 1, 2, 2)
    );
}

#[test]
fn live_sky130_shared_length_and_two_widths() {
    let root = osdi_dir::osdi_dir();
    let pdk = root.join("pdk_models/sky130-models");
    let lod = pdk.join("models/parameters/lod.spice");
    if !root.join("osdi/bsim4_ecl.osdi").is_file() || !lod.is_file() {
        eprintln!("optional SKY130 bundle missing");
        return;
    }
    let mut src=format!("* SKY130\n.options temp=27 tnom=27 scale=1u\n.param wn=1.15 wp=2.25 lg=0.22\n.include \"{}\"\n",lod.display());
    for cell in ["nfet_01v8", "pfet_01v8"] {
        for section in ["mismatch", "tt"] {
            let path = pdk.join(format!(
                "cells/{cell}/sky130_fd_pr__{cell}__{section}.corner.spice"
            ));
            src.push_str(&format!(".include \"{}\"\n", path.display()));
        }
    }
    src.push_str(
        "Vdd dd 0 1.8
Vin in 0 0.9 ac 1
Xn out in 0 0 sky130_fd_pr__nfet_01v8 w={wn} l={lg} m=1.2
Xp out in dd dd sky130_fd_pr__pfet_01v8 w={wp} l={lg} m=1.1
Rload out 0 18000
Cload out 0 85e-15
.end\n",
    );
    let deck = Temp::write(&src);
    let r = native(&deck, "wn,wp,lg", &[]);
    assert_eq!(r.cells.len(), 2);
    assert_eq!(r.methods, ["adjoint"; 3]);
    for ((name, x), d) in [("wn", 1.15), ("wp", 2.25), ("lg", 0.22)]
        .iter()
        .zip(&r.columns)
    {
        let side = |h: f64| {
            native(
                &deck,
                name,
                &["--values", "--set", &format!("{name}={}", x + h)],
            )
            .y[0]
        };
        let fd = (side(1e-5) - side(-1e-5)) / 2e-5;
        assert!((d[0] / fd - 1.).abs() < 1e-4);
    }
}

#[test]
fn m35_1_divider_gradient_against_centered_difference() {
    for load in [250, 1000, 4000] {
        let body = format!("V1 in 0 1\nR1 in out {{rr}}\nR2 out 0 {load}");
        let (r, fd) = resistor_fd(&body, &["rr", "--probe", "v(out)"]);
        assert_eq!(r.methods, ["adjoint"]);
        let relative = (r.columns[0][0] / fd - 1.).abs();
        assert!(relative <= 2.3e-9, "{load} ohm load: {relative:e}");
    }
}

#[test]
fn design_resistor_includes_enclosing_parallel_copies() {
    for (inner, local) in [(1, 1), (3, 1), (3, 2)] {
        let body = format!(
            "V1 in 0 1
X1 in out outer m=2
.subckt outer a b
X2 a b inner m={inner}
.ends
.subckt inner a b
R1 a b {{rr}} m={local}
.ends
RL out 0 10k"
        );
        let (r, fd) = resistor_fd(&body, &["rr", "--probe", "v(out)"]);
        assert_eq!(r.methods, ["adjoint"]);
        let copies = f64::from(2 * inner * local);
        let expected = -10_000. * copies / (10_000. * copies + 1000.).powi(2);
        let d = r.columns[0][0];
        assert!(
            (d / expected - 1.).abs() < 1e-8,
            "{body}: {d} vs {expected}"
        );
        assert!((d / fd - 1.).abs() < 1e-8, "{body}: {d} vs {fd}");
    }
}

#[test]
fn design_uic_precharges_nonlinear_and_ddt_storage() {
    let solve = |storage| {
        let deck = Temp::write(&format!(
            "* discharge
.param r=1k
{storage}
R1 o 0 {{r}}
.ic v(o)=2
.tran 1n 1u uic
.end\n"
        ));
        let args = ["r", "--analysis", "tran", "--probe", "v(o)"];
        let (r, _) = design(&deck, &args);
        let (values, _) = design(&deck, &[&args[..], &["--values"]].concat());
        assert_eq!(r.y, values.y);
        assert_eq!(r.methods, ["central_fd"]);
        [r.y[0], r.columns[0][0]]
    };
    for (storage, equivalent) in [
        ("C1 o 0 C='1n*(1+2*v(o))'", "C1 o 0 Q='1n*(x+x*x)'"),
        ("B1 o 0 I={1n*ddt(v(o))}", "C1 o 0 1n"),
    ] {
        for (actual, expected) in solve(storage).into_iter().zip(solve(equivalent)) {
            assert!(
                (actual / expected - 1.).abs() < 1e-3,
                "{storage}: {actual} vs {expected}"
            );
        }
    }
}

#[test]
fn design_crossings_include_slope_jumps_at_source_corners() {
    let check = |body, probes, expected: &[f64]| {
        let deck = Temp::write(&format!(
            "* source corner\n.param r=1k\n{body}\n.tran 50n 10u\n.end\n"
        ));
        let args = ["r", "--analysis", "tran", "--probe", probes];
        let (r, _) = design(&deck, &args);
        let (values, _) = design(&deck, &[&args[..], &["--values"]].concat());
        assert_eq!(values.y, r.y);
        assert_eq!(r.y.len(), expected.len());
        for (i, &time) in expected.iter().enumerate() {
            assert!((r.y[i] - time).abs() < 1e-18, "{r:?}");
            assert_eq!(r.columns[0][i], 0.);
        }
    };
    check(
        "V1 a m PULSE(0 1 1u 0.1u 0.1u 1 2)
E1 m 0 y 0 1
V2 z 0 PULSE(0 1 5u 0.1u 0.1u 1 2)
R2 z y {r}
C2 y 0 0.3n
C1 a 0 10p
H1 e 0 V1 -50
Re e 0 1k",
        "rise(e,1m);fall(e,1m)",
        &[1e-6, 1.1e-6],
    );
    let coil = "I1 0 e PULSE(0 1m 1u .1u .1u 2u 10u)
L1 e x 10u
Re x 0 {r}";
    check(coil, "rise(e,50m)", &[1e-6]);
    // A TR-BDF2 tape used to interpolate through the jump as a smooth rise.
    check(
        &format!("{coil}\n.options method=trbdf2"),
        "rise(e,50m)",
        &[1e-6],
    );
}

#[test]
fn design_transient_coupling_difference_resolves_the_signal() {
    let deck = Temp::write(
        "* coupled inductors
.param k=0.4
V1 in 0 PULSE(0 1 1n .1n .1n 8n 20n)
R1 in a 50
L1 a x 200n
C1 x 0 1p
L2 out 0 200n
K1 L1 L2 {k}
C2 out 0 1p
R2 out 0 1000
.tran .1n 17n
.end\n",
    );
    let (r, _) = design(&deck, &["k", "--analysis", "tran", "--probe", "v(out)"]);
    assert_eq!(r.methods, ["central_fd"]);
    // Gear at reltol=1e-7 gives 4.332 and 4.900 mV at k=0.396 and 0.404.
    let reference = (4.900e-3 - 4.332e-3) / 0.008;
    let d = r.columns[0][0];
    assert!((d / reference - 1.).abs() < 0.02, "{d} vs {reference}");
}

#[test]
fn design_transient_rejects_an_unresolved_finite_difference() {
    let deck = Temp::write(
        "* discontinuous drive
.param p=1
V1 in 0 {if(p>1,1,0)}
R1 in out 1k
C1 out 0 1p
.tran 1n 10n
.end\n",
    );
    assert_unresolved_transient(&deck, "v(out)");
}

#[test]
fn design_resistor_with_variable_inherited_copies_uses_full_difference() {
    // At rr=1k the series resistance is rr / (1 + rr/1k). Its slope
    // includes the change in the number of copies and is 1/4, not 1/2.
    let (r, fd) = resistor_fd(
        "V1 in 0 1
X1 in out outer m={1+rr/1000}
.subckt outer a b
R1 a b {rr}
.ends
RL out 0 1k",
        &["rr", "--probe", "v(out)"],
    );
    assert_eq!(r.methods, ["central_fd"]);
    let d = r.columns[0][0];
    assert!((d * 9000. + 1.).abs() < 1e-8, "{r:?}");
    assert_eq!(d, fd);
}

#[test]
fn design_crossing_after_opposite_projection_keeps_the_adjoint() {
    for (current, bias, probe) in [("-1m", "2", "rise(e,-50m)"), ("1m", "-2", "fall(e,50m)")] {
        let deck = Temp::write(&format!(
            "* projection opposite to the requested edge
.param r=1k
I1 0 e PULSE(0 {current} 1u .1u .1u 20u 30u)
L1 e x 10u
Re x bias {{r}}
V1 bias 0 PWL(0 0 2u 0 4u {bias})
.options method=trbdf2
.tran 50n 5u
.end\n"
        ));
        let (r, _) = design(&deck, &["r", "--analysis", "tran", "--probe", probe]);
        // After the negative (positive) jump, the bias ramp crosses at
        // 2 us + (R * 1 mA - 50 mV) / (1 V/us) in either polarity.
        assert_eq!(r.methods, ["adjoint"], "{r:?}");
        assert!((r.y[0] - 2.95e-6).abs() < 1e-18, "{r:?}");
        assert!((r.columns[0][0] - 1e-9).abs() < 1e-18, "{r:?}");
    }
}

#[test]
fn design_transient_insensitive_probe_survives_unequal_grids() {
    // At half swing the 1 ns RC slews at 0.5 V/ns or just 5 mV/ns.
    // Each stop time splits the step counts of the initial stencil.
    for (swing, stop, probes, tolerance, slope_b) in [
        (1_f64, "1.295565n", "v(a);v(b)", 5e-5, -0.231802),
        (1., "1.295565n", "rise(a,0.5);v(b)", 5e-14, -0.231802),
        (0.01, "1.286084n", "rise(a,5m);v(b)", 5e-13, -0.00234281),
        (-0.01, "1.286084n", "fall(a,-5m);v(b)", 5e-13, 0.00234281),
    ] {
        let deck = Temp::write(&format!(
            "* independent RCs on one adaptive grid
.param p=1
V1 in 0 pulse(0 {swing} 0.1n 0.1n 0.1n 20n 40n)
R1 in a 1k
C1 a 0 1p
R2 in b {{p*500}}
C2 b 0 1p
.tran 0.4n {stop} uic
.end\n",
        ));
        let args = ["p", "--analysis", "tran", "--probe", probes];
        let steps = |set| {
            design(&deck, &[&args[..], &["--set", set, "--values"]].concat())
                .0
                .work
                .accepted
        };
        assert_ne!(steps("p=0.99999"), steps("p=1.00001"));
        let (r, _) = design(&deck, &args);
        assert_eq!(r.work.central, 6);
        // The shared ideal drive isolates a. For b, differentiate the RC
        // ramp response swing * (1 - tau/tr * (exp(-(t-tr)/tau) - exp(-t/tau))).
        let d = &r.columns[0];
        assert!(d[0].abs() < tolerance, "{r:?}");
        assert!((d[1] - slope_b).abs() < 1e-4 * swing.abs(), "{r:?}");
    }
}

#[test]
fn design_transient_stationary_point_avoids_spurious_refinement() {
    let deck = Temp::write(
        "* stationary voltage with a nonzero third derivative
.param p=1
V1 x 0 {1+(p-1)*(p-1)*p}
R1 x 0 1k
.tran 1n 10n
.end\n",
    );
    let (r, _) = design(&deck, &["p", "--analysis", "tran", "--probe", "v(x)"]);
    assert_eq!(r.work.central, 2);
    assert!(r.columns[0][0].abs() < 1e-8, "{r:?}");
}

#[test]
fn design_transient_refined_stationary_point_at_zero_volts() {
    // The unrelated RC forces refinement. Even with no integration
    // error the two central slopes of p*(p-1)^2 differ by 75%.
    let deck = Temp::write(
        "* zero-voltage stationary point
.param p=1
Vx x 0 {(p-1)*(p-1)*p}
Rx x 0 1k
V1 in 0 pulse(0 1 0.1n 0.1n 0.1n 20n 40n)
R1 in a 1k
C1 a 0 1p
.tran .4n 1.3n uic
.end\n",
    );
    let (r, _) = design(&deck, &["p", "--analysis", "tran", "--probe", "v(x)"]);
    assert_eq!(r.work.central, 6);
    assert!(r.columns[0][0].abs() < 1e-6, "{r:?}");
}

const BIN_MODELS: &str = "Vdd dd 0 1.8
Vg g 0 0.8
R1 dd out 5k
.model nch.1 nmos level=1 lmin=0 lmax=2u wmin=0 wmax=2u vto=0.4 kp=100u
.model nch.2 nmos level=1 lmin=0 lmax=2u wmin=2u wmax=5u vto=0.6 kp=100u
M1 out g 0 0 nch w={p*2u} l=1u";

#[test]
fn design_transient_refinement_stays_inside_bin_and_coupling_domain() {
    for (p, body) in [
        ("1.0005", BIN_MODELS),
        ("0.9995", "L1 a 0 1u\nL2 b 0 1u\nK1 L1 L2 {p}"),
    ] {
        // A 0.1% step leaves the cell or exceeds unity coupling. Large
        // curvature triggers refinement, but the central slope is exactly 1.
        let deck = Temp::write(&format!(
            "* narrow domain
.param p={p}
{body}
V1 x 0 {{p-{p}+1e5*(p-{p})*(p-{p})}}
R2 x 0 1k
.tran 1n 10n uic
.end\n"
        ));
        let (r, _) = design(&deck, &["p", "--analysis", "tran", "--probe", "v(x)"]);
        assert_eq!(r.methods, ["central_fd"]);
        assert!(r.work.central >= 6, "{r:?}");
        assert!((r.columns[0][0] - 1.).abs() < 1e-8, "{r:?}");
    }
}

fn unresolved_transient(body: &str, probe: &str) {
    let deck = Temp::write(&format!(
        "* discontinuous readout\n.param p=1\n{body}\n.tran .1n 5n uic\n.end\n"
    ));
    assert_unresolved_transient(&deck, probe);
}

fn assert_unresolved_transient(deck: &Temp, probe: &str) {
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("sens")
        .arg(&deck.0)
        .args(["--analysis", "tran", "--design", "p", "--probe", probe])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stderr)
        .contains("unresolved transient finite difference for p"));
}

#[test]
fn design_transient_disagreement_uses_probe_units_and_deck_tolerances() {
    // One nanosecond is significant here even though 1e-9 < vntol.
    unresolved_transient(
        "V1 x 0 pulse(0 1 {if(p>1,2n,1n)} 1n 1n 20n 40n)\nR1 x 0 1k",
        "rise(x,0.5)",
    );
    let step = "V1 x 0 {if(p>1,1n,0)}\nR1 x 0 1";
    unresolved_transient(step, "i(V1)");
    unresolved_transient(&format!("{step}\n.options vntol=1e-13"), "v(x)");
}

#[test]
fn design_transient_uppercase_crossings_reject_timing_jumps() {
    for probe in ["RISE(x,0.5)", "FALL(x,0.5)"] {
        unresolved_transient(
            "V1 x 0 pulse(0 1 {if(p>1,2n,1n)} 1n 1n 1n 40n)\nR1 x 0 1k",
            probe,
        );
    }
}

#[test]
fn design_transient_rejects_discontinuities_on_either_interior_stencil() {
    for (w, op) in [("p", ">"), ("(2-p)", "<")] {
        let models = BIN_MODELS.replace("p*2u", &format!("{w}*2u"));
        unresolved_transient(
            &format!("{models}\nV1 x 0 {{if(p{op}1,1,0)}}\nR2 x 0 1k"),
            "v(x)",
        );
    }
}

#[test]
fn design_transient_refines_inside_selected_bin() {
    let deck = Temp::write(&format!(
        "* one-sided stationary point and linear MOS width response
.param p=1
{BIN_MODELS}
Vx x 0 {{(p-1)*(p-1)*p}}
Rx x 0 1k
V1 in 0 pulse(0 1 .1n .1n .1n 20n 40n)
R3 in a 1k
C3 a 0 1p
.tran .4n 1.3n uic
.end\n"
    ));
    let (r, _) = design(
        &deck,
        &["p", "--analysis", "tran", "--probe", "v(x);v(out)"],
    );
    assert_eq!(r.methods, ["interior_fd"]);
    assert!(r.work.central > 2, "{r:?}");
    assert!(r.columns[0][0].abs() < 1e-6, "{r:?}");
    assert!((r.columns[0][1] + 0.02).abs() < 1e-7, "{r:?}");
}
