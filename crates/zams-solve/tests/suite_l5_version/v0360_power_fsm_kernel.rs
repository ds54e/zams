use zams_solve::power_fsm::{Action::*, DomainState::*, FaultOutcome::*, SensitivityVerdict::*, *};

fn config(ramp_fs: u64, t_min_dwell_fs: u64) -> PowerDomain {
    PowerDomain {
        v_off: 0.5,
        v_rec: 0.75,
        v_on: 1.0,
        t_min_dwell_fs,
        ramp_fs,
        por_release: ["clk_ok", "iso_release", "rst_n"].map(String::from).into(),
        isolation: vec![("a".into(), false), ("b".into(), true)],
    }
}

fn one(ramp: u64, dwell: u64) -> PowerFsm {
    PowerFsm::new(vec![config(ramp, dwell)]).unwrap()
}

fn step(fsm: &mut PowerFsm, t: u64, v: f64, expected: DomainState) -> Vec<Action> {
    let events = fsm.tick(t, &[v]).unwrap();
    assert_eq!(fsm.states()[0].0, expected, "at {t} fs");
    events.into_iter().map(|e| e.action).collect()
}

#[test]
fn rejects_bad_thresholds_and_ports() {
    let reject = |cfg, exit| assert_eq!(PowerFsm::new(vec![cfg]).err().unwrap().exit_code, exit);
    for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        reject(
            PowerDomain {
                v_on: v,
                ..config(0, 0)
            },
            2,
        );
        reject(
            PowerDomain {
                v_off: v,
                ..config(0, 0)
            },
            2,
        );
        reject(
            PowerDomain {
                v_rec: v,
                ..config(0, 0)
            },
            3,
        );
    }
    for v in [0.5, 0.5_f64.next_down()] {
        reject(
            PowerDomain {
                v_on: v,
                ..config(0, 0)
            },
            2,
        );
    }
    for v in [0.5_f64.next_down(), 1.0_f64.next_up()] {
        reject(
            PowerDomain {
                v_rec: v,
                ..config(0, 0)
            },
            3,
        );
    }
    for v in [0.5, 1.0] {
        PowerFsm::new(vec![PowerDomain {
            v_rec: v,
            ..config(0, 0)
        }])
        .unwrap();
    }
    for port in ["", " ", "clk_ok", "a"] {
        let mut cfg = config(0, 0);
        cfg.por_release.push(port.into());
        reject(cfg, 3);
    }
}

#[test]
fn one_ulp_thresholds_and_immediate_ramp() {
    let mut f = one(0, 0);
    step(&mut f, 0, 1.0_f64.next_down(), Off);
    assert_eq!(
        step(&mut f, 1, 1.0, On),
        vec![
            State(Ramp),
            ReleasePor("clk_ok".into()),
            ReleasePor("iso_release".into()),
            ReleasePor("rst_n".into()),
            State(On),
            Clamp("a".into(), None),
            Clamp("b".into(), None)
        ]
    );
    step(&mut f, 2, 0.5_f64.next_up(), On);
    step(&mut f, 3, 0.5, On);
    assert_eq!(
        step(&mut f, 4, 0.5_f64.next_down(), Brownout),
        vec![
            State(Brownout),
            AssertPor,
            Clamp("a".into(), Some(false)),
            Clamp("b".into(), Some(true))
        ]
    );
    step(&mut f, 5, 0.75_f64.next_down(), Brownout);
    step(&mut f, 6, 0.75, Ramp);
    step(&mut f, 7, 1.0_f64.next_up(), On);
    step(&mut f, 8, 0.0, Brownout);
    step(&mut f, 9, 0.75_f64.next_up(), Ramp);
}

#[test]
fn dwell_from_brownout_entry_without_time_wrap() {
    for dwell in [0, 1, 2, 1_000_000_000_000, u64::MAX - 1] {
        let mut f = one(0, dwell);
        step(&mut f, 0, 1.0, On);
        step(&mut f, 1, 0.0, Brownout);
        if dwell > 1 {
            step(&mut f, dwell, 1.0, Brownout);
        }
        step(&mut f, 1 + dwell.max(1), 1.0, On);
    }
    let mut f = one(0, u64::MAX);
    step(&mut f, 0, 1.0, On);
    step(&mut f, 1, 0.0, Brownout);
    step(&mut f, u64::MAX, 1.0, Brownout);
}

#[test]
fn qualification_restarts_and_interrupted_ramp_reasserts() {
    let mut f = one(6, 0);
    assert_eq!(
        step(&mut f, 0, 1.0, Off),
        vec![
            State(Off),
            AssertPor,
            Clamp("a".into(), Some(false)),
            Clamp("b".into(), Some(true))
        ]
    );
    step(&mut f, 5, 1.0_f64.next_down(), Off);
    step(&mut f, 6, 1.0, Off);
    step(&mut f, 11, 1.0, Off);
    step(&mut f, 12, 1.0, Ramp);
    assert_eq!(step(&mut f, 14, 0.5, Ramp), [ReleasePor("clk_ok".into())]);
    assert_eq!(step(&mut f, 15, 0.0, Off)[..2], [State(Off), AssertPor]);
    assert!(step(&mut f, 20, 1.0, Off).is_empty());
    step(&mut f, 26, 1.0, Ramp);
    assert_eq!(step(&mut f, 28, 1.0, Ramp), [ReleasePor("clk_ok".into())]);
}

#[test]
fn sparse_schedule_interleaves_domains_and_releases_clamps_together() {
    let mut f = PowerFsm::new(vec![config(9, 0), config(6, 0)]).unwrap();
    f.tick(0, &[1.0; 2]).unwrap();
    f.tick(9, &[1.0; 2]).unwrap();
    let events = f.tick(18, &[1.0; 2]).unwrap();
    let edges: Vec<_> = events
        .iter()
        .filter_map(|e| match &e.action {
            ReleasePor(name) => Some((e.at_fs, e.domain, name.as_str())),
            _ => None,
        })
        .collect();
    assert_eq!(
        edges,
        [
            (11, 1, "clk_ok"),
            (12, 0, "clk_ok"),
            (13, 1, "iso_release"),
            (15, 0, "iso_release"),
            (15, 1, "rst_n"),
            (18, 0, "rst_n")
        ]
    );
    for domain in 0..2 {
        assert_eq!(
            events
                .iter()
                .filter(|e| e.domain == domain
                    && e.at_fs == 18
                    && matches!(e.action, Clamp(_, None)))
                .count(),
            2
        );
    }
    assert!(f.tick(19, &[1.0; 2]).unwrap().is_empty());
}

#[test]
fn uneven_ramp_preserves_last_edge_and_tie_order() {
    for (ramp, offsets) in [(1, [0, 0, 1]), (5, [1, 3, 5])] {
        let mut f = one(ramp, 0);
        f.tick(0, &[1.0]).unwrap();
        let mut events = f.tick(ramp, &[1.0]).unwrap();
        events.extend(f.tick(2 * ramp, &[1.0]).unwrap());
        let releases: Vec<_> = events
            .iter()
            .filter_map(|e| match &e.action {
                ReleasePor(port) => Some((e.at_fs - ramp, port.as_str())),
                _ => None,
            })
            .collect();
        assert_eq!(
            releases,
            [
                (offsets[0], "clk_ok"),
                (offsets[1], "iso_release"),
                (offsets[2], "rst_n")
            ]
        );
    }
}

#[test]
fn no_por_and_extreme_ramp() {
    let mut cfg = config(1, 0);
    cfg.por_release.clear();
    let mut f = PowerFsm::new(vec![cfg]).unwrap();
    step(&mut f, 0, 1.0, Off);
    step(&mut f, 1, 1.0, Ramp);
    step(&mut f, 2, 1.0, On);
    let mut f = one(u64::MAX, 0);
    step(&mut f, 0, 1.0, Off);
    step(&mut f, u64::MAX, 1.0, Ramp);
}

#[test]
fn malformed_ticks_are_atomic() {
    let mut f = PowerFsm::new(vec![config(0, 0); 2]).unwrap();
    f.tick(2, &[1.0; 2]).unwrap();
    let before = f.states();
    for (t, s) in [
        (1, vec![0.0; 2]),
        (2, vec![0.0; 2]),
        (3, vec![0.0]),
        (3, vec![0.0; 3]),
        (3, vec![0.0, f64::NAN]),
        (3, vec![0.0, f64::INFINITY]),
    ] {
        assert_eq!(f.tick(t, &s).unwrap_err().exit_code, 4);
        assert_eq!(f.states(), before);
    }
    f.tick(3, &[0.0; 2]).unwrap();
    assert_eq!(f.states(), [(Brownout, 3, None); 2]);
}

#[test]
fn ptl_physical_window_and_lexical_ties() {
    let p = parse_ptl(
        "#zams.ptl/1 tick_fs=10\r\n1 A OFF\n1 B RAMP\n2 B ON\n10 _c2 BROWNOUT\n",
        10..=100,
    )
    .unwrap();
    assert_eq!(p.tick_fs, 10);
    assert_eq!(
        p.entries,
        [
            (1, "A", Off),
            (1, "B", Ramp),
            (2, "B", On),
            (10, "_c2", Brownout)
        ]
    );
}

#[test]
fn ptl_rejects_bad_headers() {
    for head in [
        "",
        "#zams.ptl/2 tick_fs=1",
        "#zams.ptl/1",
        "#zams.ptl/1 tick_fs=0",
        "#zams.ptl/1 tick_fs=+1",
        "#zams.ptl/1 tick_fs=-1",
        "#zams.ptl/1 tick_fs=1 extra",
        "#zams.ptl/1 tick_fs=18446744073709551616",
        " #zams.ptl/1 tick_fs=1",
    ] {
        assert_eq!(
            parse_ptl(&format!("{head}\n1 A ON"), 0..=10)
                .unwrap_err()
                .reason_code,
            "PTL_INVALID"
        );
    }
}

#[test]
fn ptl_rejects_malformed_rows_and_overflow() {
    for rows in [
        "",
        "\n",
        "1",
        "1 A",
        "1 A ON extra",
        "1 A\rON",
        "1 A\x0cON",
        "1 A on",
        "1 A X",
        "1 A ON\n\n",
        "1 A ON\n#comment",
        "1 A ON\n1 A OFF",
        "1 B ON\n1 A OFF",
        "2 A ON\n1 B OFF",
        "1 ! OFF",
        "1 0 OFF",
        "1 A\0 OFF",
        "-1 A ON",
        "+1 A ON",
        "0 A ON",
        "6 A ON",
        "9223372036854775809 A ON",
        "18446744073709551616 A ON",
    ] {
        let input = format!("#zams.ptl/1 tick_fs=2\n{rows}");
        assert_eq!(
            parse_ptl(&input, 2..=10).unwrap_err().reason_code,
            "PTL_INVALID",
            "{rows:?}"
        );
    }
}

#[test]
fn sensitivity_uses_baseline_magnitude_and_certified_lower_bound() {
    assert_eq!(
        [
            NoDifferenceFound as u8,
            ClampLeakDetected as u8,
            ConfirmedFail as u8
        ],
        [0, 5, 1]
    );
    let check = |v, bound| compare_sensitivity(-2.0, v, 0.25, 0.125, bound).unwrap();
    assert_eq!(check(-2.0, None).reason_code(), "NO_DIFFERENCE_FOUND");
    assert_eq!(check(-2.5, None), NoDifferenceFound);
    assert_eq!(check((-2.5_f64).next_down(), None), ClampLeakDetected);
    assert_eq!(check(-3.0, Some(0.5)).reason_code(), "CLAMP_LEAK_DETECTED");
    assert_eq!(check(-3.0, Some(0.5_f64.next_up())), ConfirmedFail);
}

#[test]
fn sensitivity_rejects_bad_evidence() {
    for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(compare_sensitivity(v, 0.0, 0.0, 0.0, None).is_err());
        assert!(compare_sensitivity(0.0, v, 0.0, 0.0, None).is_err());
        assert!(compare_sensitivity(0.0, 1.0, 0.0, 0.0, Some(v)).is_err());
    }
    for (abs, rel, bound) in [
        (-1.0, 0.0, None),
        (0.0, -1.0, None),
        (0.0, 0.0, Some(-0.1)),
        (0.0, 0.0, Some(1.1)),
        (0.0, f64::MAX, None),
    ] {
        assert!(compare_sensitivity(2.0, 3.0, abs, rel, bound).is_err());
    }
}

#[test]
fn golden_campaign_and_interval_endpoints() {
    use CoverageVerdict::*;
    let mut outcomes = [Undetected; 200];
    outcomes[..164].fill(Detected);
    outcomes[164..170].fill(InconclusiveSoft);
    for (target, expected) in [
        (0.0, Pass),
        (0.80, Pass),
        (0.82, Pass),
        (0.82_f64.next_up(), Inconclusive),
        (0.84, Inconclusive),
        (0.85, Inconclusive),
        (0.85_f64.next_up(), Fail),
        (0.90, Fail),
        (1.0, Fail),
    ] {
        let c = FaultCoverage::evaluate(&outcomes, target).unwrap();
        assert_eq!((c.coverage_lo, c.coverage_hi), (0.82, 0.85));
        assert_eq!(c.verdict, expected);
        if expected == Inconclusive {
            assert_eq!(c.reason_code, "COVERAGE_INTERVAL_STRADDLES_TARGET");
        }
    }
    assert_eq!(
        FaultCoverage::evaluate(&[Detected], 1.0).unwrap().verdict,
        Pass
    );
    assert_eq!(
        FaultCoverage::evaluate(&[Undetected], 1.0).unwrap().verdict,
        Fail
    );
    assert_eq!(
        FaultCoverage::evaluate(&[InconclusiveSoft], 1.0)
            .unwrap()
            .verdict,
        Inconclusive
    );
}

#[test]
fn solver_failure_overrides_every_interval_without_raising_upper_bound() {
    let mut outcomes = [Detected, Undetected, InconclusiveSoft, SolverFailure];
    for _ in 0..4 {
        for target in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let c = FaultCoverage::evaluate(&outcomes, target).unwrap();
            assert_eq!((c.coverage_lo, c.coverage_hi), (0.25, 0.5));
            assert_eq!(c.verdict, CoverageVerdict::ExecError);
            assert_eq!(c.verdict as u8, 4);
            assert_eq!(c.reason_code, "SOLVER_FAILURE");
        }
        outcomes.rotate_left(1);
    }
    let c = FaultCoverage::evaluate(&[SolverFailure; 5], 0.0).unwrap();
    assert_eq!((c.coverage_lo, c.coverage_hi), (0.0, 0.0));
    assert_eq!(c.verdict, CoverageVerdict::ExecError);
}

#[test]
fn rejects_empty_or_invalid_campaign() {
    assert!(FaultCoverage::evaluate(&[], 0.5).is_err());
    for target in [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        0.0_f64.next_down(),
        1.0_f64.next_up(),
    ] {
        assert!(FaultCoverage::evaluate(&[Detected], target).is_err());
    }
}

#[test]
fn power_sha256_known_answer_and_section_sensitivity() {
    use RailDrive::*;
    let states = [(Off, 7, Some(11)), (Brownout, 23, None)];
    let rails = [Released, Driven { up: 5, down: 7 }];
    let bits = [true, false, true, false, false, false, false, true, true];
    let digest = power_state_digest(&states, &rails, &bits);
    // Independent hashlib fixture using little-endian lengths and packed bytes 85 01.
    assert_eq!(
        digest,
        "78fb49fd726ca31566bef710abf17d247241c5922e50e99687a6d3abb5b0e919"
    );
    for first in [
        (Off, 7, None),
        (Off, 7, Some(12)),
        (Off, 8, Some(11)),
        (On, 7, Some(11)),
    ] {
        assert_ne!(
            digest,
            power_state_digest(&[first, states[1]], &rails, &bits)
        );
    }
    for rail in [
        Released,
        Driven { up: 7, down: 5 },
        Driven { up: 5, down: 6 },
    ] {
        assert_ne!(
            digest,
            power_state_digest(&states, &[Released, rail], &bits)
        );
    }
    for i in 0..bits.len() {
        let mut changed = bits;
        changed[i] = !changed[i];
        assert_ne!(digest, power_state_digest(&states, &rails, &changed));
    }
    assert_ne!(
        power_state_digest(&[], &[], &[false]),
        power_state_digest(&[], &[], &[false, false])
    );
}

fn trial(seed: usize) -> (Vec<FsmEvent>, Vec<String>, [u64; 2], SensitivityVerdict) {
    let mut f = one(3, seed as u64 % 5);
    let mut events = Vec::new();
    let mut hashes = Vec::new();
    let mut isolated = true;
    for t in 0..48 {
        let v = match (t + seed) % 16 {
            8..=10 => 0.5_f64.next_down(),
            11 => 0.75,
            _ => 1.0,
        };
        let batch = f.tick(t as u64, &[v]).unwrap();
        for e in &batch {
            if let Clamp(_, level) = e.action {
                isolated = level.is_some();
            }
        }
        let drive = if isolated {
            RailDrive::Driven { up: 0, down: 7 }
        } else {
            RailDrive::Released
        };
        hashes.push(power_state_digest(&f.states(), &[drive], &[isolated]));
        events.extend(batch);
    }
    let mut outcomes = [Undetected; 37];
    outcomes[..seed % 32].fill(Detected);
    outcomes[32..].fill(InconclusiveSoft);
    let c = FaultCoverage::evaluate(&outcomes, 0.5).unwrap();
    let verdict = compare_sensitivity(c.coverage_lo, c.coverage_hi, 0.01, 0.25, None).unwrap();
    (
        events,
        hashes,
        [c.coverage_lo.to_bits(), c.coverage_hi.to_bits()],
        verdict,
    )
}

#[test]
fn one_through_twenty_threads_reproduce_every_bit() {
    const CASES: usize = 60;
    let reference: Vec<_> = (0..CASES).map(trial).collect();
    for workers in 1..=20 {
        let barrier = std::sync::Barrier::new(workers);
        std::thread::scope(|scope| {
            for worker in 0..workers {
                let barrier = &barrier;
                let reference = &reference;
                scope.spawn(move || {
                    barrier.wait();
                    for i in (worker..CASES).step_by(workers) {
                        assert_eq!(trial(i), reference[i], "workers={workers} trial={i}");
                    }
                });
            }
        });
    }
}
