use super::*;
use zams_solve::GROUND;
use Logic::{High as H, Low as L, X, Z};

fn monitor() -> Monitor {
    let labels = ["rst".into(), "rst_n".into()];
    let resets = bind::resets([("por_rst", 2.), ("por_rst_n", -1.)].into(), &labels).unwrap();
    let cfg = PowerDomain {
        v_off: 0.4,
        v_on: 0.8,
        v_rec: 0.65,
        ramp_fs: 2000,
        t_min_dwell_fs: 3000,
        por_release: resets.iter().map(|r| r.name.clone()).collect(),
        isolation: vec![],
    };
    let domain = Domain::new(
        "core".into(),
        0,
        [Node(1), GROUND],
        cfg,
        resets,
        None,
        Some(0),
    )
    .unwrap();
    Monitor {
        domains: vec![domain],
        ..Default::default()
    }
}

fn step(m: &mut Monitor, at: u64, v: f64, bits: [Logic; 2]) {
    m.wire(&[Some(bits[0])], &bits[1..], &[]);
    m.domains[0].commit(at, v, &[]).unwrap();
}

#[test]
fn seal_drains_staggered_active_low_and_high_por_in_physical_time() {
    let mut m = monitor();
    // A speculative frame may be replaced before the seal.
    m.wire(&[None], &[X], &[]);
    assert_eq!(m.domains[0].samples, 0);
    step(&mut m, 0, 0.8, [H, L]);
    step(&mut m, 2000, 0.8, [H, L]);
    step(&mut m, 3000, 0.8, [H, H]);
    let mut checks = vec![];
    m.domains[0].report(&mut checks, false);
    assert_eq!(checks[0].exit, Exit::Inconclusive);
    assert_eq!(checks[2].name, "rst_n");
    assert_eq!(checks[2].value, Some(1.));
    assert_eq!(checks[3].value, Some(0.));
    step(&mut m, 4300, 1., [L, H]);
    step(&mut m, 4500, 0.4, [L, H]);
    step(&mut m, 5000, 0.39, [H, L]);
    step(&mut m, 7999, 1., [H, L]);
    assert_eq!(m.domains[0].state, DomainState::Brownout);
    step(&mut m, 8000, 0.65, [H, L]);
    step(&mut m, 10900, 0.8, [L, H]);
    checks.clear();
    m.domains[0].report(&mut checks, false);
    assert_eq!(checks[0].object.as_deref(), Some("ON"));
    assert_eq!(checks[1].exit, Exit::Fail);
    assert_eq!(checks[1].t_s, Some(5e-12));
    assert_eq!(checks[2].t_s, Some(9e-12));
    assert_eq!(checks[3].t_s, Some(1e-11));
    assert!(checks[2..]
        .iter()
        .all(|c| c.exit == Exit::Ok && c.value == Some(2.)));
}

#[test]
fn count_entries_once_and_report_the_first_excess_even_after_recovery() {
    let mut m = monitor();
    m.domains[0].limit = Some(1);
    step(&mut m, 0, 1., [H, L]);
    step(&mut m, 2000, 1., [H, L]);
    step(&mut m, 4000, 1., [L, H]);
    for at in [5000, 11000, 17000] {
        step(&mut m, at, 0., [H, L]);
        step(&mut m, at + 1, 0., [H, L]);
        step(&mut m, at + 2999, 1., [H, L]);
        step(&mut m, at + 3000, 1., [H, L]);
        step(&mut m, at + 5000, 1., [L, H]);
    }
    let mut checks = Vec::new();
    m.domains[0].report(&mut checks, false);
    assert_eq!(checks[0].exit, Exit::Ok);
    assert_eq!(checks[1].exit, Exit::Fail);
    assert_eq!(checks[1].value, Some(3.));
    assert_eq!(checks[1].t_s, Some(11e-12));
    assert!(checks[2..]
        .iter()
        .all(|c| c.exit == Exit::Ok && c.value == Some(4.)));
}

#[test]
fn unknowns_do_not_erase_the_first_definite_fault() {
    let mut m = monitor();
    step(&mut m, 0, 0., [X, Z]);
    step(&mut m, 100, 0., [L, L]);
    step(&mut m, 200, 0., [L, X]);
    step(&mut m, 300, 0., [H, L]);
    let mut checks = vec![];
    m.domains[0].report(&mut checks, false);
    assert_eq!(checks[3].exit, Exit::Fail);
    assert_eq!(checks[3].t_s, Some(1e-13));
    assert_eq!(checks[2].exit, Exit::Inconclusive);
    assert_eq!(checks[2].t_s, Some(0.));
    assert!(m.domains[0].commit(300, 0., &[]).is_err());
    assert!(m.domains[0].commit(400, f64::NAN, &[]).is_err());
}

#[test]
fn por_requires_unambiguous_names_and_complete_release_order() {
    let labels = ["rst".into(), "rst_n".into()];
    for (a, b) in [(0., 1.), (-1., 1.), (1., 3.), (1.5, 2.), (2., -3.)] {
        assert!(bind::resets([("por_rst", a), ("por_rst_n", b)].into(), &labels).is_err());
    }
    assert!(bind::resets([("por_rst", 1.)].into(), &["RST".into(), "rst".into()]).is_err());
    assert!(bind::resets([("por_rst", 1.)].into(), &["rst[0]".into()]).is_err());
}

#[test]
fn power_checkpoint_rejects_empty_truncated_oversized_and_unordered_prefixes() {
    let restore = |bytes: &[u8]| monitor().restore(&mut &bytes[..], 0, 1000, &[vec![]]);
    assert!(restore(&0_u64.to_le_bytes()).is_err());
    assert!(restore(&(crate::cosim::checkpoint::MAX_IMAGE_BYTES + 1).to_le_bytes()).is_err());
    let frame = [&0_u64.to_le_bytes()[..], &0_f64.to_le_bytes(), b"01"].concat();
    let bytes = [(frame.len() as u64).to_le_bytes().as_slice(), &frame].concat();
    assert!(restore(&bytes).is_ok());
    assert!(restore(&bytes[..bytes.len() - 1]).is_err());
    let duplicate = [
        ((2 * frame.len()) as u64).to_le_bytes().as_slice(),
        &frame,
        &frame,
    ]
    .concat();
    assert!(restore(&duplicate).is_err());
}

#[test]
fn gate_proof_distinguishes_every_pin_from_an_unpowered_cell_output() {
    let m = monitor();
    let cfg = &m.domains[0].cfg;
    for pin in 0..4 {
        for bit in [X, Z, H, L] {
            let mut canary = Canary {
                off_x: true,
                ..Default::default()
            };
            let mut bits = [L, L, L, L, X];
            bits[pin] = bit;
            canary.sample(5000, &bits, 0., cfg, DomainState::Brownout);
            let want = match bit {
                X | Z => Some(Exit::Inconclusive),
                H => Some(Exit::Fail),
                L => None,
            };
            assert_eq!(canary.fault.map(|f| f.exit), want);
        }
    }
    let mut canary = Canary::default();
    canary.sample(1, &[H, L, L, L, H], 0.7, cfg, DomainState::On);
    assert_eq!(canary.fault.unwrap().exit, Exit::Fail);
}

#[test]
fn rail_snapshot_alone_cannot_attest_to_dut_response() {
    let mut m = monitor();
    let d = &mut m.domains[0];
    d.canary = Some(Canary::default());
    d.held = vec![L, H, H, L, H, L, H];
    d.tick(0, 1., true).unwrap();
    d.tick(2000, 1., true).unwrap();
    d.held[..2].copy_from_slice(&[H, L]);
    d.tick(4000, 1., true).unwrap();
    d.held[..2].copy_from_slice(&[L, H]);
    d.tick(5000, 0., false).unwrap();
    let mut checks = vec![];
    d.report(&mut checks, false);
    assert_eq!(checks.last().unwrap().exit, Exit::Inconclusive);
    assert_eq!(d.brownouts, 1);
}

#[test]
fn staged_frame_keeps_drive_sense_and_host_offsets_separate() {
    let mut m = monitor();
    m.domains[0].resets[0].slot = 3;
    m.domains[0].resets[1].slot = 2;
    m.wire(&[Some(X), Some(Z)], &[H], &[L]);
    m.domains[0].commit(0, 0., &[]).unwrap();
    assert!(m.domains[0].resets.iter().all(|r| r.fault.is_none()));
}
