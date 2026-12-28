//! Synthetic 0.5 descriptors with deterministic native state and host events.
#[path = "support/mock.rs"]
mod mock;

use std::sync::{Arc, LazyLock};
use zams_osdi::abi::*;
use zams_osdi::{InstanceEvalOutput, OsdiArena, OsdiError, OsdiLibrary, ParamScope, Result};

fn fixture(extra: &[&str]) -> Result<Arc<OsdiLibrary>> {
    let dir = mock::build_dir();
    let mut flags = vec!["-DSTRIDE=400", "-DNO_NOISE", "-DCONTRACT"];
    flags.extend_from_slice(extra);
    mock::compile(&dir, "mock_compat.c", "contract", &flags, true);
    // SAFETY: in-tree callbacks and allocations, including the rejected metadata case.
    unsafe { OsdiLibrary::load(dir.join("contract.osdi")) }
}

fn mos(scale: i32) -> Result<OsdiArena> {
    static LIB: LazyLock<Arc<OsdiLibrary>> = LazyLock::new(|| fixture(&["-DCONTRACT_FD"]).unwrap());
    let mut card = LIB.instance("resistor_2")?;
    card.set_int_param(ParamScope::Model, "scale", scale)?;
    card.setup(300., &[0, 1, 2, 3], 4)
}

#[test]
fn gf180_gate_cross_conductance_qualifies_with_exact_cancelling_samples() -> Result<()> {
    let mut a = mos(1)?;
    let bias = |gate| [0.75, gate, 0., 0.];
    assert_eq!(
        a.eval(&bias(1.), 0., ANALYSIS_TRAN)?.jr[1],
        -6.572720686499573e-10
    );
    for (gate, expected) in [
        (1. + 2e-6, 8.187022403648125e-2),
        (1. - 2e-6, 8.18702240364848e-2),
    ] {
        assert_eq!(a.eval(&bias(gate), 0., ANALYSIS_TRAN)?.f[0], expected);
    }
    a.qualify()
}

#[test]
fn inverted_cross_conductance_fails_qualification() {
    assert!(
        matches!(mos(2),Err(OsdiError::QualificationFailed{reason,..}) if reason.contains("dF/dV row 0 col 1"))
    );
}

#[test]
fn missing_cross_conductance_fails_qualification() {
    assert!(
        matches!(mos(3),Err(OsdiError::QualificationFailed{reason,..}) if reason.contains("dF/dV row 0 col 1"))
    );
}

fn device() -> Result<OsdiArena> {
    static LIB: LazyLock<Arc<OsdiLibrary>> = LazyLock::new(|| fixture(&[]).unwrap());
    LIB.instance("resistor_2")?.setup(300., &[0, 1], 2)
}

fn start() -> Result<OsdiArena> {
    let mut a = device()?;
    a.initialize_transient(&[0.; 2])?;
    a.set_transient_origin(Some(0.))?;
    Ok(a)
}

fn step(a: &mut OsdiArena, t: f64) -> Result<Vec<u64>> {
    let mut bits = mock::fingerprint(a.eval(&[0.; 2], t, ANALYSIS_TRAN)?);
    a.accept_step(t)?;
    a.set_transient_origin(Some(t))?;
    bits.extend(a.state_slice().iter().map(|x| x.to_bits()));
    bits.push(
        a.snapshot_states()
            .next_step()
            .map_or(u64::MAX, f64::to_bits),
    );
    Ok(bits)
}

#[test]
fn hidden_setup_cannot_be_classified_as_stateless() -> Result<()> {
    let a = start()?;
    assert_eq!(a.state_slice()[0], 7.);
    assert!(!a.stateless_instance());
    assert!(!a.purity_report().periodic_memoryless());
    assert!(!a.snapshot_states().inst_bytes().is_empty());
    Ok(())
}

#[test]
fn initial_step_is_exclusive_to_the_time_zero_ic_event() -> Result<()> {
    let mut a = start()?;
    a.initialize_transient(&[0.; 2])?;
    assert_eq!(
        a.state_slice()[1] as u32 & !1023,
        ANALYSIS_TRAN | ANALYSIS_IC | INITIAL_STEP
    );
    for t in [0.125, 0.1875, 0.25] {
        step(&mut a, t)?;
        assert_eq!(a.state_slice()[1] as u32 & !1023, ANALYSIS_TRAN);
        assert_eq!(&a.state_slice()[2..4], &[1., 0.]);
    }
    Ok(())
}

#[test]
fn final_step_is_idempotent_at_the_committed_endpoint() -> Result<()> {
    let mut a = start()?;
    step(&mut a, 0.125)?;
    assert!(a.finish_transient(&[0.; 2], 0.25).is_err());
    for _ in 0..2 {
        a.finish_transient(&[0.; 2], 0.125)?;
        assert_eq!(
            a.state_slice()[1] as u32 & !1023,
            ANALYSIS_TRAN | FINAL_STEP
        );
        assert_eq!(&a.state_slice()[2..], &[1., 1., 0.]);
    }
    Ok(())
}

#[test]
fn dc_and_ac_probes_do_not_consume_transient_events() -> Result<()> {
    let mut a = device()?;
    for mode in [ANALYSIS_DC | ANALYSIS_STATIC, ANALYSIS_AC] {
        a.eval_dae_with_gmin(&[0.; 2], 0., mode, 1e-12, true)?;
        assert_eq!(a.state_slice()[1] as u32 & !1023, mode);
        assert_eq!(&a.state_slice()[2..], &[0.; 3]);
        assert!(a.accept_step(0.).is_err());
    }
    Ok(())
}

#[test]
fn hidden_state_advances_only_on_accept() -> Result<()> {
    let mut a = start()?;
    for _ in 0..4 {
        a.eval(&[0.; 2], 0.125, ANALYSIS_TRAN | ENABLE_LIM)?;
        assert_eq!(a.state_slice()[0], 7.);
    }
    step(&mut a, 0.125)?;
    assert!(a.accept_step(0.125).is_err());
    step(&mut a, 0.1875)?;
    assert_eq!(a.state_slice()[0], 9.);
    Ok(())
}

#[test]
fn failed_newton_callback_poison_replays_zero_ulp() -> Result<()> {
    let mut a = start()?;
    let saved = a.snapshot_states();
    assert!(a.eval(&[1., 0.], 0.75, ANALYSIS_TRAN | ENABLE_LIM).is_err());
    a.restore(&saved)?;
    assert_eq!(step(&mut a, 0.125)?, step(&mut start()?, 0.125)?);
    Ok(())
}

#[test]
fn rejected_lte_endpoint_discards_pending_transition_zero_ulp() -> Result<()> {
    let mut a = start()?;
    let saved = a.snapshot_states();
    a.eval(&[0.; 2], 0.125, ANALYSIS_TRAN)?;
    a.restore(&saved)?;
    assert!(a.accept_step(0.125).is_err());
    assert_eq!(step(&mut a, 0.0625)?, step(&mut start()?, 0.0625)?);
    assert_eq!(a.snapshot().next_step(), None);
    Ok(())
}

#[test]
fn pending_endpoint_survives_an_intervening_probe() -> Result<()> {
    let mut a = start()?;
    a.eval(&[0.; 2], 0.125, ANALYSIS_TRAN)?;
    let pending = a.snapshot_states();
    a.eval(&[0.; 2], 0.0625, ANALYSIS_TRAN)?;
    a.restore(&pending)?;
    a.accept_step(0.125)?;
    assert_eq!(a.snapshot().next_step(), Some(0.1875));
    Ok(())
}

#[test]
fn discontinuity_restarts_only_the_requested_endpoint() -> Result<()> {
    let mut a = start()?;
    step(&mut a, 0.125)?;
    assert!(a.snapshot().discontinuity());
    step(&mut a, 0.15625)?;
    assert!(!a.snapshot().discontinuity());
    Ok(())
}

#[test]
fn step_hint_is_distinct_from_terminating_stop() -> Result<()> {
    let mut a = start()?;
    step(&mut a, 0.375)?;
    step(&mut a, 0.625)?;
    assert!(a.snapshot().discontinuity());
    assert!(matches!(
        a.eval(&[0.; 2], 0.875, ANALYSIS_TRAN),
        Err(OsdiError::EvalFailed {
            flags: EVAL_RET_FLAG_STOP
        })
    ));
    Ok(())
}

#[test]
fn bound_is_released_at_the_first_edge() -> Result<()> {
    let mut a = start()?;
    assert_eq!(a.eval(&[0.; 2], 0., ANALYSIS_TRAN)?.bound_step, Some(0.125));
    assert_eq!(a.eval(&[0.; 2], 0.125, ANALYSIS_TRAN)?.bound_step, None);
    Ok(())
}

#[test]
fn transition_rise_and_fall_have_distinct_exact_knots() -> Result<()> {
    let mut a = start()?;
    for (t, output, next) in [
        (0.125, 0., Some(0.1875)),
        (0.1875, 0., Some(0.4375)),
        (0.3125, 0.5, Some(0.4375)),
        (0.4375, 1., None),
        (0.625, 1., Some(0.6875)),
        (0.6875, 1., Some(0.8125)),
        (0.75, 0.5, Some(0.8125)),
        (0.8125, 0., None),
    ] {
        let trace = step(&mut a, t)?;
        assert_eq!(f64::from_bits(trace[0]), -output / 1000.);
        assert_eq!(a.snapshot().next_step(), next);
    }
    Ok(())
}

#[test]
fn transition_output_cannot_alias_jacobian_pointers() {
    assert!(matches!(
        fixture(&["-DCONTRACT_OVERLAP"]),
        Err(OsdiError::LayoutMismatch(_))
    ));
}

#[test]
fn absdelay_rejects_duplicate_descriptor_nodes_before_setup() {
    assert_eq!(
        fixture(&["-DCONTRACT_DELAY", "-DDUPLICATE_DELAY_NODE"]).err(),
        Some(OsdiError::InvalidDescriptor(
            "duplicate absdelay node".into()
        ))
    );
}

fn delay() -> Result<OsdiArena> {
    static LIB: LazyLock<Arc<OsdiLibrary>> =
        LazyLock::new(|| fixture(&["-DCONTRACT_DELAY"]).unwrap());
    LIB.instance("resistor_2")?.setup(300., &[0, 1], 2)
}

#[test]
fn absdelay_static_feedthrough_includes_both_jacobian_entries() -> Result<()> {
    let mut a = delay()?;
    let out = a.eval(&[0., 0., 0.75, 0.25], 0., ANALYSIS_DC | ANALYSIS_STATIC)?;
    assert_eq!(out.f[3], -0.5);
    assert_eq!(&out.jr[16..], &[1., -1.]);
    assert_eq!(&out.scatter.jacobian[16..], &[(3, 3), (3, 2)]);
    Ok(())
}

fn delayed(a: &mut OsdiArena, t: f64) -> Result<Vec<u64>> {
    let bits = mock::fingerprint(a.eval(&[0., 0., t, 0.], t, ANALYSIS_TRAN)?);
    a.accept_step(t)?;
    a.set_transient_origin(Some(t))?;
    Ok(bits)
}

#[test]
fn absdelay_interpolates_accepted_history_and_schedules_shifted_knots() -> Result<()> {
    let mut a = delay()?;
    a.initialize_transient(&[0.; 4])?;
    a.set_transient_origin(Some(0.))?;
    assert_eq!(a.snapshot().next_step(), Some(0.25));
    for t in [0.125, 0.25, 0.3125, 0.375] {
        let bits = delayed(&mut a, t)?;
        assert_eq!(f64::from_bits(bits[3]), -(t - 0.25).max(0.));
    }
    assert_eq!(a.snapshot().next_step(), Some(0.5));
    Ok(())
}

#[test]
fn cosim_rewind_restores_accepted_ramps_and_hidden_bytes_zero_ulp() -> Result<()> {
    let mut a = start()?;
    step(&mut a, 0.125)?;
    let saved = a.snapshot_states();
    let run = |a: &mut OsdiArena| -> Result<_> {
        a.set_transient_origin(Some(0.125))?;
        [0.1875, 0.3125, 0.4375, 0.625, 0.6875, 0.8125]
            .map(|t| step(a, t))
            .into_iter()
            .collect::<Result<Vec<_>>>()
    };
    let clean = run(&mut a)?;
    a.restore(&saved)?;
    assert_eq!(run(&mut a)?, clean);
    Ok(())
}

#[test]
fn mixed_event_and_delay_traces_one_vs_eight_threads_zero_ulp() -> Result<()> {
    let run = |lane: usize| -> Result<_> {
        let mut a = start()?;
        let mut b = delay()?;
        b.initialize_transient(&[0.; 4])?;
        b.set_transient_origin(Some(0.))?;
        let mut trace = Vec::new();
        for t in [
            0.125,
            0.1875,
            0.25 + lane as f64 / 128.,
            0.375,
            0.4375,
            0.625,
            0.6875,
            0.8125,
        ] {
            trace.extend(step(&mut a, t)?);
            trace.extend(delayed(&mut b, t)?);
        }
        Ok(trace)
    };
    let reference = (0..8).map(run).collect::<Result<Vec<_>>>()?;
    let parallel = std::thread::scope(|s| {
        let handles = (0..8).map(|i| s.spawn(move || run(i))).collect::<Vec<_>>();
        handles
            .into_iter()
            .map(|h| h.join().unwrap())
            .collect::<Result<Vec<_>>>()
    })?;
    assert_eq!(parallel, reference);
    Ok(())
}

#[test]
fn absdelay_rejects_real_small_signal_stamps() -> Result<()> {
    let mut a = delay()?;
    // A frequency sweep can apply the delay phase. The periodic noise
    // path still needs a time-local stamp and must reject this model.
    assert!(a.spectral_noise(&[0.; 4], 1e9)?.is_empty());
    assert!(matches!(
        a.periodic_noise(&[0.; 4], 1e9),
        Err(OsdiError::UnsupportedFeature(detail)) if detail.contains("absdelay")
    ));
    for analysis in [ANALYSIS_AC, ANALYSIS_NOISE | CALC_NOISE] {
        assert_eq!(&a.eval(&[0.; 4], 0., analysis)?.jr[16..], &[1., 0.]);
        assert_eq!(a.ac_delays()?, [(3, 2, 0.25)]);
    }
    Ok(())
}
