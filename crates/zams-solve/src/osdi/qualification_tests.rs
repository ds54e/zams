use super::mock_fixture::mock_mos;
use super::*;

// Exercise the loader, configured card and worker rebuild without OpenVAF.
// The resistor fixture supplies the ordinary ABI callbacks and parameter map.
fn reactive_fixture(law: &str) -> Result<CircuitBuilder> {
    let dir = crate::native::build_dir();
    let source = dir.join("reactive.c");
    std::fs::write(
        &source,
        r#"
#define CUSTOM_DESCRIPTORS
#ifdef FAIL_STEP
#define VERSION_04
#endif
#ifdef HV
#define CONTRACT_FD
#elif !defined(JUNCTION)
#define CONTRACT_DELAY
#endif
#include "mock_resistor.c"

static uint32_t stamp(void *h, void *inst, void *model, OsdiSimInfo *s) {
    Instance *i = inst;
    Model *m = model;
    eval(h, inst, model, s);
    double v[N];
    for (int k=0; k<N; ++k) v[k] = s->prev_solve[i->mapping[k]];
#ifdef HV
    if (m->scale == 2 && v[0] > 30.) i->f[0] = NAN;
#elif defined(JUNCTION)
    double x = v[0]-v[1];
    if (m->scale == 9) {
        // A 4 nS slope rounds away at h when two branch currents cancel.
        memset(i->f, 0, sizeof(i->f));
        memset(i->g, 0, sizeof(i->g));
        branch(i->f, i->g, 0, 1, (66. + 4e-9*(x - 0.05)) - 64., 4e-9);
        return 0;
    }
    if ((m->scale >= 6 && m->scale <= 8) || m->scale == 10) {
        x -= 0.05;
        double t = x / (m->scale == 6 ? 2e-5 : 3e-6);
        double standing = m->scale == 10 ? 2. : m->scale == 8 ? m->r : 1.;
        i->f[0] = standing + 1e-8*x*exp(-t*t);
        i->f[1] = -i->f[0];
        memset(i->g, 0, sizeof(i->g));
        if (m->scale == 10) {
            // Only the second row needs a wider span. Stop at 50 mV + 2h.
            if (fabs(x - 2.1e-6) < 1e-12) return EVAL_RET_FLAG_STOP;
            i->f[1] = (66. + 4e-9*x) - 64.;
            i->g[N] = 4e-9;
        }
        return 0;
    }
    if (m->scale == 4 || m->scale == 5) {
        double f = m->scale == 4 ? -sqrt(-x) : log(x-0.2);
        double g = m->scale == 4 ? 0.5/sqrt(-x) : 1./(x-0.2);
        branch(i->f, i->g, 0, 1, 1e-3*f-i->op, 1e-3*g-m->scale/m->r);
        return 0;
    }
    double root = sqrt(1. - x/0.7);
    branch(i->q, i->c, 0, 1, -1.4e-12*root, 1e-12/root);
    if (m->scale == 2) i->c[0] += 1e-9;
    if (m->scale == 3) i->f[0] = NAN;
#elif defined(VOLTAGE) || defined(COMPARATOR) || defined(FEEDBACK)
    // Voltage contribution at p, with branch current in slot 2.
    branch(i->f, i->g, 0, 1, -i->op, -m->scale/m->r);
    i->f[0] = v[2]; i->g[2] = 1.;
#ifdef FEEDBACK
    i->f[2] = v[0]-m->scale*(v[1]-v[0]);
    i->g[2*N] = 1.+m->scale; i->g[2*N+1] = -m->scale;
#else
    double y = tanh(10.*v[1]);
    i->f[2] = v[0]-m->scale*y;
    i->g[2*N] = 1.; i->g[2*N+1] = -10.*m->scale*(1.-y*y);
#endif
    i->f[3] = v[3]; i->g[3*N+3] = 1.;
#elif defined(POLE) || defined(TRANSFER) || defined(COUPLED)
    branch(i->f, i->g, 0, 1, -i->op, -m->scale/m->r);
    branch(i->f, i->g, 0, 2, 1e-3*(v[0]-v[2]), 1e-3);
    branch(i->f, i->g, 2, 1, 1e-3*(v[2]-v[1]), 1e-3);
    i->q[2] = 1e-9*v[2]; i->c[2*N+2] = 1e-9;
    i->q[0] = 50e-12*v[0]; i->c[0] = m->scale*50e-12;
#ifdef COUPLED
    branch(i->q, i->c, 0, 2, 2e-12*(v[0]-v[2]), 2e-12);
    if (m->scale == 4) {
        i->c[0] = 52e-12;
        i->g[0] = (s->flags & CALC_REACT_JACOBIAN) ? 1e-3 : 2e-3;
    }
    if (m->scale == 3) {
        // A one-sided transfer with an exact derivative still loses charge.
        i->c[0] = 52e-12;
        i->q[2] += 1e-12*v[0]; i->c[2*N] += 1e-12;
    }
#elif defined(TRANSFER)
    i->q[1] = -i->q[0]; i->c[N] = -50e-12;
#endif
    i->f[3] = v[3]; i->g[3*N+3] = 1.;
#else
    // Private output x follows idt(en*(target-x), 0.3).
    i->f[2] = v[2]-v[3]; i->g[2*N+2] = 1.; i->g[2*N+3] = -1.;
#ifdef DIAGONAL_CHARGE
    i->q[2] = 1e-12*v[2]; i->c[2*N+2] = 1e-12;
#endif
    if (s->flags & (ANALYSIS_IC | ANALYSIS_DC)) {
        i->f[3] = v[3]-0.3; i->g[3*N+3] = 1.; i->q[3] = 0.3;
#ifdef BIASED_IC
        i->f[3] -= v[0]; i->g[3*N] = -1.;
        i->q[3] += v[0]; i->c[3*N] = 1.;
#endif
    } else {
#ifdef SWITCHED
        // idt(V(p) > 3 ? 1 : 0, 0.3) has no gate derivative.
        i->f[3] = v[0] > 3. ? -1. : 0.;
#elif defined(FAIL_STEP)
        if ((s->flags & ENABLE_LIM) && v[0] > 3.) return EVAL_RET_FLAG_FATAL;
#elif defined(INTEGRAL)
        double en = m->scale == 2 || (m->scale == 4 && v[0] > 1.) ? 1e-6 : 0.;
        if (m->scale == 5 && v[0] > 1.) en = 4.;
        i->f[3] = en*(v[2]-(m->scale == 5 ? 0.7 : 0.3)); i->g[3*N+2] = en;
#endif
        i->q[3] = v[3]; i->c[3*N+3] = 1.;
#ifdef BIASED_IC
        if (m->scale == 2) { i->q[3] += v[0]; i->c[3*N] = 1.; }
#endif
    }
    if (m->scale == 3) { i->f[0] += v[2]; i->g[2] += 1.; }
#endif
    return 0;
}
#ifdef SWITCHED
// Only the diagonal is present in the last row of the sparse descriptor.
static void load_switched_g(void *inst, void *model) {
    Instance *i = inst;
    for (int k=0; k<3*N; ++k) *i->jr[k] += i->g[k];
    *i->jr[3*N] += i->g[3*N+3];
}
#endif
MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR=0, OSDI_VERSION_MINOR=OSDI_VERSION_MINOR_CURR;
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE=sizeof(OsdiDescriptor), OSDI_NUM_DESCRIPTORS=1;
MOCK_EXPORT OsdiDescriptor OSDI_DESCRIPTORS[1];
MOCK_INIT(descriptor_init) {
    OsdiDescriptor d = make_descriptor();
    d.name = "reactive";
    d.eval = stamp;
#ifdef HV
    d.name = "hisimhv_va";
    params[1].name[0] = "vds_max";
#elif defined(VOLTAGE) || defined(COMPARATOR) || defined(FEEDBACK)
#if defined(COMPARATOR) || defined(FEEDBACK)
    // A charge-free voltage contribution has no reactive residual slots.
    for (int k=0; k<N; ++k) nodes[k].react_residual_off = X;
#endif
    nodes[2].is_flow = true;
    nodes[2].units = "A";
    nodes[2].residual_units = "V";
#ifdef FEEDBACK
    // The other flow equation constrains current to zero.
    nodes[3].is_flow = true;
    nodes[3].units = nodes[3].residual_units = "A";
#endif
    for (int k=0; k<NN; ++k) {
#ifndef FEEDBACK
        if (k == 2*N+1) continue;
#endif
        jac[k].flags |= JACOBIAN_ENTRY_RESIST_CONST;
    }
#else
#ifdef JUNCTION
    int entries[] = {0, 1, 2, 3};
#elif defined(COUPLED)
    int entries[] = {0, 2, 2*N, 2*N+2};
#elif defined(POLE)
    int entries[] = {0, 2*N+2};
#elif defined(TRANSFER)
    int entries[] = {0, N, 2*N+2};
#else
    nodes[3].name = "implicit_equation_0";
    nodes[3].units = nodes[3].residual_units = "";
#if defined(IDLE) || defined(SWITCHED) || defined(FAIL_STEP)
    // The dense mock still allocates slots for permanently zero gains.
    for (int k=0; k<NN-1; ++k) jac[k].flags |= JACOBIAN_ENTRY_RESIST_CONST;
#endif
#ifdef DIAGONAL_CHARGE
    nodes[2].name = "implicit_equation_1";
    nodes[2].units = nodes[2].residual_units = "";
    int entries[] = {2*N+2, 3*N+3};
#elif defined(BIASED_IC)
    int entries[] = {3*N, 3*N+3};
#else
    int entries[] = {3*N+3};
#endif
#endif
    for (size_t j=0; j<sizeof(entries)/sizeof(*entries); ++j) {
        int k = entries[j];
        jac[k].react_ptr_off = OFF(jq)+sizeof(double*)*k;
        jac[k].flags |= JACOBIAN_ENTRY_REACT;
    }
#ifdef SWITCHED
    static OsdiJacobianEntry sparse[3*N+1];
    memcpy(sparse, jac, 3*N*sizeof(*jac));
    sparse[3*N] = jac[3*N+3];
    d.jacobian_entries = sparse;
    d.num_jacobian_entries = 3*N+1;
    d.load_jacobian_resist = load_switched_g;
#endif
#endif
    OSDI_DESCRIPTORS[0] = d;
}
"#,
    )
    .unwrap();
    let path = dir.join("reactive.osdi");
    crate::native::compile(&source, &path, &[law]);
    super::tests::with_osdi_fixture(CircuitBuilder::new(), &path)
}

fn add_reactive(b: &mut CircuitBuilder, p: Node, scale: f64) -> Result<()> {
    let card = [("scale".into(), scale)];
    b.add_osdi_instance("reactive", &card, &[], &[], &[p, GROUND], 27.)
}

fn check_coupled_transient(
    c: Circuit,
    max_step: f64,
    stops: &[f64],
    check: impl Fn(&crate::Simulator),
) -> Result<()> {
    use crate::{Config, Method, Simulator};
    assert!(c.traits().osdi && !c.traits().nl_charge);
    assert!(c.has_storage() && c.projects_floating_kcl());
    for method in [Method::TrBdf2, Method::SpiceTrap] {
        let start = |osdi_workers| {
            let config = Config {
                method,
                initial_step: max_step * 0.01,
                max_step,
                osdi_workers,
                ..Default::default()
            };
            Simulator::new(c.worker_clone()?, config, vec![], true)
        };
        let mut serial = start(1)?;
        let mut parallel = start(4)?;
        for &stop in stops {
            while serial.time < stop {
                serial.step(stop)?;
                parallel.step(stop)?;
                assert_eq!(serial.time.to_bits(), parallel.time.to_bits());
                for (a, b) in serial.x.iter().zip(parallel.x.iter()) {
                    assert_eq!(a.to_bits(), b.to_bits(), "{method:?} at {}", serial.time);
                }
                check(&serial);
            }
        }
        assert_eq!(serial.stats.rejection_reasons.newton, 0);
        assert_eq!(parallel.stats.rejection_reasons.newton, 0);
    }
    Ok(())
}

#[test]
fn charge_free_osdi_coupling_capacitor_dc_bias() -> Result<()> {
    // The mock is a constant resistor until t = 1 s.
    let mut b = CircuitBuilder::with_mock_model("time_resistor")?;
    let [input, a, out] = ["in", "a", "b"].map(|name| b.node(name));
    b.voltage(input, GROUND, Source::Dc(1.));
    b.resistor(input, a, 1e3);
    b.capacitor(a, out, 100e-12);
    b.resistor(out, GROUND, 100e3);
    b.add_osdi_instance(
        "resistor",
        &[("r".into(), 10e3)],
        &[],
        &[],
        &[a, GROUND],
        27.,
    )?;
    check_coupled_transient(b.build()?, 100e-9, &[10e-6, 20e-6], |sim| {
        assert!((sim.voltage(a) - 10. / 11.).abs() < 1e-10);
        assert!(sim.voltage(out).abs() < 1e-10);
    })
}

#[test]
fn charge_free_osdi_preserves_weak_returns_below_one_plate_ulp() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("time_resistor")?;
    let [p, n, spare] = ["p", "n", "spare"].map(|name| b.node(name));
    b.add_osdi_instance("resistor", &[], &[], &[], &[spare, GROUND], 27.)?;
    b.capacitor(p, n, 1.);
    b.resistor(p, GROUND, 1e6);
    b.resistor(n, GROUND, 1e6);
    b.current(GROUND, p, Source::Dc(2e-6));
    let c = b.build()?;
    // The summed KCL fixes the common voltage at 1 V. Moving 1 uA
    // across 1 F for 1 ps changes the difference by just 1e-18 V.
    let (y, _) = c.stage(1e-12, &c.initial(), 1e12, &[], &Backend::Sparse)?;
    for pin in [p, n] {
        assert!((y[pin.0] - 1.).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn charge_free_osdi_checks_summed_kcl_and_keeps_physical_samples() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("time_resistor")?;
    let [p, n, pin] = ["p", "n", "pin"].map(|name| b.node(name));
    b.capacitor(p, n, 1.);
    let branch = b.voltage(p, pin, Source::Dc(1.));
    b.add_osdi_instance("resistor", &[], &[], &[], &[n, GROUND], 27.)?;
    let c = b.build()?;
    let mut y = c.initial();
    y[p.0] = 2.;
    y[n.0] = 1.;
    y[pin.0] = 1.;
    y[branch.0] = -2e-3;
    let mut w = c.workspace.lock().unwrap();
    w.native
        .as_mut()
        .unwrap()
        .eval(0., &y, EvalMode::SAMPLE, c.core.gmin, false)?;
    // The summed row sees -1 mA from the plates and 2 mA from the
    // algebraic source terminal. C/h must not mask a 10 uA error there.
    let mut hist = vec![0.; y.len()];
    hist[n.0] = -1e12 + 1e-3;
    hist[pin.0] = 2e-3;
    for error in [0., 1e-5] {
        hist[p.0] = -1e-3 + error;
        let mut checked = None;
        let balanced = c.native_balanced(
            0.,
            &y,
            Equation::Transient(1e12, &hist),
            &mut w,
            &mut checked,
            JumpSolve::Strict,
        )?;
        assert_eq!(balanced, error == 0.);
        if balanced {
            let sample = checked.unwrap();
            assert_eq!(sample.flow[p.0], -2e-3);
            assert_eq!(sample.builtin_charge[p.0], 1.);
        }
    }
    Ok(())
}

#[test]
fn charge_free_osdi_ac_coupled_comparator() -> Result<()> {
    use crate::AnalyticWaveform;
    let mut b = reactive_fixture("-DCOMPARATOR")?;
    let [vdd, input, a, rx, sense, out] =
        ["vdd", "in", "a", "b", "sense", "out"].map(|name| b.node(name));
    b.voltage(vdd, GROUND, Source::Dc(1.8));
    let sine = AnalyticWaveform::parse("sin", &[0., 0.2, 1e6], 5e-9, 10e-6)?;
    b.voltage(input, GROUND, Source::Analytic(sine));
    b.resistor(input, a, 50.);
    b.capacitor(a, rx, 100e-12);
    b.resistor(vdd, rx, 100e3);
    b.resistor(rx, GROUND, 100e3);
    b.voltage(rx, sense, Source::Dc(0.9));
    b.add_osdi_instance("reactive", &[], &[], &[], &[out, sense], 27.)?;

    // The divider is a 0.9 V source behind 50 kOhm. The series RC current
    // starts at zero, so the high-pass response includes a decaying term.
    let tau = (50. + 50e3) * 100e-12;
    let omega = std::f64::consts::TAU * 1e6;
    let w = omega * tau;
    check_coupled_transient(b.build()?, 5e-9, &[10e-6], |sim| {
        let t = sim.time;
        let (sin, cos) = (omega * t).sin_cos();
        let current = 0.2 * w * (w * sin + cos - (-t / tau).exp()) / ((1. + w * w) * (50. + 50e3));
        let signal = 50e3 * current;
        for (node, expected, tol) in [
            (a, 0.2 * sin - 50. * current, 5e-9),
            (rx, 0.9 + signal, 5e-6),
            (out, (10. * signal).tanh(), 5e-5),
        ] {
            let actual = sim.voltage(node);
            assert!(
                (actual - expected).abs() < tol,
                "{node:?} at {t}: {actual} vs {expected}"
            );
        }
    })
}

#[test]
fn displacement_and_flux_jacobians_match_at_one_and_four_threads() -> Result<()> {
    let path = crate::native::build_dir().join("actuator.osdi");
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_actuator.c");
    crate::native::compile(&source, &path, &[]);
    let mut b = super::tests::with_osdi_fixture(CircuitBuilder::new(), &path)?;
    let p = b.node("p");
    b.voltage(p, GROUND, Source::Dc(1.));
    let gaps = [2e-6, 30e-6, 1e-9];
    let count = 8 * REDUCED_CHUNK;
    assert_eq!(eval_workers(4, count), 4);
    for i in 0..count {
        let card = [("g0".into(), gaps[i % gaps.len()])];
        b.add_osdi_instance("actuator", &card, &[], &[], &[p, GROUND], 27.)?;
    }
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        let worker = c.worker_clone()?;
        worker.set_osdi_workers(workers);
        let mut bias = worker.initial();
        bias[p.0] = 1.;
        let (g, q) = worker.transient_jacobians(0., &bias)?;
        for (i, gap) in gaps.into_iter().enumerate() {
            let x = worker.osdi_node(i, "x").unwrap().0;
            let phi = worker.osdi_node(i, "phi").unwrap().0;
            let dq = 8.854e-19 / (gap * gap);
            assert!((q.get(p.0, x) / dq - 1.).abs() < 1e-14);
            assert!((g.get(x, x) / (1. - dq / gap) - 1.).abs() < 1e-14);
            assert_eq!(g.get(phi, phi), 1e5);
        }
        let mut bits = Vec::new();
        for matrix in [g, q] {
            for row in 0..matrix.dim() {
                bits.extend(
                    matrix
                        .row(row)
                        .iter()
                        .map(|&(col, v)| (row, col, v.to_bits())),
                );
            }
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn issue_2064_osdi_buffer_uses_voltage_tolerance_for_its_branch_equation() -> Result<()> {
    use crate::{Config, Method, Simulator};
    let mut b = reactive_fixture("-DFEEDBACK")?;
    let [input, out] = ["in", "out"].map(|name| b.node(name));
    b.voltage(input, GROUND, Source::Dc(2.5));
    b.resistor(out, GROUND, 1e3);
    let gain = 1e5;
    b.add_osdi_instance(
        "reactive",
        &[("scale".into(), gain)],
        &[],
        &[],
        &[out, input],
        27.,
    )?;
    let local = b.arenas[0].scatter().node_mapping[2] as usize;
    let c = b.build()?;
    let branch = c.osdi_node(0, "y").unwrap();
    let [_, abstol, vntol] = c.newton_tolerances();
    // Rounding the closed-loop voltage to f64 leaves a residual of about
    // 8.56e-12 V in the high-gain equation.
    let expected = 2.5 * gain / (gain + 1.);
    let residual = (expected - gain * (2.5 - expected)).abs();
    assert!(abstol < residual && residual < vntol);
    assert_eq!(c.flow_atol(branch.0), vntol);
    assert_eq!(c.flow_atol(c.initial().len() + local), vntol);
    assert_eq!(c.flow_atol(c.osdi_node(0, "z").unwrap().0), abstol);
    assert_eq!(c.flow_atol(out.0), abstol);
    for method in [
        Method::SpiceTrap,
        Method::Gear2,
        Method::BackwardEuler,
        Method::TrBdf2,
    ] {
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method,
                osdi_workers,
                initial_step: 5e-9,
                max_step: 5e-9,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
            let dc = sim.voltage(out);
            assert!((dc - expected).abs() < 1e-14);
            while sim.time < 1e-6 {
                sim.step(1e-6)?;
            }
            assert_eq!(sim.stats.rejection_reasons.newton, 0);
            assert!((sim.voltage(out) - dc).abs() < 1e-14);
            Ok((sim.trajectory_hash, sim.voltage(out).to_bits()))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn trap_sine_voltage_contribution_keeps_the_rc_time_scale() -> Result<()> {
    use crate::{AnalyticWaveform, Config, Method, Simulator};
    for scale in [1., 30.] {
        let mut b = reactive_fixture("-DVOLTAGE")?;
        b.set_osdi_bypass(false);
        let [a, i, o] = ["a", "i", "o"].map(|name| b.node(name));
        let sine = AnalyticWaveform::parse("sin", &[0., 0.1, 1e6], 5e-9, 2e-6)?;
        b.voltage(a, GROUND, Source::Analytic(sine));
        b.resistor(a, i, 1e3);
        b.capacitor(i, GROUND, 1e-10);
        b.resistor(o, GROUND, 1e3);
        b.add_osdi_instance(
            "reactive",
            &[("scale".into(), scale)],
            &[],
            &[],
            &[o, i],
            27.,
        )?;
        let c = b.build()?;
        assert_eq!(c.passive_linear_decomposition().active.controlled_sources, 1);
        let branch = c.osdi_node(0, "y").unwrap();
        assert!(c.is_osdi_flow_unknown(branch.0));
        assert_eq!(c.osdi_node_name(branch.0), Some("y"));
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                osdi_workers,
                initial_step: 5e-11,
                max_step: 5e-9,
                tral: Some(Default::default()),
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
            while sim.time < 2e-6 {
                sim.step(2e-6)?;
                assert!(sim.stats.accepted < 800);
            }
            let v = sim.voltage(o);
            // At two periods the RC startup term is down by exp(-20).
            let wrc = std::f64::consts::TAU * 0.1;
            let expected = (-wrc / (1. + wrc * wrc)).tanh();
            assert!((v / scale - expected).abs() < 5e-5);
            assert!((v + 1e3 * sim.voltage(branch)).abs() < 1e-12);
            Ok((sim.trajectory_hash, sim.stats.accepted, v.to_bits()))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn reverse_junction_retries_only_undefined_probes() -> Result<()> {
    let mut b = reactive_fixture("-DJUNCTION")?;
    let p = b.node("p");
    b.voltage(p, GROUND, Source::Dc(-2.));
    for (scale, why) in [(2., "ChargeNotConserved"), (3., "NonFiniteStamp")] {
        let err = add_reactive(&mut b, p, scale).unwrap_err();
        assert!(err.to_string().contains(why), "{err}");
    }
    b.add_osdi_instance("reactive", &[], &[], &[], &[p, GROUND], 27.)?;
    let c = b.build()?;
    let capacitance = 1e-12 / (1.0_f64 + 2. / 0.7).sqrt();
    for worker in [c.worker_clone()?, c] {
        let x = worker.dc(0., &Backend::Auto)?;
        let (_, q) = worker.ac_jacobians(0., &x)?;
        assert_eq!(q.get(p.0, p.0), capacitance);
    }
    Ok(())
}

#[test]
fn high_voltage_rating_requires_a_finite_drain_stamp() -> Result<()> {
    let mut b = reactive_fixture("-DHV")?;
    let [d, g] = ["d", "g"].map(|name| b.node(name));
    let mut add = |rating| {
        let card = [("scale".into(), 2.), ("vds_max".into(), rating)];
        b.add_osdi_instance("hisimhv_va", &card, &[], &[], &[d, g, GROUND, GROUND], 27.)
    };
    add(20.)?;
    let err = add(40.).unwrap_err();
    assert!(err.to_string().contains("NonFiniteStamp"), "{err}");
    Ok(())
}

#[test]
fn jacobian_probes_find_both_one_sided_domains() -> Result<()> {
    let mut b = reactive_fixture("-DJUNCTION")?;
    let p = b.node("p");
    for (scale, voltage, expected) in [(4., -2., -2_f64.sqrt()), (5., 2., 1.8_f64.ln())] {
        add_reactive(&mut b, p, scale)?;
        let arena = b.arenas.last_mut().unwrap();
        let out = arena
            .eval(&[voltage], 0., abi::ANALYSIS_DC)
            .map_err(native_error)?;
        assert!((out.f[0] - 1e-3 * expected).abs() < 1e-17);
    }
    Ok(())
}

#[test]
fn biased_integral_uses_state_units_only_for_transient_identity_storage() -> Result<()> {
    // Identical descriptor and IC. Only the second instance retains a
    // terminal derivative in transient. At zero bias both have Q = x.
    let mut b = reactive_fixture("-DBIASED_IC")?;
    let p = b.node("p");
    add_reactive(&mut b, p, 1.)?;
    add_reactive(&mut b, p, 2.)?;
    let c = b.build()?;
    let first = c.initial().len();
    let second = first + c.core.layouts[0].rows().len();
    // Row 2 is electrical KCL with unit current gain from the state.
    assert_eq!(
        c.integrator_atol(first + 2, 1e-6),
        Some(c.current_tolerance())
    );
    assert_eq!(c.integrator_atol(second + 2, 1e-6), None);
    Ok(())
}

#[test]
fn osdi_diagonal_charge_is_not_an_integrator() -> Result<()> {
    let mut b = reactive_fixture("-DDIAGONAL_CHARGE")?;
    let p = b.node("p");
    add_reactive(&mut b, p, 1.)?;
    let c = b.build()?;
    // Both dimensionless equations have a lone diagonal. Grounding the
    // second terminal shifts them to compact slots 1 and 2.
    let layout = &c.core.layouts[0];
    assert_eq!(layout.layout.absolute_storage, [1, 2]);
    let start = c.initial().len();
    assert_eq!(c.integrator_atol(start + 1, 1e-6), None);
    assert_eq!(c.integrator_atol(start + 2, 1e-6), Some(1e-6));
    Ok(())
}

#[test]
fn osdi_collapsed_implicit_storage_distinguishes_idt_from_nonlinear_ddt() -> Result<()> {
    let dir = crate::native::build_dir();
    std::fs::write(
        dir.join("mixed.va"),
        r#"`include "disciplines.vams"
module mixed(i,o);
  inout i,o; electrical i,o,x;
  parameter real r=0, gain=1;
  real q;
  analog begin
    if (r>0) I(i,x) <+ V(i,x)/r;
    else V(i,x) <+ 0;
    q = 1p*V(x)*V(x);
    I(x) <+ tanh(ddt(q));
    V(o) <+ gain*idt(V(x),0);
  end
endmodule"#,
    )
    .unwrap();
    let run = std::process::Command::new("openvaf-r")
        .current_dir(&dir)
        .args(["mixed.va", "-o", "mixed.osdi"])
        .output();
    if run.as_ref().is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound) {
        eprintln!("optional openvaf-r unavailable");
        return Ok(());
    }
    let run = run.unwrap();
    assert!(run.status.success(), "{run:?}");
    let mut b = super::tests::with_osdi_fixture(CircuitBuilder::new(), &dir.join("mixed.osdi"))?;
    let input = b.node("i");
    b.voltage(input, GROUND, Source::Dc(0.5));
    let mut maps = Vec::new();
    for (name, r, gain) in [("a", 0., 1e9), ("b", 100., 2.)] {
        let out = b.node(name);
        let card = [("r".into(), r), ("gain".into(), gain)];
        b.add_osdi_instance("mixed", &card, &[], &[], &[input, out], 27.)?;
        let arena = b.arenas.last().unwrap();
        assert_eq!(!arena.collapsed_pairs().is_empty(), r == 0.);
        maps.push((arena.scatter().local_to_external.clone(), gain));
    }
    let c = b.build()?;
    assert_eq!(c.osdi_node(0, "x"), Some(input));
    let mut bias = c.initial();
    bias.fill(0.5);
    let q = c.truncation_charges(0., &bias)?;
    let mut start = bias.len();
    for (device, (rows, gain)) in maps.iter().enumerate() {
        let state = c.osdi_node(device, "implicit_equation_0").unwrap().0;
        let charge = c.osdi_node(device, "implicit_equation_1").unwrap().0;
        let layout = &c.core.layouts[device];
        assert_eq!(layout.absolute_storage_rows().collect::<Vec<_>>(), [state]);
        for (slot, &external) in rows.iter().enumerate() {
            let row = external as usize;
            assert_eq!(layout.rows()[slot], row);
            let expected = (row == state).then_some(1e-6 / gain);
            assert_eq!(c.integrator_atol(start + slot, 1e-6), expected);
            if row == charge {
                assert_eq!(q[start + slot], 0.25e-12);
            } else if row == state {
                assert_eq!(q[start + slot], bias[row]);
            }
        }
        start += rows.len();
    }
    assert_eq!(start, q.len());
    Ok(())
}

#[test]
fn implicit_ground_keeps_terminal_and_private_storage() -> Result<()> {
    let mut b = reactive_fixture("-DPOLE")?;
    let p = b.node("p");
    b.voltage(p, GROUND, Source::Dc(1.));
    let err = add_reactive(&mut b, p, 2.).unwrap_err();
    assert!(err.to_string().contains("dQ/dV"), "{err}");
    b.add_osdi_instance("reactive", &[], &[], &[], &[p, GROUND], 27.)?;
    let c = b.build()?;
    let x = c.dc(0., &Backend::Auto)?;
    let (_, q) = c.ac_jacobians(0., &x)?;
    let rows = c.core.layouts[0].rows();
    assert_eq!(x[rows[1]], 0.5);
    assert_eq!(q.get(p.0, p.0), 50e-12);
    assert_eq!(q.get(rows[1], rows[1]), 1e-9);
    Ok(())
}

fn backward_euler(c: &Circuit, osdi_workers: usize, h: f64) -> Result<crate::Simulator> {
    use crate::{Config, Method, Simulator};
    let cfg = Config {
        method: Method::BackwardEuler,
        osdi_workers,
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Default::default()
    };
    Simulator::new(c.worker_clone()?, cfg, vec![], true)
}

#[test]
fn terminal_shunt_keeps_charge_across_source_steps() -> Result<()> {
    let mut b = reactive_fixture("-DPOLE")?;
    let [a, p] = ["a", "p"].map(|name| b.node(name));
    let h = 1e-8;
    b.voltage(
        a,
        GROUND,
        Source::Pwl(vec![(0., 0.), (h, 0.), (h, 1.), (2. * h, 1.), (2. * h, 0.)]),
    );
    b.resistor(a, p, 1e3);
    add_reactive(&mut b, p, 1.)?;
    let c = b.build()?;
    let y = c.core.layouts[0].rows()[1];
    let run = |osdi_workers| -> Result<_> {
        let mut sim = backward_euler(&c, osdi_workers, h)?;
        for (edge, before, after) in [(h, 0., 1.), (2. * h, 1., 0.)] {
            let (step, _) = sim.step(edge)?;
            assert_eq!(step.end, edge);
            assert_eq!((step.last[a.0], sim.voltage(a)), (before, after));
            for row in [p.0, y] {
                assert!((sim.x[row] - step.last[row]).abs() < 1e-14);
            }
        }
        // One BE step through the 1k input and two 1k ladder resistors.
        // In mS, (2 + 5)*p - y = 1 and (2 + 100)*y = p.
        assert!((sim.voltage(p) - 102. / 713.).abs() < 1e-12);
        assert!((sim.x[y] - 1. / 713.).abs() < 1e-12);
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn wide_secants_cannot_hide_a_local_current_derivative() -> Result<()> {
    let mut b = reactive_fixture("-DJUNCTION")?;
    let p = b.node("p");
    let err = add_reactive(&mut b, p, 6.).unwrap_err();
    assert!(
        err.to_string().contains("dF/dV row 0 col 0: stamped 0"),
        "{err}"
    );
    Ok(())
}

#[test]
fn gaussian_curvature_is_not_roundoff_at_twice_the_span() -> Result<()> {
    let mut b = reactive_fixture("-DJUNCTION")?;
    let p = b.node("p");
    let err = add_reactive(&mut b, p, 7.).unwrap_err();
    assert!(
        err.to_string().contains("dF/dV row 0 col 0: stamped 0"),
        "{err}"
    );
    Ok(())
}

#[test]
fn wider_span_recovers_a_real_stamp_on_two_amps_of_standing_current() -> Result<()> {
    let mut b = reactive_fixture("-DJUNCTION")?;
    let p = b.node("p");
    add_reactive(&mut b, p, 9.)
}

#[test]
fn narrow_gaussian_on_two_amps_cannot_disappear_in_a_wider_retry() -> Result<()> {
    let mut b = reactive_fixture("-DJUNCTION")?;
    let p = b.node("p");
    // At 2 A both h and 2h resolve a slope, but 16h misses the bump.
    for standing in [2., 3., 4., 10., 32.] {
        let card = [("scale".into(), 8.), ("r".into(), standing)];
        let err = b
            .add_osdi_instance("reactive", &card, &[], &[], &[p, GROUND], 27.)
            .unwrap_err();
        assert!(
            err.to_string().contains("dF/dV row 0 col 0: stamped 0"),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn stopped_wider_probe_preserves_the_gaussian_zero_stamp_mismatch() -> Result<()> {
    let mut b = reactive_fixture("-DJUNCTION")?;
    let p = b.node("p");
    let err = add_reactive(&mut b, p, 10.).unwrap_err();
    assert!(
        err.to_string().contains("dF/dV row 0 col 0: stamped 0"),
        "{err}"
    );
    Ok(())
}

#[test]
fn coupled_shunts_still_check_the_static_newton_stamp() -> Result<()> {
    let mut b = reactive_fixture("-DCOUPLED")?;
    let p = b.node("p");
    let err = add_reactive(&mut b, p, 4.).unwrap_err();
    assert!(
        err.to_string().contains("dF/dV row 0 col 0: stamped 2e-3"),
        "{err}"
    );
    Ok(())
}

#[test]
fn coupled_shunts_require_reciprocity_and_an_independent_charge_residual() -> Result<()> {
    let mut b = reactive_fixture("-DCOUPLED")?;
    let p = b.node("p");
    b.voltage(p, GROUND, Source::Dc(1.));
    for scale in [2., 3.] {
        let err = add_reactive(&mut b, p, scale).unwrap_err();
        assert!(err.to_string().contains("ChargeNotConserved"), "{err}");
    }
    add_reactive(&mut b, p, 1.)?;
    let c = b.build()?;
    let x = c.dc(0., &Backend::Auto)?;
    let (_, q) = c.ac_jacobians(0., &x)?;
    let y = c.core.layouts[0].rows()[1];
    assert_eq!(q.get(p.0, y), -2e-12);
    assert_eq!(q.get(y, p.0), -2e-12);
    assert_eq!(q.get(p.0, p.0), 50e-12 + 2e-12);
    assert_eq!(q.get(y, y), 1e-9 + 2e-12);
    Ok(())
}

#[test]
fn controlled_charge_return_is_still_checked_alongside_a_shunt() -> Result<()> {
    let mut b = reactive_fixture("-DTRANSFER")?;
    let p = b.node("p");
    add_reactive(&mut b, p, 1.)?;
    let err = add_reactive(&mut b, p, 2.).unwrap_err();
    assert!(err.to_string().contains("ChargeNotConserved"), "{err}");
    Ok(())
}

fn harmonic_bits(hb: &HarmonicBalance) -> Vec<u64> {
    hb.harmonics
        .iter()
        .flatten()
        .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
        .collect()
}

fn shooting_bits(
    sim: &crate::Simulator,
    period: f64,
    state: usize,
    expected: f64,
) -> Result<Vec<u64>> {
    use crate::floquet::{ForcedOrbit, Shooting};
    let orbit = ForcedOrbit::shoot(
        sim,
        Shooting {
            period,
            max_newton: 8,
            atol: 1e-10,
            rtol: 1e-6,
        },
    )?;
    orbit.require_stable()?;
    let mut bits = Vec::new();
    for (time, x) in orbit.samples() {
        assert!(
            (x[state] - expected).abs() < 1e-10,
            "t={time} x={}",
            x[state]
        );
        bits.push(time.to_bits());
        bits.extend(x.iter().map(|x| x.to_bits()));
    }
    Ok(bits)
}

#[test]
fn idle_integral_preserves_ic_in_hb_and_shooting() -> Result<()> {
    use crate::{AnalyticWaveform, Config, Simulator};
    let mut b = reactive_fixture("-DIDLE")?;
    let [a, o] = ["a", "o"].map(|name| b.node(name));
    let wave = AnalyticWaveform::parse("sin", &[0.5, 0.1, 1e6], 1e-8, 1e-6)?;
    b.voltage(a, GROUND, Source::Analytic(wave));
    b.resistor(a, o, 1e3);
    b.capacitor(o, GROUND, 10e-12);
    b.add_osdi_instance("reactive", &[], &[], &[], &[o, GROUND], 27.)?;
    assert_eq!(b.arenas[0].num_fixed_integrals(), 1);
    let mut c = b.build()?;
    let state = c.core.layouts[0].rows()[2];
    // At the same bias a periodic tangent must never leak into a step.
    let x = c.dc(0., &Backend::Auto)?;
    for (origin, expected) in [(None, (1., 0.)), (Some(0.), (0., 1.)), (None, (1., 0.))] {
        c.native_step_origin(origin)?;
        let (g, q) = c.transient_jacobians(0., &x)?;
        assert_eq!((g.get(state, state), q.get(state, state)), expected);
    }
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            osdi_workers,
            adaptive: false,
            initial_step: 1e-8,
            max_step: 1e-8,
            ..Default::default()
        };
        let sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
        let expected = 0.05 / (1. + (std::f64::consts::TAU * 0.005).powi(2)).sqrt();
        let mut bits = Vec::new();
        for order in [3, 5, 7] {
            let hb = sim.harmonic_balance(1e6, order)?;
            assert_eq!(hb.harmonics.len(), order + 1);
            assert!((hb.harmonics[0][state].re - 0.3).abs() < 1e-12);
            for (k, harmonic) in hb.harmonics.iter().enumerate().skip(1) {
                assert_eq!(
                    harmonic[state],
                    crate::Complex64::default(),
                    "K={order}, k={k}"
                );
            }
            assert!((hb.harmonics[0][o.0].re - 0.25).abs() < 1e-12);
            assert!((2. * hb.harmonics[1][o.0].abs() - expected).abs() < 1e-12);
            bits.extend(harmonic_bits(&hb));
        }
        Ok((bits, shooting_bits(&sim, 1e-6, state, 0.3)?))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn switched_integral_rejects_standalone_linearization_when_active() -> Result<()> {
    let (c, gate, state) = gated_integral("-DSWITCHED", 3., 1., 1)?;
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let mut x = c.dc(0., &Backend::Auto)?;
        let (g, q) = c.transient_jacobians(0., &x)?;
        assert_eq!((g.get(state, state), q.get(state, state)), (1., 0.));
        x[gate.0] = 4.;
        let err = c.transient_jacobians(0., &x).unwrap_err().to_string();
        assert!(err.contains("unexpected active integral"), "{err}");
        Ok(err)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn failed_osdi04_step_restores_idle_integral_linearization() -> Result<()> {
    let (c, _, state) = gated_integral("-DFAIL_STEP", 3., 1., 1)?;
    assert_eq!(
        c.osdi_model_info(0).unwrap().version,
        zams_osdi::AbiVersion::V0_4
    );
    let run = |workers| -> Result<_> {
        let mut sim = backward_euler(&c, workers, 1. / 32.)?;
        let err = sim.step(1.).unwrap_err();
        assert!(is_fatal_osdi_error(&err), "{err}");
        assert_eq!(sim.time, 0.);
        // Check the failed step's own pool before HB builds its phase workers.
        let (g, q) = sim.circuit.transient_jacobians(sim.time, &sim.x)?;
        assert_eq!((g.get(state, state), q.get(state, state)), (1., 0.));
        let hb = sim.harmonic_balance(1., 3)?;
        assert!((hb.harmonics[0][state].re - 0.3).abs() < 1e-12);
        Ok(harmonic_bits(&hb))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn weak_or_observable_integrals_keep_their_dynamic_row() -> Result<()> {
    let mut b = reactive_fixture("-DINTEGRAL")?;
    let p = b.node("p");
    // Weak feedback, observable private output, then feedback enabled only
    // outside all setup probes. The instantaneous input is zero in each.
    for scale in [2., 3., 4.] {
        add_reactive(&mut b, p, scale)?;
        let arena = b.arenas.last_mut().unwrap();
        assert_eq!(arena.num_fixed_integrals(), 0);
        for gate in [2., 0.] {
            for jacobian in [true, false] {
                let out = arena
                    .eval_dae_with_gmin(&[gate, 0.3, 0.7], 0., abi::ANALYSIS_TRAN, 1e-12, jacobian)
                    .map_err(native_error)?;
                assert_eq!((out.f[2], out.q[2]), (0., 0.7));
                if jacobian {
                    assert_eq!((out.jr[15], out.jq[15]), (0., 1.));
                }
            }
        }
    }
    Ok(())
}

fn gated_integral(
    law: &str,
    offset: f64,
    scale: f64,
    expected_fixed: usize,
) -> Result<(Circuit, Node, usize)> {
    let mut b = reactive_fixture(law)?;
    let gate = b.node("gate");
    let wave = crate::AnalyticWaveform::parse("sin", &[offset, 0.75, 1.], 1. / 32., 1.)?;
    b.voltage(gate, GROUND, Source::Analytic(wave));
    add_reactive(&mut b, gate, scale)?;
    assert_eq!(b.arenas[0].num_fixed_integrals(), expected_fixed);
    let c = b.build()?;
    let state = c.core.layouts[0].rows()[2];
    Ok((c, gate, state))
}

#[test]
fn dc_clamps_idt_at_its_initial_condition_after_a_dynamic_load() -> Result<()> {
    let (c, _, state) = gated_integral("-DINTEGRAL", 1.25, 5., 0)?;
    let x = c.dc(0., &Backend::Auto)?;
    assert_eq!(x[state], 0.3);
    let mut w = c.workspace.lock().unwrap();
    let n = w.native.as_mut().unwrap();
    n.eval(0., &x, EvalMode::SAMPLE, c.core.gmin, true)?;
    let slot = n.charge_csc[n.jq.slot(state, state)];
    assert_eq!(n.jq_csc[slot], 1.);
    assert!(!n.integral_clamped(state, x[state]));

    let dc = EvalMode {
        analysis: Analysis::Dc,
        ..EvalMode::SAMPLE
    };
    n.eval(0., &x, dc, c.core.gmin, true)?;
    assert!(n.jq_dirty && n.jq_csc[slot] == 1.);
    assert!(n.integral_clamped(state, x[state]));
    n.clear_stale_jq();
    assert!(n.integral_clamped(state, x[state]));
    Ok(())
}

#[test]
fn gated_integral_resumes_after_cutoff_in_transient() -> Result<()> {
    let (c, gate, state) = gated_integral("-DINTEGRAL", 1.25, 5., 0)?;
    let run = |osdi_workers| -> Result<_> {
        let mut sim = backward_euler(&c, osdi_workers, 1. / 32.)?;
        let mut expected = 0.3;
        let mut phases = Vec::new();
        while sim.time < 1. {
            let (step, _) = sim.step(1.)?;
            let on = sim.voltage(gate) > 1.;
            if phases.last() != Some(&on) {
                phases.push(on);
            }
            if on {
                let k = 4. * (step.end - step.start);
                expected = (expected + k * 0.7) / (1. + k);
            }
            assert!(
                (sim.x[state] - expected).abs() < 1e-12,
                "t={} x={} expected={expected}",
                sim.time,
                sim.x[state]
            );
        }
        assert_eq!(phases, [true, false, true]);
        Ok((sim.trajectory_hash, shooting_bits(&sim, 1., state, 0.7)?))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn gated_integral_keeps_its_state_through_idle_hb_phases() -> Result<()> {
    // At a cutoff DC seed the first constant orbit has a singular mean
    // Jacobian. GCRO-DR can regularize just the preconditioner in that case.
    let cold = HbKrylov::GcroDr {
        bandwidth: 0,
        restart: 20,
        recycle: 0,
    };
    for (offset, scale, target, method) in [
        (1.25, 5., 0.7, HbKrylov::Standard),
        (0.8, 4., 0.3, cold),
    ] {
        let (c, gate, state) = gated_integral("-DINTEGRAL", offset, scale, 0)?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let (hb, _) = c.harmonic_balance_krylov(1., 5, method)?;
            // With a nonempty on interval the only periodic solution is
            // the relaxation target, including in cutoff.
            let phases = hb.phase_states();
            assert!(phases.iter().any(|x| x[gate.0] > 1.));
            assert!(phases.iter().any(|x| x[gate.0] < 1.));
            for x in phases {
                assert!((x[state] - target).abs() < 1e-10, "x={}", x[state]);
                let (g, q) = c.transient_jacobians(0., &x)?;
                assert_eq!((g.get(state, state), q.get(state, state)), (0., 1.));
            }
            Ok(harmonic_bits(&hb))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn psp103_nqs_hb_matches_transient_with_four_unused_integrals() -> Result<()> {
    let path = crate::osdi_dir::osdi_dir().join("osdi/psp103_nqs.osdi");
    if crate::osdi_dir::configured_dir().is_none() && !path.is_file() {
        eprintln!("OSDI fixture unavailable at {}", path.display());
        return Ok(());
    }
    let mut b = super::tests::with_osdi_fixture(CircuitBuilder::new(), &path)?;
    let [vdd, d, g, drive] = ["vdd", "d", "g", "drive"].map(|name| b.node(name));
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    b.resistor(vdd, d, 1e3);
    b.capacitor(d, GROUND, 50e-15);
    b.add_osdi_instance(
        "pspnqs103va",
        &[("type".into(), 1.), ("swnqs".into(), 5.)],
        &[],
        &[("w".into(), 2e-6), ("l".into(), 1e-6)],
        &[d, g, GROUND, GROUND],
        27.,
    )?;
    assert_eq!(b.arenas[0].num_fixed_integrals(), 4);
    b.resistor(drive, g, 50.);
    let wave = crate::AnalyticWaveform::parse("sin", &[0.8, 0.05, 1e8], 20e-12, 40e-9)?;
    b.voltage(drive, GROUND, Source::Analytic(wave));
    let c = b.build()?;
    c.set_osdi_workers(1);
    let hb = c.harmonic_balance(1e8, 9)?;
    c.set_osdi_workers(4);
    assert_eq!(
        harmonic_bits(&hb),
        harmonic_bits(&c.harmonic_balance(1e8, 9)?)
    );
    // Fourier coefficients of the last period of the 40 ns transient.
    assert!((hb.harmonics[0][d.0].re - 1.08149360066).abs() < 1e-7);
    assert!((2. * hb.harmonics[1][d.0].abs() - 0.022207272).abs() < 1e-8);
    Ok(())
}

fn qualification_evals(arena: &mut OsdiArena) -> Result<u64> {
    let entry = arena.snapshot();
    arena
        .eval(&vec![0.; arena.active_nodes()], 0., abi::ANALYSIS_DC)
        .map_err(native_error)?;
    let callbacks = arena.snapshot().epoch() - 1;
    arena.restore(&entry).map_err(native_error)?;
    Ok(callbacks)
}

#[test]
fn sweep_and_worker_share_certificates_and_witness_each_arena() -> Result<()> {
    let mut deck = crate::parse_spice_str(
        "mismatch sweep\n.model dut mos4\nM1 d g 0 0 dut delvto=0.01\nM2 d g 0 0 dut delvto=0.02",
        None,
    )?;
    deck.libraries.push(mock_mos().into());
    let mut cache = DeckModelCache::default();
    let mut first = unsafe { deck.circuit_builder_cached(&mut cache)? };
    assert!(qualification_evals(&mut first.arenas[0])? > 1);
    assert!(qualification_evals(&mut first.arenas[1])? > 1);
    let mut next = unsafe { deck.circuit_builder_cached(&mut cache)? };
    assert_eq!(next.arenas.len(), first.arenas.len());
    for (cached, full) in next.arenas.iter_mut().zip(&first.arenas) {
        assert_eq!(qualification_evals(cached)?, 1);
        assert_eq!(cached.purity_report(), full.purity_report());
    }
    let circuit = next.build()?;
    let worker = circuit.worker_clone_with_recipe(&[(0, "delvto", 0.03)])?;
    let workspace = worker.workspace.lock().unwrap();
    let mut pool = workspace.native.as_ref().unwrap().pool.lock().unwrap();
    assert!(qualification_evals(&mut pool.devices[0])? > 1);
    assert_eq!(qualification_evals(&mut pool.devices[1])?, 1);
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi PSP103 library and archived 1,000-MOS deck"]
fn psp103_pelgrom_build_speedup() -> Result<()> {
    let path = crate::osdi_dir::osdi_dir().join("oracle/decks/psp103_1kmos_chain.sp");
    let deck = crate::parse_spice_str(&crate::archived_deck::read_deck(&path), path.parent())?;
    let nominal = unsafe { deck.build_circuit()? };
    assert_eq!(nominal.core.recipes.len(), 1000);
    // Compare both polarities with full K5 at both ends of the audited
    // threshold range. Larger offsets still require individual qualification.
    // Canonical order groups like polarities. Reusing the same polarity
    // twice would turn the second out-of-range probe into an exact cache hit.
    let cards = deck.assembly_order();
    for name in ["nmp0", "nmn0"] {
        let slot = cards
            .iter()
            .filter(|(_, e)| e.kind == 'n')
            .position(|(_, e)| e.name == name)
            .unwrap();
        let base = &nominal.core.recipes[slot].0;
        for offset in [-0.05, 0.05, 0.051] {
            let mut recipe = base.clone();
            let (_, v) = recipe
                .instance
                .make_mut()
                .iter_mut()
                .find(|(name, _)| name.eq_ignore_ascii_case("delvto"))
                .unwrap();
            *v = offset;
            let mut cached = recipe.build()?;
            assert_eq!(qualification_evals(&mut cached)? == 1, offset <= 0.05);
            recipe.certificates = Default::default();
            let full = recipe.build()?;
            assert!(cached.purity_report().max_col_sum.is_finite());
            assert_eq!(cached.purity_report(), full.purity_report());
        }
    }
    measure_pelgrom_builds(nominal, |round| round + 1, 1)
}

#[test]
fn pelgrom_certificate_build_speedup() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    unsafe { builder.load_osdi_library(mock_mos())? };
    let gate = builder.node("g");
    for i in 0..1024 {
        let drain = builder.node(&format!("d{}", i / 8));
        builder.add_osdi_instance("mos4", &[], &[], &[], &[drain, gate, GROUND, GROUND], 27.)?;
    }
    // The exact-card build lasts only a few milliseconds. Time a batch of
    // fresh workers over a comparable interval to one fully qualified build.
    measure_pelgrom_builds(builder.build()?, |_| 0, 15)
}

// Building a worker is single-threaded. On a busy runner one scheduling
// delay can exceed the entire cached build, even for the median sample.
#[cfg(all(target_os = "linux", target_pointer_width = "64"))]
fn build_clock() -> Duration {
    const CLOCK_THREAD_CPUTIME_ID: i32 = 3;
    #[repr(C)]
    struct Timespec {
        sec: i64,
        nsec: i64,
    }
    unsafe extern "C" {
        fn clock_gettime(clock: i32, time: *mut Timespec) -> i32;
    }
    let mut time = Timespec { sec: 0, nsec: 0 };
    // SAFETY: time is writable and matches the 64-bit Linux timespec ABI.
    let rc = unsafe { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut time) };
    assert_eq!(rc, 0, "clock_gettime: {}", std::io::Error::last_os_error());
    Duration::new(time.sec as u64, time.nsec as u32)
}

// Wait for concurrent tests to finish. Each one keeps a thread alive, so only
// this test and the harness remain at the end. The wait is bounded.
fn wait_for_sibling_tests() {
    #[cfg(target_os = "linux")]
    for _ in 0..1200 {
        if std::fs::read_dir("/proc/self/task").unwrap().count() <= 2 {
            return;
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    #[cfg(not(target_os = "linux"))]
    std::thread::sleep(Duration::from_secs(10));
}

fn measure_pelgrom_builds(
    nominal: Circuit,
    draw: impl Fn(u64) -> u64,
    cached_builds: u32,
) -> Result<()> {
    #[cfg(not(all(target_os = "linux", target_pointer_width = "64")))]
    let build_clock = {
        let epoch = std::time::Instant::now();
        move || epoch.elapsed()
    };
    let count = nominal.core.recipes.len();
    let specs: Vec<_> = (0..count)
        .map(|instance| PelgromParameter {
            instance,
            parameter: "delvto",
            coefficient: 1e-9,
        })
        .collect();
    // Seed draw zero. The pinned PSP benchmark times five unseen draws.
    // The arbitrary native fixture only qualifies for exact-card reuse.
    PelgromMismatch::new(&nominal, &specs)?.worker(2718, 0)?;
    let measure = |cached: bool, trial| -> Result<Duration> {
        let mut template = nominal.clone();
        if !cached {
            // Private empty cache per device forces a full qualification
            // on every draw. Library, model and topology sharing are identical.
            let core = Arc::make_mut(&mut template.core);
            for (recipe, _) in Arc::make_mut(&mut core.recipes) {
                recipe.certificates = Default::default();
            }
        }
        let plan = PelgromMismatch::new(&template, &specs)?;
        let builds = if cached { cached_builds } else { 1 };
        // Take the median within each batch and across all five paired trials.
        let mut elapsed = Vec::with_capacity(builds as usize);
        for _ in 0..builds {
            let start = build_clock();
            let worker = plan.worker(2718, draw(trial))?;
            elapsed.push(build_clock() - start);
            std::hint::black_box(worker);
        }
        elapsed.sort_unstable();
        Ok(elapsed[elapsed.len() / 2])
    };
    // Cache and memory contention inflates even thread CPU time, mostly for the
    // cached build. Repeat a missed round up to twice, after concurrent tests
    // finish. Compare the fastest median of each side, so a slowed full build
    // cannot raise the ratio.
    let (mut best_full, mut best_cached) = (Duration::MAX, Duration::MAX);
    let mut speedup = 0.;
    for round in 1..=3 {
        let (mut full, mut cached) = (Vec::new(), Vec::new());
        for trial in 0..5 {
            if trial % 2 == 0 {
                cached.push(measure(true, trial)?);
                full.push(measure(false, trial)?);
            } else {
                full.push(measure(false, trial)?);
                cached.push(measure(true, trial)?);
            }
        }
        full.sort();
        cached.sort();
        best_full = best_full.min(full[2]);
        best_cached = best_cached.min(cached[2]);
        speedup = best_full.as_secs_f64() / best_cached.as_secs_f64();
        println!(
            "{count}-device Pelgrom worker build medians (draws {first}..={last}, round {round}): full {:?}, cached {:?}, best {speedup:.1}x",
            full[2], cached[2], first=draw(0), last=draw(4)
        );
        if speedup >= 15. {
            break;
        }
        if round < 3 {
            wait_for_sibling_tests();
        }
    }
    assert!(speedup >= 15., "build speedup {speedup:.1}x");
    Ok(())
}

#[test]
fn conflicting_osdi_providers_fail_before_partial_registration() -> Result<()> {
    let dir = crate::native::build_dir();
    let mocks = Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    let single = dir.join("single.osdi");
    let pair = dir.join("pair.osdi");
    crate::native::compile(
        &mocks.join("mock_bsim.c"),
        &single,
        &[r#"-DMODEL_NAME="ReSiStOr_2""#],
    );
    crate::native::compile(
        &mocks.join("mock_compat.c"),
        &pair,
        &["-DMINOR=4", "-DSTRIDE=352"],
    );
    let mut cache = DeckModelCache::default();
    for path in [&single, &pair] {
        let b = super::tests::with_osdi_fixture(CircuitBuilder::new(), path)?;
        cache.register_library(path, &b.libraries.loaded[0].library);
    }
    for (first, second) in [(&single, &pair), (&pair, &single)] {
        let diagnostic = |e: crate::api::AmsError| {
            let text = e.to_string().to_ascii_lowercase();
            assert!(
                text.contains("duplicate osdi descriptor") && text.contains("resistor_2"),
                "{text}"
            );
            let position = |path: &Path| {
                text.find(path.file_name().unwrap().to_str().unwrap())
                    .unwrap()
            };
            assert!(position(first) < position(second), "{text}");
        };
        let mut b = super::tests::with_osdi_fixture(CircuitBuilder::new(), first)?;
        b = super::tests::with_osdi_fixture(b, first)?;
        assert_eq!(b.libraries.loaded.len(), 1);
        let other = cache.library(second).unwrap().clone();
        diagnostic(b.libraries.attach(other).unwrap_err());
        assert_eq!(b.libraries.loaded.len(), 1);
        assert_eq!(b.libraries.find_model("resistor").is_some(), first == &pair);
        let mut registered = CircuitBuilder::new();
        cache.attach_registered(&mut registered, first)?;
        diagnostic(cache.attach_registered(&mut registered, second).unwrap_err());
        assert_eq!(registered.libraries.loaded.len(), 1);
    }
    Ok(())
}

#[test]
fn saturated_deck_cache_builds_uncached_libraries_and_model_cards() -> Result<()> {
    let mut cache = DeckModelCache::default();
    let mut builder = CircuitBuilder::new();
    let library = unsafe { OsdiLibrary::load(mock_mos()) }.map_err(native_error)?;
    for i in 0..MAX_LIBRARY_PATHS {
        cache
            .libraries
            .insert(format!("cached-{i}").into(), library.clone());
    }
    unsafe {
        cache.attach(&mut builder, mock_mos())?;
    }
    assert_eq!(cache.libraries.len(), MAX_LIBRARY_PATHS);
    let gate = builder.node("g");
    let pins = [gate, gate, GROUND, GROUND];
    for i in 0..=MAX_MODEL_CARDS {
        builder.add_osdi_instance(
            "mos4",
            &[("w".into(), (1 + i) as f64 * 1e-6)],
            &[],
            &[],
            &pins,
            27.,
        )?;
    }
    assert_eq!(cache.models.lock().unwrap().len(), MAX_MODEL_CARDS);
    assert_eq!(builder.arenas.len(), MAX_MODEL_CARDS + 1);
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi SG13G2 PSP103 library and model cards"]
fn sg13g2_psp103_residual_bypass() -> Result<()> {
    use std::fmt::Write;

    // Twenty independent batches of 64 devices with a shared supply reduction.
    const PAIRS: usize = 640;
    let dir = crate::osdi_dir::osdi_dir();
    let mut deck = format!(
        "SG13G2 residual comparison\n.include {}\npre_osdi {}\n",
        dir.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod")
            .display(),
        dir.join("osdi/psp103.osdi").display()
    );
    for i in 0..PAIRS {
        writeln!(
            deck,
            "Mp{i} d{i} g{i} vdd vdd sg13g2_lv_pmos_psp w=1u l=0.13u"
        )
        .unwrap();
        writeln!(
            deck,
            "Mn{i} d{i} g{i} 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u"
        )
        .unwrap();
    }
    let deck = crate::parse_spice_str(&deck, None)?;
    let c = unsafe { deck.build_circuit()? };
    assert_eq!(c.core.recipes.len(), 2 * PAIRS);
    assert!(c
        .core
        .recipes
        .iter()
        .all(|(r, _)| r.library.is_pinned_psp103(&r.model)));
    let mut points = vec![c.initial(); 8];
    for (step, x) in points.iter_mut().enumerate() {
        x[c.node("vdd").unwrap().0] = 1.2;
        for i in 0..PAIRS {
            x[c.node(&format!("g{i}")).unwrap().0] = ((i + 7 * step) % 25) as f64 * 0.05;
            x[c.node(&format!("d{i}")).unwrap().0] = ((3 * i + step) % 13) as f64 * 0.1;
        }
    }

    let mut w = c.workspace.lock().unwrap();
    let n = w.native.as_mut().unwrap();
    assert!(n.colors.is_some());
    let residual_bits = |n: &Native| {
        [&n.f, &n.q, &n.lr, &n.lq, &n.local_charge, &n.current_scale]
            .into_iter()
            .flatten()
            .map(|v| {
                assert!(v.is_finite());
                v.to_bits()
            })
            .chain([n.limited as u64, n.bound_step.to_bits()])
            .collect::<Vec<_>>()
    };
    let jacobian_bits = |n: &Native| {
        n.jr.iter()
            .chain(&n.jq_csc)
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    };
    let mode = EvalMode::SAMPLE;
    let gmin = c.core.gmin;
    for (step, x) in points.iter().enumerate() {
        let t = step as f64 * 1e-12;
        n.set_workers(1);
        n.eval(t, x, mode, gmin, true)?;
        let expected = residual_bits(n);
        let jac = jacobian_bits(n);
        assert!(n.f.iter().any(|v| *v != 0.) && n.q.iter().any(|v| *v != 0.));
        for workers in [1, 20] {
            n.set_workers(workers);
            // Seed different Jacobians and prevent a whole-point cache hit.
            n.eval(t, &points[(step + 1) % points.len()], mode, gmin, true)?;
            let previous = jacobian_bits(n);
            assert_ne!(previous, jac);
            n.eval(t, x, mode, gmin, false)?;
            assert!(!n.has_jacobian);
            assert_eq!(residual_bits(n), expected);
            assert_eq!(jacobian_bits(n), previous);
            n.eval(t, x, mode, gmin, true)?;
            assert!(n.has_jacobian);
            assert_eq!(residual_bits(n), expected);
            assert_eq!(jacobian_bits(n), jac);
        }
    }

    // Alternate order and time only uncached assembly, excluding setup and comparisons.
    n.set_workers(1);
    let mut times = [Vec::new(), Vec::new()];
    for round in 0..9 {
        for jac in [round % 2 == 0, round % 2 != 0] {
            let start = Instant::now();
            for (i, x) in points.iter().cycle().take(24).enumerate() {
                n.eval(i as f64 * 1e-12, x, mode, gmin, jac)?;
            }
            times[jac as usize].push(start.elapsed() / 24);
        }
    }
    let [residual, full] = times.map(|mut samples| {
        samples.sort_unstable();
        samples[4]
    });
    println!(
        "SG13G2 PSP103 1T medians for {} devices, full {full:?}, residual {residual:?}, {:.3}x",
        n.devices.len(),
        full.as_secs_f64() / residual.as_secs_f64()
    );
    Ok(())
}

#[test]
fn psp103_chain_stamps_match_bitwise_across_workers() -> Result<()> {
    // Reproduce the PSP chain's shared rail and adjacent stages with the
    // charge-bearing mock so rebinding is exercised without a PDK.
    let mut builder = CircuitBuilder::new();
    unsafe { builder.load_osdi_library(mock_mos())? };
    let vdd = builder.node("vdd");
    let nodes: Vec<_> = (0..=500).map(|i| builder.node(&format!("n{i}"))).collect();
    for pair in nodes.windows(2) {
        for rail in [vdd, GROUND] {
            builder.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[],
                &[pair[1], pair[0], rail, rail],
                27.,
            )?;
        }
    }
    let c = builder.build()?;
    let mut x = c.initial();
    x[vdd.0] = 1.2;
    for (i, node) in nodes.iter().enumerate() {
        x[node.0] = (i % 25) as f64 * 0.05;
    }
    let run = |workers| -> Result<_> {
        let worker = c.worker_clone()?;
        let mut w = worker.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        assert_eq!(n.devices.len(), 1000);
        assert!(n.colors.is_some());
        n.set_workers(workers);
        let pool = n.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        // Rebind from split to combined loaders, repeat at the same bias
        // to exercise chord reuse, then return to split Jacobians.
        let mut bits = Vec::new();
        for form in [
            StampForm::Absolute,
            StampForm::TransientDelta(5e10),
            StampForm::TransientDelta(5e10),
            StampForm::Absolute,
        ] {
            n.eval_stamp(1e-9, &x, mode, c.core.gmin, true, &mut arenas, form)?;
            assert_eq!(
                n.combined_jacobian,
                matches!(form, StampForm::TransientDelta(_))
            );
            for v in [
                &n.f,
                &n.q,
                &n.lr,
                &n.lq,
                &n.current_scale,
                &n.local_charge,
                &n.jr,
                &n.jq_csc,
            ]
            .into_iter()
            .flatten()
            {
                assert!(v.is_finite());
                bits.push(v.to_bits());
            }
            bits.extend([n.limited as u64, n.bound_step.to_bits()]);
        }
        Ok(bits)
    };
    let reference = run(1)?;
    let parallel = run(20)?;
    assert_eq!(reference.len(), parallel.len());
    for (i, (a, b)) in reference.iter().zip(&parallel).enumerate() {
        assert_eq!(a, b, "mock MOS chain stamp mismatch at word {i}");
    }
    Ok(())
}
