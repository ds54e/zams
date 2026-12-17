#[path = "support/mock_mos.rs"]
mod fixture;
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;

use zams_solve::{
    adjoint::{ParamScope, ScopedParam},
    linear::Backend,
    parse_spice_str, Circuit, CircuitBuilder, DcMismatch, DcMismatchAxis, DcMismatchParameter,
    Node, Result, Source, GROUND,
};

fn axis(instance: usize, scope: ParamScope, name: &str, step: f64, sigma: f64) -> DcMismatchAxis {
    DcMismatchAxis {
        parameter: ScopedParam {
            instance,
            scope,
            name: name.into(),
            step,
        },
        sigma,
    }
}

fn close(got: f64, expected: f64) {
    let relative = ((got - expected) / expected).abs();
    assert!(
        relative < 1e-6,
        "{got:e} vs {expected:e}, relative error {relative:e}"
    );
}

fn bits(result: &DcMismatch) -> Vec<u64> {
    [result.output, result.variance]
        .into_iter()
        .chain(
            result
                .axes
                .iter()
                .flat_map(|a| [a.nominal, a.derivative, a.sensitivity, a.contribution]),
        )
        .map(f64::to_bits)
        .collect()
}

#[test]
fn osdi_resistor_model_name_and_alias_set_the_same_dc_bias() -> Result<()> {
    let solve = |key: &str, workers| -> Result<f64> {
        let mut b = resistor_builder()?;
        let out = b.node("out");
        b.current(GROUND, out, Source::Dc(2e-3));
        b.add_osdi_instance(
            "resistor",
            &[(key.into(), 500.)],
            &[],
            &[],
            &[out, GROUND],
            27.,
        )?;
        let mut c = b.build()?;
        c.set_osdi_workers(workers);
        Ok(c.operating_point(None, None, &Backend::Sparse)?[out.0])
    };
    // The stock descriptor exposes "current" only as an operating-point variable.
    assert!(solve("current", 1).is_err());
    let voltage = solve("R", 1)?;
    close(voltage, 1.);
    for key in ["R", "r", "resistance"] {
        assert_eq!(solve(key, 20)?.to_bits(), voltage.to_bits());
    }
    Ok(())
}

fn resistor_builder() -> Result<CircuitBuilder> {
    let lib = fixture::compile_mock("resistor");
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(&lib)? };
    Ok(b)
}

#[test]
fn divider_model_cards_and_signed_marginals() -> Result<()> {
    let mut b = resistor_builder()?;
    let supply = b.node("vdd");
    let mid = b.node("mid");
    b.voltage(supply, GROUND, Source::Dc(2.));
    // Parallel banks exercise twenty 64-device OSDI scatter batches. All
    // resistors share a model card whose last assignment uses an alias.
    const PER_ARM: usize = 640;
    for pins in [[supply, mid], [mid, GROUND]]
        .into_iter()
        .cycle()
        .take(2 * PER_ARM)
    {
        b.add_osdi_instance(
            "resistor",
            &[("r".into(), 500.), ("resistance".into(), 1000.)],
            &[],
            &[],
            &pins,
            27.,
        )?;
    }
    let c = b.build()?;
    c.set_osdi_workers(1);
    let worker = c.worker_clone()?;
    worker.set_osdi_workers(20);
    let axes = [
        axis(1, ParamScope::Model, "R", 0.1, 10.),
        axis(0, ParamScope::Model, "resistance", 0.1, 40.),
    ];
    // Vout = 2 Rbottom / (Rtop + Rbottom). For positive correlation
    // the smaller source can have a negative share of the total variance.
    for rho in [0., 0.75, -1., 1.] {
        let r = [vec![1., rho], vec![rho, 1.]];
        let result = c.dc_mismatch((mid, GROUND), &axes, Some(&r), &Backend::Sparse)?;
        close(result.output, 1.);
        let parallel = worker.dc_mismatch((mid, GROUND), &axes, Some(&r), &Backend::Sparse)?;
        assert_eq!(bits(&result), bits(&parallel));
        let s = [0.005, -0.02].map(|v| v / PER_ARM as f64);
        let mut variance = 0.;
        for (k, a) in result.axes.iter().enumerate() {
            assert_eq!(a.nominal, 1000.);
            close(a.derivative, s[k] / axes[k].sigma);
            close(a.sensitivity, s[k]);
            let marginal = s[k] * (s[k] + rho * s[1 - k]);
            close(a.contribution, marginal);
            variance += marginal;
        }
        close(result.variance, variance);
        if rho == 0. {
            let independent = c.dc_mismatch((mid, GROUND), &axes, None, &Backend::Sparse)?;
            assert_eq!(bits(&result), bits(&independent));
        }
    }
    Ok(())
}

// Each MOS receives a private model offset and an instance series resistance.
// V(a)-V(b) exercises a nonsymmetric transistor Jacobian and internal nodes.
fn mos_pair(offsets: [f64; 2], rd: [f64; 2]) -> Result<(Circuit, (Node, Node))> {
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(fixture::mock_mos())? };
    let gate = b.node("g");
    let rail = b.node("rail");
    let outputs = [b.node("a"), b.node("b")];
    b.voltage(gate, GROUND, Source::Dc(0.9));
    b.voltage(rail, GROUND, Source::Dc(0.8));
    for (i, &drain) in outputs.iter().enumerate() {
        b.resistor(rail, drain, 600. + 100. * i as f64);
        b.add_osdi_instance(
            "mos4",
            &[("delvto".into(), offsets[i])],
            &[],
            &[("rd".into(), rd[i])],
            &[drain, gate, GROUND, GROUND],
            27.,
        )?;
    }
    Ok((b.build()?, (outputs[0], outputs[1])))
}

#[test]
fn mixed_scopes_match_two_full_solves_per_axis() -> Result<()> {
    let (offsets, rd) = ([0.02; 2], [15., 23.]);
    let (c, out) = mos_pair(offsets, rd)?;
    let axes = [
        axis(0, ParamScope::Instance, "rd", 1e-2, 2.),
        axis(1, ParamScope::Model, "delvto", 1e-5, 0.01),
        axis(1, ParamScope::Instance, "rd", 1e-2, 3.),
        axis(0, ParamScope::Model, "delvto", 1e-5, 0.02),
    ];
    let serial = c.dc_mismatch(out, &axes, None, &Backend::Sparse)?;
    let mut worst = 0.0_f64;
    for (axis, result) in axes.iter().zip(&serial.axes) {
        let p = &axis.parameter;
        let h = 2.5 * p.step;
        let solve = |delta| -> Result<f64> {
            let (mut offsets, mut rd) = (offsets, rd);
            match p.scope {
                ParamScope::Instance => rd[p.instance] += delta,
                ParamScope::Model => offsets[p.instance] += delta,
            }
            let (mut perturbed, (a, b)) = mos_pair(offsets, rd)?;
            let x = perturbed.operating_point(None, None, &Backend::Sparse)?;
            Ok(x[a.0] - x[b.0])
        };
        let fd = (solve(h)? - solve(-h)?) / (2. * h);
        close(result.derivative, fd);
        worst = worst.max(((result.derivative - fd) / fd).abs());
    }
    eprintln!("Maximum relative error for four axes vs eight full DC solves: {worst:.3e}");
    Ok(())
}

#[test]
fn invalid_axes_correlation_and_collapse_leave_dc_intact() -> Result<()> {
    let (mut c, out) = mos_pair([0.; 2], [10.; 2])?;
    let before = c.operating_point(None, None, &Backend::Sparse)?;
    let rd = axis(0, ParamScope::Instance, "rd", 0.1, 1.);
    let run = |axes: &[DcMismatchAxis], r: Option<&[Vec<f64>]>| {
        c.dc_mismatch(out, axes, r, &Backend::Sparse)
    };
    let collapsing = axis(0, ParamScope::Instance, "rd", 5., 1.);
    assert!(run(&[collapsing], None)
        .unwrap_err()
        .to_string()
        .contains("changes node collapse"));
    for bad in [
        axis(0, ParamScope::Instance, "rd", 0., 1.),
        axis(0, ParamScope::Instance, "rd", 0.1, -1.),
        axis(2, ParamScope::Instance, "rd", 0.1, 1.),
        axis(0, ParamScope::Instance, "unknown", 0.1, 1.),
        axis(0, ParamScope::Instance, "stateful_mode", 0.1, 1.),
    ] {
        assert!(run(&[bad], None).is_err());
    }
    let axes = [
        rd,
        axis(0, ParamScope::Model, "delvto", 1e-5, 0.01),
        axis(1, ParamScope::Model, "delvto", 1e-5, 0.01),
    ];
    for r in [
        vec![vec![1., 0.]],
        vec![vec![1., 0., 0.], vec![0.5, 1., 0.], vec![0., 0., 1.]],
        vec![vec![1., 0.9, 0.9], vec![0.9, 1., -0.9], vec![0.9, -0.9, 1.]],
    ] {
        assert!(run(&axes, Some(&r)).is_err());
    }
    let after = c.operating_point(None, None, &Backend::Sparse)?;
    assert_eq!(
        before.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        after.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
    Ok(())
}

fn primitive(name: &str) -> DcMismatchParameter {
    DcMismatchParameter::Primitive(name.into())
}

#[test]
fn primitive_branch_current_gradients_match_full_dc_solves() -> Result<()> {
    let build = |[r, is, vt, v, i]: [f64; 5]| -> Result<Circuit> {
        let deck = parse_spice_str(&format!(
            "diode bias\n.temp 55\nV1 rail 0 {v}\nR1 rail mid {r}\nD1 mid 0 {is} {vt}\nI1 mid 0 {i}\n.option reltol=1e-12 vntol=1e-13 abstol=1e-16"
        ), None)?;
        unsafe { deck.build_circuit() }
    };
    let nominal = [1400., 1e-13, 0.026, 0.77, 4e-5];
    let c = build(nominal)?;
    let branch = c.branch("v1").unwrap();
    let output = (branch, GROUND);
    let axes = ["R1", "d1.IS", "D1.Vt", "V1", "I1.DC"].map(|name| DcMismatchAxis {
        parameter: primitive(name),
        sigma: 1.,
    });
    let result = c.dc_mismatch(output, &axes, None, &Backend::Sparse)?;
    for (i, a) in result.axes.iter().enumerate() {
        let h = nominal[i].abs() * 1e-4;
        let solve = |delta| -> Result<f64> {
            let mut p = nominal;
            p[i] += delta;
            Ok(build(p)?.operating_point(None, None, &Backend::Sparse)?[branch.0])
        };
        assert_eq!(a.nominal, nominal[i]);
        close(a.derivative, (solve(h)? - solve(-h)?) / (2. * h));
    }
    Ok(())
}

#[test]
fn shared_draws_cancel_before_covariance_and_attribution() -> Result<()> {
    let deck = parse_spice_str(
        "divider\nV1 in 0 2\nRtop in mid 1024\nRbot mid 0 1024",
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    let output = (c.node("mid").unwrap(), GROUND);
    let parameters = ["rtop", "v1.dc", "rbot"].map(primitive);
    let small = 2f64.powi(-53);
    let draws = [
        vec![(0, 2048.), (2, 2048.)], // identical resistor shifts
        vec![(0, 2048.), (1, 2. * small), (2, 2048.)],
        vec![(2, -2048.)],
        vec![(2, 6144.)],
    ];
    let correlation = [
        vec![1., 0., 0., 0.],
        vec![0., 1., 0., 0.],
        vec![0., 0., 1., 0.75],
        vec![0., 0., 0.75, 1.],
    ];
    let result = c.dc_mismatch_projected(
        output,
        &parameters,
        &draws,
        Some(&correlation),
        &Backend::Sparse,
    )?;
    assert_eq!(result.output, 1.);
    assert_eq!(result.parameters.len(), 3);
    assert_eq!(result.factors.len(), 4);
    for ((factor, sensitivity), contribution) in result
        .factors
        .iter()
        .zip([0., small, -1., 3.])
        .zip([0., small * small, -1.25, 6.75])
    {
        assert_eq!(factor.sensitivity, sensitivity);
        assert_eq!(factor.contribution, contribution);
    }
    close(result.variance, 5.5);

    // Perfect correlation between two equal, opposite draw sensitivities.
    let singular = c.dc_mismatch_projected(
        output,
        &parameters,
        &[[(0, 2048.)], [(2, 2048.)]],
        Some(&[vec![1.; 2], vec![1.; 2]]),
        &Backend::Sparse,
    )?;
    assert_eq!(singular.variance, 0.);
    assert!(singular.factors.iter().all(|f| f.contribution == 0.));
    Ok(())
}

#[test]
fn osdi_and_primitive_share_a_draw() -> Result<()> {
    let lib = fixture::compile_mock("resistor");
    let deck = parse_spice_str(&format!(
        "mixed divider\npre_osdi {}\n.model rmod resistor r=1000\nVbias in 0 2\nRtop in mid 1000\nNbottom mid 0 rmod",
        lib.display()
    ), None)?;
    let c = unsafe { deck.build_circuit()? };
    let parameters = [
        primitive("rtop"),
        axis(0, ParamScope::Model, "r", 0.1, 1.).parameter.into(),
    ];
    let result = c.dc_mismatch_projected(
        (c.node("mid").unwrap(), GROUND),
        &parameters,
        &[vec![(0, 10.), (1, 10.)], vec![(1, 10.)]],
        None,
        &Backend::Sparse,
    )?;
    close(result.parameters[0].derivative, -0.0005);
    close(result.parameters[1].derivative, 0.0005);
    assert!(result.factors[0].sensitivity.abs() < 1e-13);
    close(result.variance, 0.005_f64.powi(2));
    Ok(())
}

#[test]
fn unsupported_ambiguous_and_invalid_projection_inputs_fail_closed() -> Result<()> {
    let deck = parse_spice_str(
        "invalid axes\nV1 a 0 PWL(0 1 1 2)\nR1 a 0 10\nC1 a 0 1p\n.model dm d(rs=0)\nD1 a 0 dm",
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    let output = (c.node("a").unwrap(), GROUND);
    for name in ["missing", "c1", "d1", "d1.rs", "d1.cjo", "v1.dc", "r1.foo"] {
        let err = c
            .dc_mismatch_projected(
                output,
                &[primitive(name)],
                &[[(0, 0.)]],
                None,
                &Backend::Sparse,
            )
            .unwrap_err();
        assert!(err.to_string().contains(name), "{err}");
    }
    let p = [primitive("r1")];
    for weight in [f64::NAN, f64::INFINITY] {
        assert!(c
            .dc_mismatch_projected(output, &p, &[[(0, weight)]], None, &Backend::Sparse)
            .is_err());
    }
    assert!(c
        .dc_mismatch_projected(output, &p, &[[(1, 0.)]], None, &Backend::Sparse)
        .is_err());
    assert!(c
        .dc_mismatch_projected(
            output,
            &p,
            &[[(0, 1.)], [(0, -1.)]],
            Some(&[vec![1.]]),
            &Backend::Sparse
        )
        .is_err());

    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    b.resistor(a, GROUND, 1.);
    for name in ["drive", "drive.dc"] {
        b.named_current(name, GROUND, a, Source::Dc(1.), Default::default())?;
    }
    let err = b
        .build()?
        .dc_mismatch_projected(
            (a, GROUND),
            &[primitive("DRIVE.DC")],
            &[[(0, 1.)]],
            None,
            &Backend::Sparse,
        )
        .unwrap_err();
    assert!(err.to_string().contains("ambiguous"), "{err}");
    Ok(())
}

#[test]
fn model_resistance_draws_use_card_ohms_and_active_switch_state() -> Result<()> {
    let diode = "I1 0 out 1m\nD1 out 0 dmod\n.model dmod D(IS=1e-14 RS=10)";
    let switch = |control| {
        format!(
            "Vctrl ctrl 0 {control}\nVin in 0 1\nS1 in out ctrl 0 swmod\n\
             Rload out 0 100\n.model swmod SW(RON=10 ROFF=1meg VT=1)"
        )
    };
    for (deck, name, resistance, expected) in [
        (diode.to_owned(), "d1.rs", 10., 1e-3),
        (switch(2), "s1.ron", 10., -100. / 110_f64.powi(2)),
        (switch(0), "s1.roff", 1e6, -100. / 1_000_100_f64.powi(2)),
    ] {
        let c = zams_solve::parse_netlist(&deck)?;
        let out = c.node("out").unwrap();
        let axes = [DcMismatchAxis {
            parameter: primitive(name),
            sigma: 1.,
        }];
        let run = |num_workers| {
            c.dc_mismatch(
                (out, GROUND),
                &axes,
                None,
                &Backend::Schur {
                    border: vec![out.0],
                    num_workers,
                },
            )
        };
        let result = run(1)?;
        assert_eq!(result.axes[0].nominal, resistance);
        close(result.axes[0].sensitivity, expected);
        close(result.variance.sqrt(), expected.abs());
        assert_eq!(bits(&result), bits(&run(20)?));
    }
    Ok(())
}
