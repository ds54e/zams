use super::*;
use crate::{
    linear::{parallel, Backend},
    parse_netlist,
    pex_adjoint::{PexElement, RcValue::*},
    stb_adjoint::LoopGain::{Middlebrook, Tian},
};
use std::f64::consts::TAU;

const PROBE: Probe = Probe {
    p: Node(0),
    n: Node(1),
    branch: Node(2),
};

fn edge(name: &str, p: Node, n: Node, value: RcValue) -> WireEdge {
    WireEdge {
        element: PexElement {
            name: name.into(),
            terminals: (p, n),
            value,
        },
        xy: None,
    }
}

fn two_port(y: [f64; 4]) -> Matrix {
    let mut g = Matrix::new(3);
    for (k, v) in y.into_iter().enumerate() {
        g.add(k / 2, k % 2, v);
    }
    for (i, sign) in [(0, 1.), (1, -1.)] {
        g.add(2, i, sign);
        g.add(i, 2, sign);
    }
    g
}

fn check_fd(label: &str, actual: Z, plus: Z, minus: Z, step: f64) -> f64 {
    let fd = (plus - minus) * (0.5 / step);
    let relative = (actual - fd).abs() / fd.abs();
    assert!(
        relative < 1e-6,
        "{label} {relative:e}, adjoint {actual:?}, FD {fd:?}"
    );
    relative
}

#[test]
fn double_injection_g1_and_full_charge_central_fd() -> Result<()> {
    // The asymmetric intrinsic charge at (1,0) has no matching G entry.
    // There are no tagged capacitors from which to infer the slope.
    let (g1, omega) = (1.5e-3, 2.4e6);
    let g = two_port([g1, 6e-3, 0., 2e-3]);
    let mut c = Matrix::new(3);
    for (k, cap) in [190e-12, -60e-12, -30e-12, 210e-12].into_iter().enumerate() {
        c.add(k / 2, k % 2, cap);
    }
    let r = g1.recip();
    let wires = WireEdges::new(vec![edge("R1", GROUND, PROBE.p, Ohms(r))])?;
    let point = tian_solve(&g, &c, omega, PROBE, Middlebrook, &wires)?;
    // Independent open-port admittances, with neither LU nor probe reduction.
    let ratio = |g1, w: f64| {
        let y11 = Z::new(g1, w * 190e-12);
        let y12 = Z::new(6e-3, -w * 60e-12);
        let y21 = Z::new(0., -w * 30e-12);
        let y22 = Z::new(2e-3, w * 210e-12);
        let tv = (y12 + y22) / (y11 + y21);
        let ti = (y11 + y12) / (y21 + y22);
        (tv * ti - ONE) / (tv + ti + ONE * 2.)
    };
    assert!((point.return_ratio - ratio(g1, omega)).abs() < 1e-13);
    let dg = g1 * 1e-5;
    let dw = omega * 1e-5;
    let g_err = check_fd(
        "G1",
        point.derivatives[0] * (-r * r),
        ratio(g1 + dg, omega),
        ratio(g1 - dg, omega),
        dg,
    );
    let w_err = check_fd(
        "omega",
        point.d_t_d_omega,
        ratio(g1, omega + dw),
        ratio(g1, omega - dw),
        dw,
    );
    println!("double injection FD relative errors G1 {g_err:e}, full C omega {w_err:e}");
    Ok(())
}

#[test]
fn finite_gain_survives_zero_intermediate_denominators() -> Result<()> {
    for y in [[0., 3., 0., 2.], [2., 3., 0., 0.]] {
        let point = tian_solve(
            &two_port(y),
            &Matrix::new(3),
            0.,
            PROBE,
            Middlebrook,
            &WireEdges::default(),
        )?;
        assert!((point.return_ratio - Z::new(1.5, 0.)).abs() < 1e-14);
        assert_eq!(point.d_t_d_omega, ZERO);
    }
    Ok(())
}

#[test]
fn dc_has_a_charge_slope_but_zero_capacitor_partial() -> Result<()> {
    // Both conventions reduce to 6 / (3 + jω·0.75) for this unilateral port.
    let g = two_port([1., 6., 0., 2.]);
    let mut c = Matrix::new(3);
    c.add(0, 0, 0.25);
    c.add(1, 1, 0.5);
    let wires = WireEdges::new(vec![edge("C1", PROBE.p, GROUND, Farads(0.25))])?;
    for mode in [Middlebrook, Tian] {
        let point = tian_solve(&g, &c, 0., PROBE, mode, &wires)?;
        assert!((point.return_ratio - Z::new(2., 0.)).abs() < 1e-14);
        assert!((point.d_t_d_omega - Z::new(0., -0.5)).abs() < 1e-14);
        assert_eq!(point.derivatives, [ZERO]);
    }
    Ok(())
}

const CARDS: [f64; 4] = [2e3, 250., 60e-12, 120e-12];

fn amplifier([rout, rtap, cff, cl]: [f64; 4]) -> Result<Circuit> {
    parse_netlist(&format!(
        "Vloop p n 0
Gm p 0 x 0 4m
Rin n 0 8k
Rgate x 0 3k
Cin n 0 50p
Rout p 0 {rout:e}
Rtap n x {rtap:e}
Cff p x {cff:e}
Cl p 0 {cl:e}"
    ))
}

#[test]
fn both_gains_and_wire_adjoints_match_rebuilt_stb_decks() -> Result<()> {
    let circuit = amplifier(CARDS)?;
    let probe = Probe::from_circuit(&circuit, "Vloop")?;
    let (g, c) = circuit.ac_jacobians(0., &circuit.initial())?;
    let x = circuit.node("x").unwrap();
    let wires = WireEdges::new(vec![
        edge("Rout", probe.p, GROUND, Ohms(CARDS[0])),
        edge("Rtap", probe.n, x, Ohms(CARDS[1])),
        edge("Cff", probe.p, x, Farads(CARDS[2])),
        edge("Cl", GROUND, probe.p, Farads(CARDS[3])),
    ])?;
    for mode in [Middlebrook, Tian] {
        let sweep = match mode {
            Middlebrook => Circuit::directed_stb_sweep_with_workers,
            Tian => Circuit::stb_sweep_with_workers,
        };
        let reference = |cards, omega| -> Result<Z> {
            Ok(sweep(
                &amplifier(cards)?,
                &[omega / TAU],
                "Vloop",
                1,
                &Backend::Sparse,
            )?[0]
                .return_ratio)
        };
        let mut worst = [0_f64; 3];
        for omega in [1.2e6, 8e6, 2.5e7] {
            let point = tian_solve(&g, &c, omega, probe, mode, &wires)?;
            assert!((point.return_ratio - reference(CARDS, omega)?).abs() < 1e-12);
            let dw = omega * 1e-5;
            worst[0] = worst[0].max(check_fd(
                "omega",
                point.d_t_d_omega,
                reference(CARDS, omega + dw)?,
                reference(CARDS, omega - dw)?,
                dw,
            ));
            assert_eq!(point.derivatives.len(), CARDS.len());
            for (wire, dt) in wires.iter().zip(point.derivatives) {
                let name = &wire.element.name;
                let k = ["Rout", "Rtap", "Cff", "Cl"]
                    .iter()
                    .position(|&s| s == name)
                    .unwrap();
                let step = CARDS[k] * 1e-5;
                let perturb = |delta| {
                    let mut cards = CARDS;
                    cards[k] += delta;
                    reference(cards, omega)
                };
                let index = if k < 2 { 1 } else { 2 };
                worst[index] =
                    worst[index].max(check_fd(name, dt, perturb(step)?, perturb(-step)?, step));
            }
        }
        println!("{mode:?} worst FD relative errors [omega, R, C] {worst:?}");
    }
    Ok(())
}

#[test]
fn canonical_parallel_edges_keep_provenance_and_bits_at_one_and_four_threads() -> Result<()> {
    let (p, n) = (PROBE.p, PROBE.n);
    let mut edges = vec![
        edge("R2", GROUND, n, Ohms(1e3)),
        edge("C3", n, p, Farads(20e-12)),
        edge("R1", p, GROUND, Ohms(4e3)),
        edge("C1", p, n, Farads(50e-12)),
        edge("C2", GROUND, p, Farads(110e-12)),
    ];
    edges[1].xy = Some([5.5, -2.25]);
    let sweep = |workers| -> Result<Vec<Vec<u64>>> {
        let mut results = vec![vec![]; 16];
        parallel(&mut results, workers, 1, |k, bits| {
            let mut input = edges.clone();
            input.rotate_left((k + workers) % edges.len());
            if workers > 1 {
                input.reverse();
                for e in &mut input {
                    let (a, b) = e.element.terminals;
                    e.element.terminals = (b, a);
                }
            }
            let wires = WireEdges::new(input)?;
            let names: Vec<_> = wires.iter().map(|e| e.element.name.as_str()).collect();
            assert_eq!(names, ["C1", "C3", "C2", "R1", "R2"]);
            assert_eq!(wires.iter().nth(1).unwrap().xy, Some([5.5, -2.25]));
            let mut g = two_port([0., 4e-3, 0., 0.]);
            let mut c = Matrix::new(3);
            wires.stamp(&mut g, &mut c)?;
            assert_eq!(g.get(0, 0), 1. / 4e3);
            assert_eq!(c.get(1, 0), -50e-12 - 20e-12);
            let point = tian_solve(&g, &c, k as f64 * 1e6, PROBE, Tian, &wires)?;
            assert_eq!(point.derivatives[0], point.derivatives[1]);
            for z in [point.return_ratio, point.d_t_d_omega]
                .into_iter()
                .chain(point.derivatives)
            {
                bits.extend([z.re.to_bits(), z.im.to_bits()]);
            }
            Ok(())
        })?;
        Ok(results)
    };
    assert_eq!(sweep(1)?, sweep(4)?);
    Ok(())
}

#[test]
fn reject_bad_wire_values_sites_and_nodes_before_stamping() -> Result<()> {
    let wire = |n, value| edge("R1", PROBE.p, n, value);
    for value in [Ohms(0.), Ohms(-2.), Farads(f64::NAN), Farads(f64::INFINITY)] {
        assert!(WireEdges::new(vec![wire(GROUND, value)]).is_err());
    }
    let mut bad = wire(GROUND, Ohms(1.));
    bad.xy = Some([f64::NAN, 1.]);
    assert!(WireEdges::new(vec![bad]).is_err());
    assert!(WireEdges::new(vec![wire(PROBE.p, Ohms(1.))]).is_err());
    let duplicate = edge("r1", PROBE.n, GROUND, Ohms(2.));
    assert!(WireEdges::new(vec![wire(GROUND, Ohms(1.)), duplicate]).is_err());
    // The bad edge sorts after the good one. Validation must precede all writes.
    let wires = WireEdges::new(vec![
        wire(GROUND, Ohms(1.)),
        edge("C1", PROBE.n, Node(3), Farads(1.)),
    ])?;
    let mut g = Matrix::new(3);
    assert!(wires.stamp(&mut g, &mut Matrix::new(3)).is_err());
    assert_eq!(g.nnz(), 0);
    Ok(())
}

#[test]
fn reject_singular_probes_and_bad_matrices() -> Result<()> {
    let check = |g: &Matrix, c: &Matrix, omega, mode| {
        tian_solve(g, c, omega, PROBE, mode, &WireEdges::default())
    };
    let mut c = Matrix::new(3);
    let g = two_port([1., 3., 0., 2.]);
    assert!(check(&g, &c, f64::NAN, Tian).is_err());
    assert!(check(&g, &Matrix::new(2), 1., Tian).is_err());
    assert!(check(&two_port([0.; 4]), &c, 1., Tian).is_err());
    assert!(check(&two_port([1., 3., -1., 1.]), &c, 1., Middlebrook).is_err());
    assert!(check(&two_port([1., 3., 1., -1.]), &c, 1., Tian).is_err());
    c.add(1, 2, 1.);
    assert!(check(&g, &c, 0., Middlebrook).is_err());
    Ok(())
}
