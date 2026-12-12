//! Vetoes identify rejected KVL branches. Coupling through device or private
//! rows is visible in component membership even when there is no rejected KVL.
use zams_solve::{BoundaryVetoReason::*, *};

#[test]
fn observed_or_initialized_supply_keeps_both_loads_together() -> Result<()> {
    for ic in ["", ".ic V(rail)=1.25"] {
        let deck = parse_spice_str(
            &format!("observed rail\nVdd 0 rail -1.25\nR1 rail fast 1\nR2 rail slow 2\n{ic}\n.end"),
            None,
        )?;
        // Only built-in voltage source and resistors.
        let c = unsafe { deck.build_circuit()? };
        let rail = c.node("rail").unwrap();
        let branch = c.branch("vdd").unwrap();
        let fast = c.node("fast").unwrap();
        let slow = c.node("slow").unwrap();
        let cases = if ic.is_empty() {
            vec![(rail, Probed(rail)), (branch, Probed(branch))]
        } else {
            vec![(GROUND, InitialCondition(rail))]
        };
        for (probe, reason) in cases {
            let report = c.island_report(&[fast, slow, probe])?;
            assert_eq!(
                report.vetoes,
                [BoundaryVeto {
                    branch,
                    positive: GROUND,
                    negative: rail,
                    reasons: vec![reason],
                }]
            );
            assert!(report.topology.dc_boundaries.is_empty());
            let mut rows = vec![rail, branch, fast, slow];
            rows.sort();
            assert_eq!(report.topology.components, [rows]);
        }
    }
    Ok(())
}

#[test]
fn finite_supply_impedance_couples_loads_downstream_of_a_legal_cut() -> Result<()> {
    let c = parse_netlist("V1 src 0 1\nRsrc src rail 0.1\nR1 rail a 1\nR2 rail b 2")?;
    let (a, b) = (c.node("a").unwrap(), c.node("b").unwrap());
    let report = c.island_report(&[a, b])?;
    assert!(report.vetoes.is_empty());
    assert_eq!(
        report.topology.dc_boundaries,
        [DcBoundary {
            rail: c.node("src").unwrap(),
            branch: c.branch("v1").unwrap(),
            voltage: 1.
        }]
    );
    assert_eq!(
        report.topology.components,
        [vec![c.node("rail").unwrap(), a, b]]
    );
    Ok(())
}

#[test]
fn voltage_and_current_controls_keep_the_controlling_rows() -> Result<()> {
    for kind in ['E', 'F', 'G', 'H'] {
        let mut b = CircuitBuilder::new();
        let sense = b.node("sense");
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        let mut vetoes = Vec::new();
        let control = if matches!(kind, 'F' | 'H') {
            let branch = b.voltage(sense, GROUND, Source::Dc(1.));
            vetoes.push((branch, BranchUsedByOtherElement));
            branch
        } else {
            b.resistor(sense, GROUND, 2.);
            sense
        };
        if matches!(kind, 'E' | 'H') {
            vetoes.push((
                b.vcvs(out, GROUND, control, GROUND, 3.),
                ControlledVoltageLaw,
            ));
        } else {
            b.vccs(out, GROUND, control, GROUND, 3.);
        }
        let c = b.build()?;
        let report = c.island_report(&[])?;
        for (v, (branch, reason)) in report.vetoes.iter().zip(&vetoes) {
            assert_eq!(v.branch, *branch, "{kind}");
            assert_eq!(v.reasons, [*reason], "{kind}");
        }
        assert_eq!(report.vetoes.len(), vetoes.len());
        assert!(report.topology.dc_boundaries.is_empty());
        assert_eq!(
            report.topology.components,
            [(0..c.initial().len()).map(Node).collect::<Vec<_>>()],
            "{kind}"
        );
    }
    Ok(())
}

// Solver-facing stamps for two CLI device laws. K contributes mutual flux on
// two branch rows. The behavioral current I(out,0)=V(sense)^2 has zero
// small-signal transconductance at the initial bias but still reads sense.
enum CouplingLaw {
    Mutual([Node; 2]),
    Square([Node; 3]),
}

impl DeviceEval for CouplingLaw {
    fn nodes(&self) -> &[Node] {
        match self {
            Self::Mutual(rows) => rows,
            Self::Square(rows) => rows,
        }
    }

    fn has_nonlinear_charge(&self) -> bool {
        matches!(self, Self::Mutual(_))
    }

    fn has_nonlinear_resist(&self) -> bool {
        matches!(self, Self::Square(_))
    }

    fn charge_conserving_terminals(&self) -> bool {
        matches!(self, Self::Square(_))
    }

    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.clear(self.nodes().len());
        match self {
            Self::Mutual(_) => {
                s.q.copy_from_slice(&[-0.5 * p.x[1], -0.5 * p.x[0]]);
                s.jq[1] = -0.5;
                s.jq[2] = -0.5;
            }
            Self::Square(_) => {
                s.f[0] = p.x[2].powi(2);
                s.f[1] = -s.f[0];
                s.jf[2] = 2. * p.x[2];
                s.jf[5] = -s.jf[2];
            }
        }
        EvalFlags::default()
    }
}

#[test]
fn coupled_inductor_branch_currents_and_behavioral_references_join_components() -> Result<()> {
    for mutual in [false, true] {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        let b_out = b.node("b");
        b.resistor(a, GROUND, 1.);
        b.resistor(b_out, GROUND, 1.);
        let law = if mutual {
            CouplingLaw::Mutual([b.inductor(a, GROUND, 1.), b.inductor(b_out, GROUND, 1.)])
        } else {
            CouplingLaw::Square([a, GROUND, b_out])
        };
        b.device(Box::new(law));
        let c = b.build()?;
        let report = c.island_report(&[a, b_out])?;
        assert!(report.topology.dc_boundaries.is_empty());
        assert_eq!(
            report.topology.components,
            [(0..c.initial().len()).map(Node).collect::<Vec<_>>()]
        );
    }
    Ok(())
}

#[test]
fn differential_observer_joins_its_private_reference_and_preserves_unrelated_rows() -> Result<()> {
    for differential in [false, true] {
        let mut b = CircuitBuilder::new();
        let pad = b.node("pad");
        let reference = b.private_node();
        let slow = b.node("slow");
        let spare = b.private_node();
        b.resistor(pad, GROUND, 10.);
        b.resistor(reference, slow, 10.);
        let port = b.norton_port(pad, None, 1e-6, 0.)?;
        if differential {
            b.set_norton_observer(port, reference, vec![0.5], NortonDirection::Both, None)?;
        }
        let report = b.build()?.island_report(&[pad, slow])?;
        let groups = if differential {
            vec![vec![pad, reference, slow], vec![spare]]
        } else {
            vec![vec![pad], vec![reference, slow], vec![spare]]
        };
        assert_eq!(report.topology.components, groups);
        assert!(report.vetoes.is_empty());
    }
    Ok(())
}
