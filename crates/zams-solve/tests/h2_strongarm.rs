//! Re-solve the same nonlinear strobe boundary after each physical W/L change.
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
use zams_solve::{
    adjoint::{AdjointTape, ParamSpec},
    dbeta::{MosSizing, ParameterMap, Surface},
    *,
};

const DEVICES: [&str; 10] = [
    "ninp", "ninn", "nln1", "nln2", "nlp1", "nlp2", "npc1", "npc2", "npc3", "npc4",
];
const STOP: f64 = 420e-12;

#[test]
#[ignore = "requires third_party/osdi with the archived KT5 StrongARM deck and native PSP103 model"]
fn twenty_sizing_derivatives_against_two_percent_fd() -> Result<()> {
    let path = osdi_dir::osdi_dir().join("oracle/kt5/kt5_comp_sensitivity.sp");
    let text = std::fs::read_to_string(&path).unwrap();
    let input_card = text.lines().find(|s| s.starts_with("Ninp ")).unwrap();
    let template = parse_spice_str(&text, path.parent())?;
    let instances: Vec<_> = template
        .elements()
        .iter()
        .filter(|e| e.kind == 'n')
        .collect();
    let ids: Vec<_> = DEVICES
        .iter()
        .map(|name| {
            instances
                .iter()
                .position(|e| e.name.ends_with(&format!(".{name}")))
                .unwrap()
        })
        .collect();
    let mut design = vec![];
    for &i in &ids {
        for key in ["w", "l"] {
            design.push(
                instances[i].args[1..]
                    .as_chunks::<2>()
                    .0
                    .iter()
                    .find(|[k, _]| k == key)
                    .unwrap()[1]
                    .parse::<f64>()
                    .unwrap(),
            );
        }
    }
    // One input-pair threshold mismatch coordinate, with Pelgrom area scaling.
    let sigma = |d: &[f64]| 2e-4 * (design[0] * design[1] / (d[0] * d[1])).sqrt();
    let geometry = |d: &[f64], k: usize| MosSizing {
        width: d[2 * k],
        length: d[2 * k + 1],
        fingers: 1,
        diffusion_depth: 0.34e-6,
    };
    let simulator = |d: &[f64], z: f64| -> Result<Simulator> {
        let card = input_card.replace("delvto=0", &format!("delvto={:.17e}", z * sigma(d)));
        let mut deck = parse_spice_str(&text.replace(input_card, &card), path.parent())?;
        for (k, &id) in ids.iter().enumerate() {
            deck.set_mos_sizing(&instances[id].name, geometry(d, k))?;
        }
        Simulator::new(
            unsafe { deck.build_circuit()? },
            Config {
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: 5e-12,
                max_step: 5e-12,
                ..Config::default()
            },
            vec![],
            true,
        )
    };
    // Positive margin corresponds to the nominal polarity of this differential.
    let pair = |s: &Simulator| {
        [
            s.circuit.node("xcmp.qp").unwrap(),
            s.circuit.node("xcmp.qn").unwrap(),
        ]
    };
    let margin = |d: &[f64], z: f64| -> Result<f64> {
        let mut sim = simulator(d, z)?;
        sim.advance(STOP)?;
        let [p, n] = pair(&sim);
        Ok(sim.voltage(p) - sim.voltage(n))
    };
    // Scalar secant solve, independent of the adjoint. Keep the signed boundary
    // coordinate even if a 2% perturbation puts the nominal point across it.
    let solve = |d: &[f64]| -> Result<f64> {
        let mut a = 0.;
        let mut b = 1.;
        let mut fa = margin(d, a)?;
        for _ in 0..16 {
            let fb = margin(d, b)?;
            if fb.abs() < 2e-13 {
                return Ok(b);
            }
            let c = b - fb * (b - a) / (fb - fa);
            (a, b, fa) = (b, c, fb);
        }
        panic!("StrongARM threshold root did not converge");
    };
    let z = solve(&design)?;
    let mut sim = simulator(&design, z)?;
    let [p, n] = pair(&sim);
    let mut objective = vec![0.; sim.x.len()];
    objective[p.0] = 1.;
    objective[n.0] = -1.;
    let tape = AdjointTape::record(&mut sim, STOP)?;
    let mut params = vec![];
    for (k, &instance) in ids.iter().enumerate() {
        for (name, value, dw, dl) in geometry(&design, k).parameters()? {
            if dw == 0. && dl == 0. {
                continue;
            }
            params.push(ParameterMap {
                probe: ParamSpec {
                    instance,
                    name: name.into(),
                    step: 1e-5 * value,
                },
                mismatch: vec![],
                design: vec![(2 * k, dw), (2 * k + 1, dl)],
            });
        }
    }
    let s = sigma(&design);
    params.push(ParameterMap {
        probe: ParamSpec {
            instance: ids[0],
            name: "delvto".into(),
            step: 1e-7,
        },
        mismatch: vec![(0, s)],
        design: vec![(0, -0.5 * z * s / design[0]), (1, -0.5 * z * s / design[1])],
    });
    let surface = Surface::from_adjoint(&tape, &objective, &[z], design.len(), &params, 1)?;
    let sign = -(margin(&design, z + 0.01)? - margin(&design, z - 0.01)?).signum();
    let mut within = 0;
    for (j, x) in design.iter().enumerate() {
        let h = 0.02 * x;
        let mut varied = design.clone();
        varied[j] = x + h;
        let plus = solve(&varied)?;
        varied[j] = x - h;
        let fd = sign * (plus - solve(&varied)?) / (2. * h);
        let relative = ((surface.gradient()[j] - fd) / fd).abs();
        eprintln!(
            "{} {}: adj={:e} fd={fd:e} rel={relative:e}",
            DEVICES[j / 2],
            ["W", "L"][j % 2],
            surface.gradient()[j]
        );
        within += usize::from(relative <= 0.05);
    }
    assert!(within >= 18, "{within}/20 within 5%");
    Ok(())
}
