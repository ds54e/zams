#[allow(unused_imports)]
use crate::osdi_dir;

use std::path::Path;
use zams_solve::{
    adjoint::{AdjointTape, ParamSpec},
    *,
};

#[test]
fn tral_is_rejected_before_recording() {
    let mut b = CircuitBuilder::new();
    let n = b.node("n");
    b.resistor(n, GROUND, 1000.);
    b.current(GROUND, n, Source::Pwl(vec![(0., 0.), (1e-9, 1e-3)]));
    let circuit = b.build().unwrap();
    // Without OSDI devices, requesting TRAL leaves every tape sample unchanged.
    let record = |tral| {
        let cfg = Config {
            tral,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.clone(), cfg, vec![], true).unwrap();
        let tape = AdjointTape::record(&mut sim, 1e-9).unwrap();
        assert_eq!(sim.time, 1e-9);
        tape.samples()
            .map(|(t, x)| (t.to_bits(), x[n.0].to_bits()))
            .collect::<Vec<_>>()
    };
    assert_eq!(record(Some(TralConfig::default())), record(None));
}

fn simulate(path: &Path, text: &str, workers: usize) -> Simulator {
    let d = parse_spice_str(text, path.parent()).unwrap();
    let cfg = Config {
        method: Method::BackwardEuler,
        adaptive: false,
        initial_step: 2e-12,
        max_step: 2e-12,
        osdi_workers: workers,
        ..Config::default()
    };
    Simulator::new(unsafe { d.build_circuit() }.unwrap(), cfg, vec![], true).unwrap()
}

#[test]
#[ignore = "requires the archived PSP103 OSDI library and StrongARM deck"]
fn strongarm_random_twenty() {
    let path = osdi_dir::osdi_dir().join("oracle/kt5/kt5_comp_sensitivity.sp");
    let text = std::fs::read_to_string(&path).unwrap();
    let deck = parse_spice_str(&text, path.parent()).unwrap();
    let instances: Vec<_> = deck.elements().iter().filter(|e| e.kind == 'n').collect();
    // Sample four distinct devices per parameter from the comparator core.
    // These eleven primitives have unique cards in the source subcircuit.
    let cards: Vec<_> = text
        .lines()
        .filter(|s| {
            ["Ntail ", "Ninp ", "Ninn ", "Nln", "Nlp", "Npc"]
                .iter()
                .any(|prefix| s.starts_with(prefix))
        })
        .collect();
    assert_eq!(cards.len(), 11);
    let mut seed = 0x918f_34c7_u32;
    let mut specs = vec![];
    let mut perturbations = vec![];
    for (param, step) in [
        ("delvto", 1e-6),
        ("factuo", 1e-5),
        ("l", 1e-12),
        ("w", 5e-12),
        ("dta", 1e-3),
    ] {
        let mut choices = cards.clone();
        for _ in 0..4 {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            let card = choices.swap_remove(seed as usize % choices.len());
            let dev = card.split_whitespace().next().unwrap().to_lowercase();
            let instance = instances
                .iter()
                .position(|e| e.name.ends_with(&dev))
                .unwrap();
            let field = card
                .split_whitespace()
                .find(|s| s.split_once('=').is_some_and(|(k, _)| k == param))
                .unwrap();
            let nominal: f64 = field.split_once('=').unwrap().1.parse().unwrap();
            specs.push(ParamSpec {
                instance,
                name: param.into(),
                step,
            });
            perturbations.push((card, field, nominal));
        }
    }

    let stop = 930e-12;
    let mut bits = vec![];
    for workers in [1, 8, 20] {
        let mut sim = simulate(&path, &text, workers);
        let mut objective = vec![0.; sim.x.len()];
        objective[sim.circuit.node("outp").unwrap().0] = 1.;
        objective[sim.circuit.node("outn").unwrap().0] = -1.;
        let tape = AdjointTape::record(&mut sim, stop).unwrap();
        let calls = sim.circuit.sparse_calls();
        let gradient = tape.param_gradient(&objective, &specs, workers).unwrap();
        assert_eq!(calls, sim.circuit.sparse_calls());
        let run: Vec<_> = gradient.iter().map(|g| g.to_bits()).collect();
        if workers == 1 {
            bits = run;
        } else {
            assert_eq!(run, bits, "{workers} workers");
        }
    }

    let mut worst = 0.0_f64;
    for ((spec, (card, field, nominal)), bits) in specs.iter().zip(perturbations).zip(bits) {
        let margin = |value: f64| {
            let change = card.replace(field, &format!("{}={value:.17e}", spec.name));
            let mut sim = simulate(&path, &text.replace(card, &change), 1);
            sim.advance(stop).unwrap();
            sim.voltage(sim.circuit.node("outp").unwrap())
                - sim.voltage(sim.circuit.node("outn").unwrap())
        };
        let h = 2. * spec.step;
        let fd = (margin(nominal + h) - margin(nominal - h)) / (2. * h);
        let adj = f64::from_bits(bits);
        let err = ((adj - fd) / fd).abs();
        println!(
            "{} {} adj={adj:e} fd={fd:e} err={err:e}",
            card.split_whitespace().next().unwrap(),
            spec.name
        );
        assert!(err <= 1e-4);
        worst = worst.max(err);
    }
    println!("20 PSP103 parameters, maximum relative error {worst:e}");
}
