//! Run with `cargo test --offline -p zams-solve --test stateful_pdk -- --nocapture`.
//! The external OSDI bundle is selected by ZAMS_OSDI_DIR. Additional flat
//! transient decks can be listed in ZAMS_PARETO_DECKS (OS path list). Each
//! must drive node out and supply a sibling .tsv with (seconds, volts) samples.
#[path = "../support/archived_deck.rs"]
mod archived_deck;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

use std::ffi::OsString;
use std::path::Path;
use zams_solve::*;

fn have_bundle() -> bool {
    let installed = osdi_dir::osdi_dir().is_dir();
    if !installed {
        assert!(
            osdi_dir::configured_dir().is_none(),
            "configured OSDI directory is missing"
        );
        eprintln!("Skipping archived devices (set ZAMS_OSDI_DIR)");
    }
    installed
}

fn archived(name: &str, corner: &str) -> SpiceDeck {
    let path = osdi_dir::osdi_dir().join(format!("oracle/decks/{name}.sp"));
    let src =
        archived_deck::read_deck(&path).replace("_flat_tt.mod", &format!("_flat_{corner}.mod"));
    parse_spice_str(&src, path.parent()).unwrap()
}

fn inverter(corner: &str, temp: i32, points: u8) -> SpiceDeck {
    let mut deck = archived("psp103_inv_tran", corner);
    deck.libraries = vec![osdi_dir::osdi_dir().join("osdi/psp103_nqs.osdi")];
    for model in deck.models.values_mut() {
        assert_eq!(model.model_type, "psp103va");
        model.model_type = "pspnqs103va".into();
        model.numeric.push(("swnqs".into(), f64::from(points)));
    }
    deck.options.insert("temp".into(), temp.to_string());
    deck
}

fn diode(sky130: bool) -> SpiceDeck {
    let mut deck = archived("diode_lim_tran", "tt");
    deck.options
        .insert("temp".into(), if sky130 { "30" } else { "-40" }.into());
    if sky130 {
        // Unit area, nominal bottom junction of SKY130 pw2nd_05v5. The VA
        // fixture implements the area current and smoothed depletion charge.
        let card = deck.models.get_mut("diode_lim_m").unwrap();
        for (key, value) in [
            ("is", 2.75e-15),
            ("n", 1.2928),
            ("cj0", 1.3459e-15),
            ("vj", 0.729),
            ("m", 0.44),
            ("tt", 0.),
        ] {
            card.numeric.iter_mut().find(|(k, _)| k == key).unwrap().1 = value;
        }
    }
    deck
}

fn simulator(deck: &SpiceDeck, config: Config) -> Simulator {
    Simulator::new(
        unsafe { deck.build_circuit() }.unwrap(),
        config,
        vec![],
        true,
    )
    .unwrap()
}

#[test]
fn rejected_trials_and_checkpoint_replay_preserve_device_history() {
    if !have_bundle() {
        return;
    }
    let deck = inverter("tt", 27, 1);
    let mut b = unsafe { deck.circuit_builder() }.unwrap();
    let diode = diode(true);
    unsafe { b.load_osdi_library(&diode.libraries[0]) }.unwrap();
    let anode = b.node("a");
    let drive = b.node("in");
    b.resistor(drive, anode, 1000.);
    b.capacitor(anode, GROUND, 200e-15);
    let card = &diode.models["diode_lim_m"];
    b.add_osdi_instance(
        &card.model_type,
        &card.numeric,
        &card.strings,
        &[],
        &[anode, GROUND],
        27.,
    )
    .unwrap();
    let config = Config {
        max_step: 80e-12,
        initial_step: 80e-12,
        rtol: 1e-5,
        method: Method::TrBdf2,
        ..deck.transient_config().unwrap()
    };
    let mut sim = Simulator::new(b.build().unwrap(), config, vec![], true).unwrap();
    let spline = sim.circuit.osdi_node(1, "implicit_equation_0").unwrap();
    let state = |s: &Simulator| {
        // NQS integrates charge on an MNA row. pnjlim registers one OSDI state.
        let limiter = s.accepted_osdi_states(2).unwrap();
        assert_eq!(limiter.len(), 1);
        let values = [s.accepted_charge()[spline.0], limiter[0]];
        assert!(values.iter().all(|v| v.is_finite()));
        values.map(f64::to_bits)
    };
    sim.advance(110e-12).unwrap();
    let prior_rejections = sim.stats.lte_rejected;
    let mark = sim.snapshot().unwrap();
    let before = state(&sim);
    let trace = |s: &mut Simulator| {
        s.advance(300e-12).unwrap();
        let after = state(s);
        assert_ne!(before[0], after[0]);
        assert_ne!(before[1], after[1]);
        assert!(s.stats.lte_rejected > prior_rejections);
        (
            s.trajectory_hash,
            s.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            after,
            s.stats.accepted,
            s.stats.lte_rejected,
        )
    };
    let expected = trace(&mut sim);
    sim.restore(&mark).unwrap();
    assert_eq!(state(&sim), before);
    assert_eq!(trace(&mut sim), expected);
}

struct Case {
    name: String,
    deck: SpiceDeck,
    node: String,
    reference: Vec<(f64, f64)>,
}

impl Case {
    fn new(name: &str, deck: SpiceDeck, node: &str, tsv: &str) -> Self {
        let reference: Vec<_> = tsv
            .lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
            .map(|line| {
                let mut fields = line.split_whitespace();
                let t: f64 = fields.next().unwrap().parse().unwrap();
                let v: f64 = fields.next().unwrap().parse().unwrap();
                assert!(fields.next().is_none() && t.is_finite() && v.is_finite());
                (t, v)
            })
            .collect();
        assert!(
            reference.len() >= 2
                && reference[0].0 == 0.
                && reference.windows(2).all(|p| p[0].0 < p[1].0)
        );
        Self {
            name: name.into(),
            deck,
            node: node.into(),
            reference,
        }
    }

    fn score(&self, method: Method, step_scale: f64) -> Score {
        let mut cfg = self.deck.transient_config().unwrap();
        cfg.method = method;
        cfg.max_step *= step_scale;

        let mut sim = simulator(&self.deck, cfg);
        let node = sim.circuit.node(&self.node).unwrap();
        let work_at_dc = sim.tral_stats().active_evals;
        let mut error = (sim.voltage(node) - self.reference[0].1).abs();
        assert!(error.is_finite());
        let stop = self.reference.last().unwrap().0;
        let mut i = 1;
        while sim.time < stop {
            let (step, _) = sim
                .step(stop)
                .unwrap_or_else(|e| panic!("{} {method:?} at {} s: {e}", self.name, sim.time));
            while let Some(&(time, expected)) = self.reference.get(i).filter(|s| s.0 <= step.end) {
                let v = step.node_at(node, (time - step.start) / (step.end - step.start));
                assert!(v.is_finite());
                error = error.max((v - expected).abs());
                i += 1;
            }
        }
        assert_eq!(i, self.reference.len());
        let work = sim.tral_stats().active_evals - work_at_dc;
        assert!(work > 0);
        Score { error, work }
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct Score {
    error: f64,
    work: u64,
}
impl Score {
    fn dominates(self, other: Score) -> bool {
        self.error <= other.error
            && self.work <= other.work
            && (self.error < other.error || self.work < other.work)
    }
}

fn extra_deck(path: &Path) -> Case {
    let deck = parse_spice_file(path).unwrap();
    let reference = std::fs::read_to_string(path.with_extension("tsv")).unwrap();
    Case::new(path.to_str().unwrap(), deck, "out", &reference)
}

fn pareto_decks(mut read: impl FnMut(&str) -> Option<OsString>) -> Option<OsString> {
    read("ZAMS_PARETO_DECKS").filter(|value| !value.is_empty())
}

#[test]
fn pareto_decks_prefers_current_name_and_falls_back_to_legacy() {
    for (current, legacy, expected) in [
        (Some("new"), Some("old"), Some("new")),
        (Some("new"), None, Some("new")),
        (None, Some("old"), None),
        (Some(""), Some("old"), None),
        (None, None, None),
    ] {
        let paths = pareto_decks(|key| match key {
            "ZAMS_PARETO_DECKS" => current.map(Into::into),
            "XEZIM_AMS_PARETO_DECKS" => legacy.map(Into::into),
            _ => panic!("unexpected variable {key}"),
        });
        assert_eq!(paths, expected.map(Into::into));
    }
}

#[test]
fn pareto_step_and_method_sweep() {
    let mut training = Vec::new();
    let mut validation = Vec::new();
    if have_bundle() {
        training.extend([
            Case::new(
                "NQS TT 27C",
                inverter("tt", 27, 1),
                "out",
                include_str!("../support/stateful_pdk/nqs_tt.tsv"),
            ),
            Case::new(
                "SKY130 area diode 30C",
                diode(true),
                "a",
                include_str!("../support/stateful_pdk/sky130_diode.tsv"),
            ),
        ]);
        validation.extend([
            Case::new(
                "NQS FF 125C",
                inverter("ff", 125, 3),
                "out",
                include_str!("../support/stateful_pdk/nqs_ff.tsv"),
            ),
            Case::new(
                "limiter -40C",
                diode(false),
                "a",
                include_str!("../support/stateful_pdk/diode_cold.tsv"),
            ),
        ]);
    }
    if let Some(paths) = pareto_decks(|key| std::env::var_os(key)) {
        training.extend(std::env::split_paths(&paths).map(|p| extra_deck(&p)));
    }
    if training.is_empty() {
        return;
    }
    let mut scores = Vec::new();
    for method in [Method::SpiceTrap, Method::TrBdf2] {
        for scale in [0.25, 0.5, 1.] {
            let mut total = Score::default();
            for case in &training {
                let s = case.score(method, scale);
                total.error = total.error.max(s.error);
                total.work += s.work;
            }
            scores.push((method, scale, total));
        }
    }
    let front: Vec<_> = scores
        .iter()
        .filter(|(_, _, s)| !scores.iter().any(|(_, _, other)| other.dominates(*s)))
        .collect();
    for (method, scale, s) in &front {
        eprintln!(
            "Pareto {method:?} max_step x{scale}: {} native evaluations, {:.6} mV worst error",
            s.work,
            s.error * 1e3
        );
    }
    let (method, scale, _) = front
        .into_iter()
        .filter(|(_, _, s)| s.error <= 2e-3)
        .min_by_key(|(_, _, s)| s.work)
        .expect("no Pareto point within 2 mV");
    eprintln!("Selected {method:?} max_step x{scale} within the 2 mV budget");
    for case in &validation {
        let s = case.score(*method, *scale);
        eprintln!("Validation {} {method:?} max_step x{scale}: {} native evaluations, {:.6} mV worst error",case.name,s.work,s.error*1e3);
        assert!(s.error <= 2e-3, "{} exceeds 2 mV", case.name);
    }
}
