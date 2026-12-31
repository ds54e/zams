use super::*;
use zams_cosim_runner_core::{DigitalBackend, Engine, Logic};

const FIXTURE: &str = "tests/rtl/mux.veryl";

#[test]
fn chain_inputs_have_separate_comb_declarations() {
    // The simulator can sometimes schedule the chain even when grouped.
    // Check the declarations before it optimizes or fuses statements.
    let mut identity = String::new();
    let (metadata, files) = sources(Path::new(FIXTURE), &mut identity).unwrap();
    let analyzer = Analyzer::new_without_components(&metadata);
    let mut air = analyze(&analyzer, &metadata.project.name, &files, &mut identity).unwrap();
    let top = "Chain".into();
    lower::prepare(&mut air, top, metadata.build.reset_type, &mut identity);
    let chain = air
        .components
        .iter()
        .find_map(|component| match component {
            Component::Module(module) if module.name == top => Some(module),
            _ => None,
        })
        .unwrap();
    let inputs = chain
        .declarations
        .iter()
        .filter(|d| matches!(d, Declaration::Comb(_)));
    assert_eq!(inputs.count(), 2);
    analyzer.clear();
}

fn load_probe(top: &str, engine: Engine) -> VerylBackend {
    let backend = load(&Design {
        lang: Language::Veryl,
        top: top.into(),
        sources: vec![FIXTURE.into()],
        engine,
        snapshot: false,
        observe: vec![],
        sv_sources: vec![],
        include_dirs: vec![],
        defines: vec![],
    })
    .unwrap();
    // Cranelift can decline individual statements even when JIT is requested.
    // Check the actual dispatch table of the simulator we are about to drive.
    let (compiled, total) = backend.simulator.ir.jit_stats();
    assert!(total > 0);
    let expected = if engine == Engine::Jit { total } else { 0 };
    assert_eq!(compiled, expected, "{top} {engine:?}");
    eprintln!("{top} {engine:?}: {compiled}/{total} statements compiled");
    backend
}

#[test]
fn mux_probes_use_the_requested_engine() {
    for engine in [Engine::Interp]
        .into_iter()
        .chain(JIT_SUPPORTED.then_some(Engine::Jit))
    {
        let mut ff = load_probe("FfMux", engine);
        let clk = ff.inputs[0].event().unwrap();
        for (c, q) in [(0, 6), (1, 7), (1, 8)] {
            ff.settle(&[0, c, 5]).unwrap();
            ff.settle(&[1, c, 5]).unwrap();
            ff.simulator.step(&clk);
            ff.snapshot().unwrap();
            assert_eq!(ff.output(3).unwrap(), Logic::Value(q), "FfMux {engine:?}");
        }

        let mut chain = load_probe("Chain", engine);
        for (c, q) in [(1, 7), (0, 3)] {
            chain.settle(&[c, 3]).unwrap();
            assert_eq!(
                chain.output(2).unwrap(),
                Logic::Value(q),
                "Chain {engine:?}"
            );
        }
    }
}
