//! Query the host parameter table through a compiled OSDI 0.4 descriptor.
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;

use std::path::Path;
use zams_solve::{linear::Backend, CircuitBuilder, Result, Source, GROUND};

#[test]
fn simparam_defaults_and_missing_keys_are_bit_identical_across_workers() -> Result<()> {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_simparam.c");
    let library = native::build_dir().join("simparam.osdi");
    native::compile(&source, &library, &[]);

    // The mock requests -42 as the fallback for an absent numeric parameter.
    let cases = [
        ("gmin", 1e-12),
        ("tnom", 27.),
        ("gdev", 1e-12),
        ("scale", 1.),
        ("shrink", 0.),
        ("abstol", 1e-12),
        ("vntol", 1e-6),
        ("imax", 1.),
        ("pnjmaxi", 1.),
        ("iteration", -42.),
        ("unknown_key", -42.),
    ];
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        // SAFETY: only the local C fixture compiled above is loaded.
        unsafe { b.load_osdi_library(&library)? };
        let out = b.node("out");
        // Four groups of 64 devices stamp the same node.
        b.current(GROUND, out, Source::Dc(256.));
        for (key, _) in cases.iter().cycle().take(256) {
            b.add_osdi_instance(
                "simparam",
                &[],
                &[("key".into(), (*key).into())],
                &[],
                &[out, GROUND],
                27.,
            )?;
        }
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let dc = c.dc(0., &Backend::Sparse)?;
        assert!((dc[out.0] - 1.).abs() < 1e-12);
        let mut bits: Vec<_> = dc.iter().map(|v| v.to_bits()).collect();
        for (index, (key, expected)) in cases.into_iter().enumerate() {
            let [value] = c.dc_opvars(index, &dc, ["value"])?;
            assert_eq!(value, Some(expected), "{key}");
            bits.push(value.unwrap().to_bits());
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn deck_tolerances_reach_setup_eval_and_worker_replays() -> Result<()> {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_simparam.c");
    let library = native::build_dir().join("simparam.osdi");
    native::compile(&source, &library, &[]);
    let mut cache = zams_solve::DeckModelCache::default();
    // Reuse the library and model card across changes to each option alone.
    for (options, abstol, vntol) in [
        ("", 1e-12_f64, 1e-6_f64),
        (".options abstol=2.5e-14", 2.5e-14, 1e-6),
        (".options abstol=2.5e-14 vntol=3.75e-8", 2.5e-14, 3.75e-8),
        (".options vntol=3.75e-8", 1e-12, 3.75e-8),
        ("", 1e-12, 1e-6),
    ] {
        let mut deck = zams_solve::parse_spice_str(
            &format!("Host tolerances\nI1 0 out 128\n{options}\n.end"),
            None,
        )?;
        deck.libraries.push(library.clone());
        // SAFETY: the sole library is the local fixture compiled above.
        let mut builder = unsafe { deck.circuit_builder_cached(&mut cache)? };
        let out = builder.node("out");
        for key in ["abstol", "vntol"].into_iter().cycle().take(128) {
            builder.add_osdi_instance(
                "simparam",
                &[],
                &[("key".into(), key.into())],
                &[],
                &[out, GROUND],
                27.,
            )?;
        }
        let c = builder.build()?;
        for (workers, circuit) in [(4, c.worker_clone()?), (1, c)] {
            circuit.set_osdi_workers(workers);
            let bias = circuit.dc(0., &Backend::Sparse)?;
            for (i, expected) in [(0, abstol), (1, vntol), (126, abstol), (127, vntol)] {
                let [value] = circuit.dc_opvars(i, &bias, ["value"])?;
                assert_eq!(
                    value.map(f64::to_bits),
                    Some(expected.to_bits()),
                    "{options}, instance {i}"
                );
            }
        }
    }
    Ok(())
}
