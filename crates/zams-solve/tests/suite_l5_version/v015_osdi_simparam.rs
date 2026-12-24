//! Query the host parameter table through a compiled OSDI 0.4 descriptor.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

use std::path::Path;
use zams_solve::{linear::Backend, CircuitBuilder, Result, Source, GROUND};

fn simparam_library() -> std::path::PathBuf {
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_simparam.c");
    let library = native::build_dir().join("simparam.osdi");
    native::compile(&source, &library, &[]);
    library
}

fn simparam_builder(library: &Path) -> Result<CircuitBuilder> {
    let mut builder = CircuitBuilder::new();
    // SAFETY: only the local C fixture compiled above is loaded.
    unsafe { builder.load_osdi_library(library)? };
    Ok(builder)
}

#[test]
fn host_simparam_table_rebinds_reltol_after_instance_setup() -> Result<()> {
    let mut builder = simparam_builder(&simparam_library())?;
    let out = builder.node("out");
    builder.current(GROUND, out, Source::Dc(1.));
    builder.add_osdi_instance(
        "simparam",
        &[],
        &[("key".into(), "reltol".into())],
        &[],
        &[out, GROUND],
        27.,
    )?;
    // OSDI 0.4 passes OsdiSimParas to setup_model, setup_instance and eval.
    // The compiled descriptor rejects any mismatch between these callbacks.
    let reltol = 2e-4;
    builder.set_newton_tolerances(reltol, 1e-12, 1e-6)?;
    let circuit = builder.build()?;
    for c in [circuit.worker_clone()?, circuit] {
        let bias = c.dc(0., &Backend::Sparse)?;
        assert_eq!(c.dc_opvars(0, &bias, ["value"])?, [Some(reltol)]);
    }
    Ok(())
}

#[test]
fn simparam_defaults_and_missing_keys_are_bit_identical_across_workers() -> Result<()> {
    let library = simparam_library();

    // The mock requests -42 as the fallback for an absent numeric parameter.
    let cases = [
        // ngspice 47 src/osdi/osdiload.c get_simparams, with the
        // host Newton defaults and full source scale.
        ("reltol", 1e-4),
        ("epsmin", 1e-28),
        ("iniLim", 0.),
        ("minr", -42.),
        ("sourceScaleFactor", 1.),
        ("simulatorVersion", 47.),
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
        let mut b = simparam_builder(&library)?;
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
    let one = run(1)?;
    assert_eq!(one, run(4)?);
    assert_eq!(one, run(8)?);
    Ok(())
}

#[test]
fn deck_tolerances_reach_setup_eval_and_worker_replays() -> Result<()> {
    let library = simparam_library();
    let mut cache = zams_solve::DeckModelCache::default();
    // Reuse the library and model card across changes to each option alone.
    for (options, reltol, abstol, vntol) in [
        (".options reltol=2e-4", 2e-4_f64, 1e-12_f64, 1e-6_f64),
        ("", 1e-4, 1e-12_f64, 1e-6_f64),
        (".options abstol=2.5e-14", 1e-4, 2.5e-14, 1e-6),
        (
            ".options abstol=2.5e-14 vntol=3.75e-8",
            1e-4,
            2.5e-14,
            3.75e-8,
        ),
        (".options vntol=3.75e-8", 1e-4, 1e-12, 3.75e-8),
        ("", 1e-4, 1e-12, 1e-6),
    ] {
        let mut deck = zams_solve::parse_spice_str(
            &format!("Host tolerances\nI1 0 out 128\n{options}\n.end"),
            None,
        )?;
        deck.libraries.push(library.clone());
        // SAFETY: the sole library is the local fixture compiled above.
        let mut builder = unsafe { deck.circuit_builder_cached(&mut cache)? };
        let out = builder.node("out");
        for key in ["abstol", "vntol", "reltol"].into_iter().cycle().take(128) {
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
            for (i, expected) in [
                (0, abstol),
                (1, vntol),
                (2, reltol),
                (125, reltol),
                (126, abstol),
                (127, vntol),
            ] {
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
