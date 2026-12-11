#[path = "support/bsim4.rs"]
mod bsim4;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use zams_solve::CircuitBuilder;

#[test]
fn quasi_static_cards_pass_periodic_memoryless() -> Result<(), Box<dyn std::error::Error>> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("periodic OSDI card test skipped: model bundle is unavailable");
        return Ok(());
    }
    let root = root.canonicalize()?;
    let bsim4 = bsim4::prepare(&root)?;
    for (model, library, terminals) in [
        ("PSP103VA", root.join("osdi/psp103.osdi"), 4),
        ("bsim4va", bsim4.clone(), 4),
        ("bsimcmg_va", root.join("osdi/bsimcmg.osdi"), 5),
        ("vbic13_4t", root.join("osdi/vbic_1p3.osdi"), 4),
    ] {
        let mut builder = CircuitBuilder::new();
        unsafe { builder.load_osdi_library(library)? };
        let pins: Vec<_> = (0..terminals)
            .map(|i| builder.node(&format!("p{i}")))
            .collect();
        builder.add_osdi_instance(model, &[], &[], &[], &pins, 27.)?;
        assert!(builder.build()?.periodic_memoryless(), "{model}");
    }
    if bsim4.try_exists()? {
        std::fs::remove_file(bsim4)?;
    }
    Ok(())
}
