//! Offline mismatch qualification against independently configured native cards.
#[path = "support/mock_mos.rs"]
mod fixture;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
#[path = "support/geometry_probe.rs"]
mod probe;
use probe::geometry_probe;
use zams_solve::{
    linear::Backend, Circuit, CircuitBuilder, PelgromMismatch, PelgromParameter, Result, Source,
    GROUND,
};

fn pair(width: f64, offsets: [f64; 2], rd: f64) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(fixture::mock_mos())? };
    let gate = b.node("g");
    b.voltage(gate, GROUND, Source::Dc(0.9));
    for (name, offset) in ["a", "b"].into_iter().zip(offsets) {
        let drain = b.node(name);
        b.named_voltage(name, drain, GROUND, Source::Dc(0.1), Default::default())?;
        b.add_osdi_instance(
            "mos4",
            &[],
            &[],
            &[
                ("w".into(), width),
                ("l".into(), 1e-6),
                ("delvto".into(), offset),
                ("rd".into(), rd),
            ],
            &[drain, gate, GROUND, GROUND],
            27.,
        )?;
    }
    b.build()
}

fn threshold(instance: usize) -> PelgromParameter<'static> {
    PelgromParameter {
        instance,
        parameter: "delvto",
        coefficient: 10e-9,
    }
}

#[test]
fn cold_cards_match_all_dc_unknowns_at_one_and_twenty_threads() -> Result<()> {
    let nominal = pair(1e-6, [0.03, -0.02], 10.)?;
    let plan = PelgromMismatch::new(&nominal, &[threshold(1), threshold(0)])?;
    let seed = u64::MAX;
    let serial = plan.run_dc(seed, 41, 1, &Backend::Sparse)?;
    let parallel = plan.run_dc(seed, 41, 20, &Backend::Sparse)?;
    assert_eq!((serial.len(), parallel.len()), (41, 41));
    assert!(serial.windows(2).all(|p| p[0] != p[1]));
    for (trial, (a, b)) in serial.iter().zip(parallel).enumerate() {
        let draws = plan.sample(seed, trial as u64)?;
        let mut cold = pair(1e-6, [draws[0].2, draws[1].2], 10.)?;
        let reference = cold.operating_point(None, None, &Backend::Sparse)?;
        let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(a), bits(&reference), "serial trial {trial}");
        assert_eq!(bits(&b), bits(&reference), "parallel trial {trial}");
    }
    Ok(())
}

#[test]
fn four_times_area_halves_sigma_on_the_same_die() -> Result<()> {
    let nominal = pair(1e-6, [0.; 2], 0.)?;
    let resized = nominal.worker_clone_with_recipe(&[(0, "W", 2e-6), (0, "L", 2e-6)])?;
    let specs = [
        threshold(0),
        threshold(1),
        PelgromParameter {
            instance: 0,
            parameter: "rd",
            coefficient: 1e-6,
        },
    ];
    let small = PelgromMismatch::new(&nominal, &specs)?;
    let large = PelgromMismatch::new(&resized, &[specs[2], specs[1], specs[0]])?;
    let mut sum = 0.;
    let mut squares = 0.;
    for i in 0..4096 {
        let a = small.sample(17, i)?;
        let b = large.sample(17, i)?;
        // Descriptor order is rd, delvto for M0, then delvto for M1.
        assert_eq!(a[1].2.to_bits(), (2. * b[1].2).to_bits());
        assert_eq!(a[2].2.to_bits(), b[2].2.to_bits());
        assert_ne!(a[1].2, a[2].2);
        assert!((a[0].2 - 100. * a[1].2).abs() > 1e-12);
        sum += a[1].2;
        squares += a[1].2.powi(2);
    }
    let mean = sum / 4096.;
    let stddev = (squares / 4096. - mean * mean).sqrt();
    assert!(mean.abs() < 0.001 && (stddev - 0.01).abs() < 0.0005);

    // At fixed aspect ratio and clamped Vds in the linear region, Id
    // depends linearly on delvto. Check the spread at the actual source branch.
    let branch = nominal.branch("a").unwrap().0;
    let bias = nominal.dc(0., &Backend::Sparse)?[branch];
    let currents =
        |c| PelgromMismatch::new(c, &[threshold(0)])?.run_dc(17, 41, 1, &Backend::Sparse);
    for (a, b) in currents(&nominal)?.iter().zip(currents(&resized)?) {
        let deviation = a[branch] - bias;
        assert_ne!(deviation, 0.);
        assert!((deviation - 2. * (b[branch] - bias)).abs() < 1e-16);
    }
    Ok(())
}

#[test]
fn reject_rd_collapse_without_changing_nominal_or_sibling() -> Result<()> {
    let nominal = pair(1e-6, [0.; 2], 10.)?;
    let before = nominal.dc(0., &Backend::Sparse)?;
    let sibling = nominal.worker_clone()?;
    let err = nominal
        .worker_clone_with_recipe(&[(0, "rd", 0.)])
        .unwrap_err();
    assert!(err.to_string().contains("layout at instance 0"), "{err}");
    assert_eq!(nominal.dc(0., &Backend::Sparse)?, before);
    assert_eq!(sibling.dc(0., &Backend::Sparse)?, before);
    Ok(())
}

fn geometry_circuit(lib: &std::path::Path, model_params: &str) -> Result<Circuit> {
    let deck = zams_solve::parse_spice_str(&format!(
        "geometry\npre_osdi {}\n.model geom geometry_probe {model_params}\nV1 d 0 1\nN1 d 0 geom w=2 width=3 l=1 mult=1 nf=1",
        lib.display()), None)?;
    unsafe { deck.build_circuit() }
}

#[test]
fn configured_alias_multiplicity_and_fingers_reach_sensitivity_and_mismatch() -> Result<()> {
    let lib = geometry_probe(None);
    let c = geometry_circuit(&lib, "")?;
    let worker = c.worker_clone_with_recipe(&[(0, "width", 5.)])?;
    for (c, width) in [(&c, 3.), (&worker, 5.)] {
        let table = c.dc_sensitivity((c.branch("v1").unwrap(), GROUND), &Backend::Auto)?;
        let i = table
            .parameters
            .iter()
            .position(|(k, _)| k == "n1.w")
            .unwrap();
        assert_eq!(table.parameters[i].1, width);
        assert!((table.points[0].derivatives[i].re + 2. * width).abs() < 1e-9);
    }

    check_finger_scaling(&c, false)?;
    std::fs::remove_file(lib).unwrap();
    Ok(())
}

#[test]
fn swgeo_selects_per_finger_or_total_width() -> Result<()> {
    let lib = geometry_probe(Some("-DGEOMETRY_SWITCH"));
    for mode in [0, 1] {
        let c = geometry_circuit(&lib, &format!("swgeo={mode}"))?;
        check_finger_scaling(&c, mode == 0)?;
    }
    std::fs::remove_file(lib).unwrap();
    Ok(())
}

#[test]
fn psp103_total_width_gives_the_same_draw_for_one_and_four_fingers() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    let offline = std::env::var_os("ZAMS_OSDI_DIR").is_none() && !root.try_exists().unwrap();
    let (lib, model, pins, parameter) = if offline {
        (
            geometry_probe(Some("-DGEOMETRY_SWITCH")),
            "geometry_probe",
            "d 0",
            "l",
        )
    } else {
        (
            root.join("osdi/psp103.osdi"),
            "PSP103VA",
            "d g 0 0",
            "delvto",
        )
    };
    let draw = |nf: u32| -> Result<f64> {
        let deck = zams_solve::parse_spice_str(&format!(
            "PSP103 total width\npre_osdi {}\n.model psp {model} swgeo=1\nVd d 0 0.75\nVg g 0 1\nN1 {pins} psp w=4u l=1u mult=1 nf={nf}",
            lib.display()
        ), None)?;
        let circuit = unsafe { deck.build_circuit()? };
        let axis = PelgromParameter {
            parameter,
            ..threshold(0)
        };
        Ok(PelgromMismatch::new(&circuit, &[axis])?.sample(17, 0)?[0].2)
    };
    let one = draw(1)?;
    assert!(one.is_finite() && one != 0.);
    assert_eq!(one, draw(4)?);
    if offline {
        std::fs::remove_file(lib).unwrap();
    }
    Ok(())
}

fn check_finger_scaling(c: &Circuit, per_finger: bool) -> Result<()> {
    let param = [PelgromParameter {
        instance: 0,
        parameter: "l",
        coefficient: 1.,
    }];
    let draw = |c: &Circuit| -> Result<f64> {
        Ok(PelgromMismatch::new(c, &param)?.sample(13, 2)?[0].2 - 1.)
    };
    let reference = draw(c)?;
    assert!(reference.abs() > 1e-4);
    let finger_ratio = if per_finger { 3. } else { 1. };
    for (mult, nf, ratio) in [
        (4., 1., 2.),
        (1., 9., finger_ratio),
        (4., 9., 2. * finger_ratio),
    ] {
        let scaled = c.worker_clone_with_recipe(&[(0, "mult", mult), (0, "nf", nf)])?;
        assert!((draw(&scaled)? * ratio - reference).abs() < 1e-15);
    }
    for name in ["mult", "nf"] {
        let invalid = c.worker_clone_with_recipe(&[(0, name, 0.)])?;
        assert!(PelgromMismatch::new(&invalid, &param).is_err());
    }
    Ok(())
}

#[test]
fn hb_geometry_partial_checks_aliased_flow_and_charge_independently() -> Result<()> {
    let lib = geometry_probe(Some("-DGEOMETRY_ALIAS"));
    let deck = zams_solve::parse_spice_str(&format!(
        "alias\npre_osdi {}\n.model geom geometry_probe\nV1 d 0 SIN(0 1 1 0 0 90)\nN1 d 0 geom w=1 l=1",
        lib.display()), None)?;
    let c = unsafe { deck.build_circuit()? };
    std::fs::remove_file(lib).unwrap();
    let output = (c.branch("v1").unwrap(), GROUND);
    let orbit = c.harmonic_balance(1., 1)?;
    for (h, kind) in [
        (0, "flow projection for n1.w"),
        (1, "charge projection for n1.l"),
    ] {
        let e = c.hb_sensitivity(&orbit, h, output).unwrap_err();
        let diagnostic = e.to_string();
        for expected in [kind, &format!("output harmonic {h} (K=1)"), "--harmonics 2"] {
            assert!(diagnostic.contains(expected), "{diagnostic}");
        }
    }
    let resolved = c.hb_sensitivity(&c.harmonic_balance(1., 5)?, 0, output)?;
    let w = resolved
        .parameters
        .iter()
        .position(|(p, _)| p == "n1.w")
        .unwrap();
    assert!((resolved.points[0].derivatives[w].re + 1.).abs() < 1e-9);
    Ok(())
}

#[test]
fn profile_repeated_dc() -> Result<()> {
    use zams_solve::profiling::StageTimings;
    // Exercise worker reuse on every lane, including an uneven last trial.
    const TRIALS: usize = 41;
    let nominal = pair(4e-6, [0.; 2], 10.)?;
    let plan = PelgromMismatch::new(&nominal, &[threshold(0)])?;
    for backend in [Backend::Auto, Backend::Sparse] {
        let fresh = (0..TRIALS)
            .map(|trial| {
                plan.worker(8732, trial as u64)?
                    .operating_point(None, None, &backend)
            })
            .collect::<Result<Vec<_>>>()?;
        let mut times = StageTimings::default();
        let serial = times.measure(|| plan.run_dc(8732, TRIALS, 1, &backend))?;
        let parallel = plan.run_dc(8732, TRIALS, 20, &backend)?;
        assert_eq!((serial.len(), parallel.len()), (TRIALS, TRIALS));
        for (trial, ((x, y), reference)) in serial.iter().zip(parallel).zip(fresh).enumerate() {
            for result in [x, &y] {
                assert!(
                    result
                        .iter()
                        .map(|v| v.to_bits())
                        .eq(reference.iter().map(|v| v.to_bits())),
                    "trial {trial}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn repeated_alias_draws_start_with_cold_switches() -> Result<()> {
    let lib = geometry_probe(None);
    let deck = zams_solve::parse_spice_str(
        &format!(
            "hysteresis\npre_osdi {}\n.model geom geometry_probe\n\
         V1 rail 0 1\nR1 rail ctrl 1\nN1 ctrl 0 geom w=2 width=1 l=1 mult=1 nf=1\n\
         R2 rail out 1\nS1 out 0 ctrl 0 sm\n.model sm sw(ron=1 roff=10 vt=0.5 vh=0.05)",
            lib.display()
        ),
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    std::fs::remove_file(lib).unwrap();
    let before = c.dc(0., &Backend::Auto)?;
    let specs = ["l", "W"].map(|parameter| PelgromParameter {
        instance: 0,
        parameter,
        coefficient: 0.2,
    });
    let plan = PelgromMismatch::new(&c, &specs)?;
    let ctrl = c.node("ctrl").unwrap().0;
    let out = c.node("out").unwrap().0;
    for backend in [Backend::Auto, Backend::Sparse] {
        let serial = plan.run_dc(2718, 63, 1, &backend)?;
        let parallel = plan.run_dc(2718, 63, 20, &backend)?;
        // A warm switch would stay on for the second point of this pair.
        assert!(serial
            .windows(2)
            .any(|w| w[0][ctrl] > 0.55 && (0.45..0.55).contains(&w[1][ctrl]) && w[1][out] > 0.9));
        for (i, (x, y)) in serial.iter().zip(parallel).enumerate() {
            let cold = plan
                .worker(2718, i as u64)?
                .operating_point(None, None, &backend)?;
            let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(x), bits(&cold), "serial trial {i}");
            assert_eq!(bits(&y), bits(&cold), "parallel trial {i}");
        }
    }
    assert_eq!(c.dc(0., &Backend::Auto)?, before);
    Ok(())
}

#[test]
fn later_trial_layout_change_reports_index_and_leaves_template_intact() -> Result<()> {
    // Unit sigma. Seed 6 draws a positive rd offset followed by a negative
    // one. Center the second draw exactly at the node-collapse boundary.
    let spec = [PelgromParameter {
        instance: 0,
        parameter: "rd",
        coefficient: 1e-6,
    }];
    let zero = pair(1e-6, [0.; 2], 0.)?;
    let rd = -PelgromMismatch::new(&zero, &spec)?.sample(6, 1)?[0].2;
    let nominal = pair(1e-6, [0.; 2], rd)?;
    let before = nominal.dc(0., &Backend::Sparse)?;
    let plan = PelgromMismatch::new(&nominal, &spec)?;
    assert_eq!(plan.sample(6, 1)?[0].2, 0.);
    for threads in [1, 20] {
        let err = plan
            .run_dc(6, 41, threads, &Backend::Sparse)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("mismatch trial 1:") && err.contains("layout at instance 0"),
            "{err}"
        );
    }
    assert_eq!(nominal.dc(0., &Backend::Sparse)?, before);
    Ok(())
}
