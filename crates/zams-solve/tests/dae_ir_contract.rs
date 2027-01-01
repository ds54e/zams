//! Check the IR against the shipped physical equations at identical biases.
//! A small cell permits checking every matrix coordinate, including zeros.
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use std::path::Path;
use zams_solve::dae_ir::{
    Assembly, Bsim4, Builder, Capacitor, Circuit, DaeEvalContract as At, Diode, Entry, EvalMode,
    GenericAssembler, LevelOne, Resistor, GROUND,
};
use zams_solve::{self as z, DeviceEval, Mos1, MosType, Node, Result};

type Ir = Circuit<GenericAssembler>;
const X: [f64; 3] = [0.375, 0.875, 0.0625];
const P: [f64; 5] = [1024., 300., 1. / (1_u64 << 46) as f64, 4e-13, 1.2];
const HZ: [f64; 2] = [10., 1e9];

fn shipped(loads: usize, native: Option<&Path>) -> Result<z::Circuit> {
    let mut b = z::parse_spice_str("IR cell\n.options gmin=0", None)?.builtin_builder()?;
    let [d, g, s] = ["d", "g", "s"].map(|name| b.node(name));
    assert_eq!([d, g, s], [Node(0), Node(1), Node(2)]);
    b.resistor(d, z::GROUND, P[0]);
    b.resistor(s, z::GROUND, P[0]);
    for _ in 0..loads {
        b.resistor(g, z::GROUND, P[0]);
        b.capacitor(g, z::GROUND, P[2]);
    }
    b.diode_model(
        d,
        z::GROUND,
        z::DiodeModel {
            isat: P[3],
            vt: P[4] * 0.02585,
            ..Default::default()
        },
    )?;
    let mut m = Mos1::new(MosType::Nmos, d, g, s, z::GROUND);
    m.gmin = 0.;
    m.gamma = 0.32;
    m.kf = 1e-29;
    b.named_mos1("m1", m);
    if let Some(path) = native {
        const SHA: &str = "7bcbd269ec9af017b128abdbecc70da8cdbaab7a36d632fdfc02d9a0fdeff8cd";
        // SAFETY: the loader verifies the Stage 2 Berkeley adapter image before dlopen.
        unsafe { b.load_osdi_library_with_sha256(path, Some(SHA))? };
        b.add_osdi_instance(
            "bsim4_ecl",
            &[
                ("type".into(), 1.),
                ("vth0".into(), 0.45),
                ("k1".into(), 0.53),
                ("k2".into(), -0.0186),
                ("tnoimod".into(), 0.),
                ("fnoimod".into(), 0.),
                ("kf".into(), 1e-27),
            ],
            &[],
            &[("w".into(), 2e-6), ("l".into(), 0.5e-6)],
            &[d, g, s, z::GROUND],
            27.,
        )?;
    }
    b.build()
}

fn bind(reference: &z::Circuit, loads: usize, workers: usize) -> Result<Ir> {
    let mut b = Builder::new(X.len(), P.len(), workers);
    let load = |i| Resistor {
        pins: [i, GROUND],
        resistance: 0,
        kelvin: 1,
    };
    b.push(load(0));
    b.push(load(2));
    for _ in 0..loads {
        b.push(load(1));
        b.push(Capacitor {
            pins: [1, GROUND],
            capacitance: 2,
            cubic: 0.,
        });
    }
    b.push(Diode {
        pins: [0, GROUND],
        saturation: 3,
        ideality: 4,
        kf: 0.,
        af: 1.,
    });
    // Q takes the MOS1 term before native charge. C takes it last.
    let m = reference.mos1_instance("m1").unwrap().clone();
    b.push_with_capacitance_rank(LevelOne::new(m), usize::MAX);
    if reference.osdi_model_info(0).is_some() {
        b.push(Bsim4::new(reference.osdi_probe_arena(0)?));
    }
    Ok(b.build())
}

fn compare(reference: &z::Circuit, loads: usize) -> Result<()> {
    for workers in [1, 4, 8] {
        let mut ir = bind(reference, loads, workers)?;
        assert_eq!(ir.assembly_threads(), if loads == 1 { 1 } else { workers });
        // Reuse the same slots through forward, reverse and cutoff biases.
        for x in [X, [X[2], X[1], X[0]], [X[0], 0.125, X[2]]] {
            let check = |a: &Assembly, key, expected: f64| {
                let v = a.get(key);
                assert!(v.is_finite());
                assert_eq!(
                    v.to_bits(),
                    expected.to_bits(),
                    "{workers}T {key:?} at {x:?}, got {v:e}, expected {expected:e}"
                );
            };
            let f = reference.dc_residual(0., &x)?;
            let q = reference.charges(&x)?;
            let (j, c) = reference.ac_jacobians(0., &x)?;
            let clean = ir.assemble(At::new(EvalMode::CleanAudit, &x, &P));
            assert!(!clean.limited);
            for row in 0..X.len() {
                check(clean, Entry::F(row), f[row]);
                check(clean, Entry::Q(row), q[row]);
            }
            let ac = ir.assemble(At::new(EvalMode::Ac, &x, &P));
            assert!(!ac.limited);
            for row in 0..X.len() {
                for col in 0..X.len() {
                    check(ac, Entry::J(row, col), j.get(row, col));
                    check(ac, Entry::C(row, col), c.get(row, col));
                }
            }
        }
    }
    Ok(())
}

// Independently score the current and charge derivatives on every row.
// The direction moves all three terminals, including the body-effect bias.
fn directional(ir: &mut Ir) {
    let dx = [0.6, -1.6, -0.25];
    let a = ir.assemble(At::new(EvalMode::Ac, &X, &P));
    let product = |entry: fn(usize, usize) -> Entry| -> [f64; 3] {
        std::array::from_fn(|i| {
            dx.iter()
                .enumerate()
                .map(|(j, d)| d * a.get(entry(i, j)))
                .sum()
        })
    };
    let derivatives = [product(Entry::J), product(Entry::C)];
    let mut sample = |h: f64| -> [[f64; 3]; 2] {
        let x: [f64; 3] = std::array::from_fn(|i| X[i] + h * dx[i]);
        let a = ir.assemble(At::new(EvalMode::CleanAudit, &x, &P));
        assert!(!a.limited);
        [
            std::array::from_fn(|i| a.get(Entry::F(i))),
            std::array::from_fn(|i| a.get(Entry::Q(i))),
        ]
    };
    for h in [1e-5, 1e-6] {
        let (lo, hi) = (sample(-h), sample(h));
        for (k, name) in ["F", "Q"].into_iter().enumerate() {
            for (i, &d) in derivatives[k].iter().enumerate() {
                let fd = (hi[k][i] - lo[k][i]) / (2. * h);
                assert!(
                    d != 0. && (fd - d).abs() <= 1e-6 * d.abs(),
                    "{name}[{i}] h={h}: {fd} vs {d}"
                );
            }
        }
    }
}

// Each additional gate load contributes two instances. With 4096 loads,
// even the smallest of eight partitions reaches the 1024-device threshold.
fn exercise_cell(native: Option<&Path>) -> Result<()> {
    for loads in [1, 4096] {
        let reference = shipped(loads, native)?;
        compare(&reference, loads)?;
        if loads == 1 {
            directional(&mut bind(&reference, loads, 4)?);
            if native.is_some() {
                assert_eq!(reference.osdi_model_info(0).unwrap().name, "bsim4_ecl");
                bsim4_noise(&reference)?;
            }
        }
    }
    Ok(())
}

#[test]
fn r_c_d_mos1_match_shipped_bits_and_directions() -> Result<()> {
    exercise_cell(None)
}

#[test]
fn mos1_channel_includes_thermal_and_flicker() -> Result<()> {
    let reference = shipped(1, None)?;
    let m = reference.mos1_instance("m1").unwrap();
    let local = [X[0], X[1], X[2], 0.];
    let thermal = m.white_noise_sources(&local)?[0].2;
    let law = m.flicker_noise_sources(&local)?[0].2;
    assert!(thermal > 0. && law.pwr > 0. && law.exp == 1.);
    let mut ir = bind(&reference, 1, 1)?;
    for hz in HZ {
        let a = ir.assemble(At::noise(&X, &P, hz));
        assert_eq!(a.get(Entry::Noise(0, 2)), thermal + law.pwr / hz);
    }
    Ok(())
}

// Read the descriptor's individual sources before the IR groups them by
// terminal pair. Only channel thermal and flicker share the drain-source pair.
fn bsim4_noise(reference: &z::Circuit) -> Result<()> {
    let mut probe = reference.osdi_probe_arena(0)?;
    let local: Vec<_> = probe
        .scatter()
        .local_to_external
        .iter()
        .map(|&i| X[i as usize])
        .collect();
    let tape = probe.noise_tape(&local, &HZ).unwrap();
    let source = |kind| {
        tape.sources()
            .iter()
            .position(|(name, p, n)| name == kind && (*p, *n) == (0, 2))
            .unwrap()
    };
    let thermal = source("thermal");
    let flicker = source("flicker");
    let mut b = Builder::<GenericAssembler>::new(X.len(), 0, 1);
    b.push(Bsim4::new(reference.osdi_probe_arena(0)?));
    let mut ir = b.build();
    for (i, hz) in HZ.into_iter().enumerate() {
        let psd = tape.densities(i).unwrap();
        assert!(psd[thermal] > 0. && psd[flicker] > 0.);
        let a = ir.assemble(At::noise(&X, &[], hz));
        assert_eq!(a.get(Entry::Noise(0, 2)), psd[thermal] + psd[flicker]);
    }
    assert!(tape.densities(0).unwrap()[flicker] > tape.densities(1).unwrap()[flicker]);
    Ok(())
}

#[test]
fn mixed_bsim4_cell_matches_shipped_on_caller_and_workers() -> Result<()> {
    let path = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if osdi_dir::configured_dir().is_none() && !path.try_exists().unwrap() {
        eprintln!("BSIM4 test skipped, set ZAMS_OSDI_DIR to the Stage 2 bundle");
        return Ok(());
    }
    exercise_cell(Some(&path))
}
