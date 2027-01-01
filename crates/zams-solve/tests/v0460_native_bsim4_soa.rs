use zams_solve::{
    linear::Backend, parse_netlist, Circuit, CircuitBuilder, Complex64, Config, Method,
    ReducedPreset, Result, Simulator, Source, GROUND,
};

const H: f64 = 2e-12;
const PRESETS: [ReducedPreset; 2] = [
    ReducedPreset::Ax,
    ReducedPreset::Mx {
        reference_max_step: H,
    },
];
const FREQ: [f64; 3] = [1e3, 1e9, 1e11];

#[derive(Debug, Clone, Copy, PartialEq)]
enum Cell {
    Inverter,
    Ring,
    Sram,
}
const CELLS: [Cell; 3] = [Cell::Inverter, Cell::Ring, Cell::Sram];

fn models(sky: bool) -> [Vec<(String, f64)>; 2] {
    // Reuse the full SkyWater TT bins (including binning coefficients) from
    // the kernel's descriptor parity suite without copying PDK data.
    let card = |label: &str| {
        include_str!("../src/osdi/bsim4_soa.rs")
            .split_once(label)
            .unwrap()
            .1
            .split_once('"')
            .unwrap()
            .1
            .split_once('"')
            .unwrap()
            .0
    };
    let input = if sky {
        [card("const SKY_N:"), card("const SKY_P:")]
    } else {
        [
            "level=54 vth0=0.5 k1=.53 k2=-.0186",
            "level=14 vth0=-0.5 k1=.53 k2=-.0186",
        ]
    };
    input.map(|line| {
        let p: Vec<_> = line
            .split_whitespace()
            .map(|field| {
                let (key, value) = field.split_once('=').unwrap();
                (key.into(), value.parse().unwrap())
            })
            .collect();
        assert!(!sky || p.len() > 275);
        p
    })
}

fn cell(mut b: CircuitBuilder, sky: bool, kind: Cell) -> Result<Circuit> {
    let [mn, mp] = models(sky);
    let [dd, out, gate] = ["dd", "out", "in"].map(|name| b.node(name));
    b.set_newton_tolerances(1e-9, 1e-12, 1e-11)?;
    b.voltage(dd, GROUND, Source::Dc(1.8));
    let ac = Complex64::new(1., 0.);
    let mos = |b: &mut CircuitBuilder, p: bool, d, g, s, m| {
        b.add_osdi_instance(
            if p { "pmos" } else { "nmos" },
            if p { &mp } else { &mn },
            &[],
            &[("l".into(), 160e-9), ("w".into(), 1.1e-6), ("m".into(), m)],
            &[d, g, s, if p { dd } else { GROUND }],
            27.,
        )
    };
    let inv = |b: &mut CircuitBuilder, d, g| -> Result<()> {
        mos(b, true, d, g, dd, 1.)?;
        mos(b, false, d, g, GROUND, 1.)?;
        b.capacitor(d, GROUND, 4e-15);
        Ok(())
    };
    inv(&mut b, out, gate)?;
    match kind {
        Cell::Inverter => {
            b.named_voltage(
                "vin",
                gate,
                GROUND,
                Source::Pwl(vec![
                    (0., 0.),
                    (10e-12, 0.),
                    (50e-12, 1.8),
                    (150e-12, 1.8),
                    (190e-12, 0.),
                ]),
                ac,
            )?;
        }
        Cell::Ring => {
            let [a, z, start] = ["a", "z", "start"].map(|name| b.node(name));
            inv(&mut b, a, out)?;
            inv(&mut b, z, a)?;
            b.named_voltage("vprobe", z, gate, Source::Dc(0.), Complex64::default())?;
            // Hold one stage low through OP. Release it once, then free-run.
            b.named_voltage(
                "vin",
                start,
                GROUND,
                Source::Pwl(vec![(0., 1.8), (10e-12, 1.8), (20e-12, 0.)]),
                ac,
            )?;
            mos(&mut b, false, out, start, GROUND, 10.)?;
        }
        Cell::Sram => {
            let [wl, bl, blb] = ["wl", "bl", "blb"].map(|name| b.node(name));
            inv(&mut b, gate, out)?;
            mos(&mut b, false, out, wl, bl, 4.)?;
            mos(&mut b, false, gate, wl, blb, 4.)?;
            b.named_voltage(
                "vin",
                bl,
                GROUND,
                Source::Pwl(vec![(0., 0.), (50e-12, 0.), (80e-12, 1.8)]),
                ac,
            )?;
            b.voltage(
                blb,
                GROUND,
                Source::Pwl(vec![(0., 1.8), (50e-12, 1.8), (80e-12, 0.)]),
            );
            b.voltage(
                wl,
                GROUND,
                Source::Pwl(vec![(0., 1.8), (250e-12, 1.8), (270e-12, 0.)]),
            );
        }
    }
    b.build()
}

fn config(osdi_workers: usize, preset: ReducedPreset) -> Config {
    Config {
        osdi_workers,
        backend: Backend::Sparse,
        adaptive: false,
        reduced_newton: true,
        reduced_step_control: true,
        method: if matches!(preset, ReducedPreset::Ax) {
            Method::BackwardEuler
        } else {
            Method::SpiceTrap
        },
        initial_step: H,
        max_step: H,
        ..Default::default()
    }
}

struct Trace {
    linear: Vec<f64>,
    wave: Vec<f64>,
    crossings: Vec<f64>,
    trajectory: u64,
}

fn run(mut c: Circuit, workers: usize, preset: ReducedPreset, kind: Cell) -> Result<Trace> {
    c.set_osdi_workers(workers);
    let out = c.node("out").unwrap().0;
    let x = c.dc(0., &Backend::Sparse)?;
    let mut linear = vec![x[out]];
    for z in c.map_ac_frequencies(&FREQ, None, workers, &Backend::Sparse, |p| p.x[out])? {
        linear.extend([z.re, z.im]);
    }
    if kind == Cell::Ring {
        for p in c.stb_sweep_with_workers(&FREQ, "vprobe", workers, &Backend::Sparse)? {
            linear.extend([p.return_ratio.re, p.return_ratio.im]);
        }
    }
    assert!(linear.iter().all(|v| v.is_finite()));
    assert!(linear[1..7].iter().any(|v| v.abs() > 1e-12));
    c.set_reduced_preset(Some(preset));
    let mut sim = Simulator::new(c, config(workers, preset), vec![], true)?;
    let mut wave = vec![sim.x[out]];
    let mut crossings = Vec::new();
    for i in 1..=if kind == Cell::Ring { 500 } else { 150 } {
        sim.advance(i as f64 * H)?;
        let (a, b) = (wave[i - 1], sim.x[out]);
        if (a < 0.9) != (b < 0.9) {
            crossings.push((i as f64 - 1. + (0.9 - a) / (b - a)) * H);
        }
        wave.push(b);
    }
    assert!(wave.iter().all(|v| v.is_finite()));
    assert!(wave.iter().any(|v| *v < 0.3) && wave.iter().any(|v| *v > 1.5));
    assert!(
        match kind {
            Cell::Inverter => crossings.len() == 2,
            Cell::Ring => crossings.len() >= 3,
            Cell::Sram => crossings.len() == 1 && wave[150] > 1.5,
        },
        "{kind:?} {crossings:?}"
    );
    Ok(Trace {
        linear,
        wave,
        crossings,
        trajectory: sim.trajectory_digest().unwrap(),
    })
}

fn exact(a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len());
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        assert_eq!(x.to_bits(), y.to_bits(), "index {i}: {x} vs {y}");
    }
}

#[test]
fn cold_dc_tran_ac() -> Result<()> {
    for sky in [false, true] {
        for kind in CELLS {
            let c = cell(CircuitBuilder::new(), sky, kind)?;
            assert!(c.osdi_model_info(0).is_none());
            for preset in PRESETS {
                let one = run(c.worker_clone()?, 1, preset, kind)?;
                for workers in [4, 8, 20] {
                    let other = run(c.worker_clone()?, workers, preset, kind)?;
                    assert_eq!(one.trajectory, other.trajectory);
                    exact(&one.linear, &other.linear);
                    exact(&one.wave, &other.wave);
                    exact(&one.crossings, &other.crossings);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn residual_and_restart() -> Result<()> {
    let build = || -> Result<_> {
        let mut b = CircuitBuilder::new();
        b.set_native_bsim4(true);
        let counts = b.track_native_bsim4();
        Ok((cell(b, true, Cell::Inverter)?, counts))
    };
    for preset in PRESETS {
        let (mut a, counts) = build()?;
        a.set_reduced_preset(Some(preset));
        let mx = matches!(preset, ReducedPreset::Mx { .. });
        let settings = || Config {
            method: Method::SpiceTrap,
            rtol: if mx { 2.5e-4 } else { 1e-4 },
            errpreset: if mx {
                zams_solve::ErrPreset::Liberal
            } else {
                zams_solve::ErrPreset::Moderate
            },
            max_step: if mx { 6. * H } else { H },
            adaptive: true,
            step_ladder: true,
            ..config(4, preset)
        };
        let mut sim = Simulator::new(a, settings(), vec![], true)?;
        let before = counts();
        sim.advance(80e-12)?;
        let after = counts();
        eprintln!("{preset:?} counts {before:?} {after:?}");
        assert!(before.0 < after.0 && before.1 < after.1);
        let mut bytes = Vec::new();
        sim.save_analog(&mut bytes)?;
        let (mut c, _) = build()?;
        c.set_reduced_preset(Some(preset));
        let (mut restart, _) = Simulator::from_analog_checkpoint(c, settings(), true, &bytes[..])?;
        sim.advance(300e-12)?;
        restart.advance(300e-12)?;
        assert_eq!(sim.trajectory_hash, restart.trajectory_hash);
        exact(&sim.x, &restart.x);
        exact(sim.accepted_charge(), restart.accepted_charge());
        exact(sim.accepted_qdot(), restart.accepted_qdot());
    }
    Ok(())
}

#[test]
fn fail_closed() -> Result<()> {
    for (selector, value, input) in [
        ("igcmod", 1, "aigc=0.43 ntox=1"),
        ("igcmod", 2, "aigsd=0.43 poxedge=1"),
        ("igbmod", 1, "aigbacc=1 nigbinv=3"),
        ("diomod", 0, "bvs=11.9"),
        ("diomod", 2, "bvs=12.8 xjbvs=7 ijthsrev=0.25"),
        ("capmod", 0, "vfbcv=-0.1446893"),
        ("capmod", 1, "vfbcv=0.125"),
    ] {
        let err = parse_netlist(&format!(
            ".model bad nmos level=54 {selector}={value} {input}\nM1 d g 0 0 bad l=1u w=1u"
        ))
        .unwrap_err();
        assert!(
            err.to_string()
                .contains(&format!("unsupported input {selector}")),
            "{err}"
        );
    }
    for key in [
        "foo_unsupported",
        "nqsmod",
        "acnqsmod",
        "trnqsmod",
        "rgatemod",
    ] {
        for (model, device) in [
            (format!("{key}=1"), String::new()),
            (String::new(), format!("{key}=1")),
        ] {
            let err = parse_netlist(&format!(
                ".model bad nmos level=54 {model}\nM1 d g 0 0 bad l=1u w=1u {device}"
            ))
            .unwrap_err();
            assert!(err.to_string().contains("unknown OSDI model"), "{err}");
        }
    }
    let c = cell(CircuitBuilder::new(), false, Cell::Inverter)?;
    let err = c
        .noise_sweep(
            &[1e3],
            (c.node("out").unwrap(), GROUND),
            "vin",
            &Backend::Sparse,
        )
        .unwrap_err();
    assert!(err.to_string().contains("BSIM4 noise"), "{err}");
    Ok(())
}

#[test]
fn full_tiles_and_tail_in_worker_pool() -> Result<()> {
    // At 128 DeviceEval callbacks per job this reaches twenty real jobs.
    // Slightly different widths make reduction order observable at the supply.
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let g = b.node("g");
    let supply = b.voltage(d, GROUND, Source::Dc(1.));
    b.voltage(g, GROUND, Source::Dc(1.2));
    let [mn, _] = models(false);
    for i in 0..(20 * 128 * 8 + 3) {
        b.add_osdi_instance(
            "nmos",
            &mn,
            &[],
            &[
                ("l".into(), 160e-9),
                ("w".into(), 1e-6 + f64::from(i % 37) * 1e-9),
            ],
            &[d, g, GROUND, GROUND],
            27.,
        )?;
    }
    let c = b.build()?;
    let solve = |workers| {
        c.set_osdi_workers(workers);
        c.dc(0., &Backend::Sparse)
    };
    let one = solve(1)?;
    assert!(one[supply.0] < -1e-3);
    for workers in [4, 8, 20] {
        exact(&one, &solve(workers)?);
    }
    Ok(())
}

#[test]
fn spice_levels_route_without_a_library() -> Result<()> {
    let deck = ".model mn nmos level=54 vth0=.5
.model mp pmos level=14 vth0=-.5
.options scale=1u
Vdd dd 0 1.8
Vin in 0 0 AC 1
Mp out in dd dd mp w=1.1 l=.16
Mn out in 0 0 mn w=1.1 l=.16
Cload out 0 4f";
    let c = parse_netlist(deck)?;
    assert!(c.osdi_model_info(0).is_none());
    let out = c.node("out").unwrap();
    assert!(c.dc(0., &Backend::Sparse)?[out.0] > 1.7);
    for result in [
        c.dc_sensitivity((out, GROUND), &Backend::Sparse),
        c.ac_sensitivity(&FREQ, (out, GROUND), &Backend::Sparse),
    ] {
        let err = result.unwrap_err();
        assert!(
            err.to_string()
                .contains("BSIM4 parameter sensitivities require bsim4_ecl.osdi"),
            "{err}"
        );
    }
    let error = parse_netlist(&format!("{deck}\nMx x in 0 0 mn foo_unsupported=1")).unwrap_err();
    assert!(error.to_string().contains("unknown OSDI model"));
    Ok(())
}

#[test]
fn switched_off_inputs_preserve_native_bsim4_waveforms() -> Result<()> {
    let mut reference: Option<Trace> = None;
    for (n, p) in [
        ("", ""),
        ("bvs=11.9", "bvs=12.8 vfbcv=-0.1446893"),
        (
            "igcmod=0 igbmod=0 aigc=0.43 aigbacc=1 ntox=1 bvs=12.636",
            "igcmod=0 igbmod=0 aigc=0.43 aigbacc=0.43 poxedge=1 bvs=12.69 vfbcv=-0.1446893",
        ),
        (
            "diomod=1 bvs=-7 xjbvs=23 ijthsrev=4.2 vfbcv=0.125",
            "capmod=2 bvs=33 xjbvs=-5 ijthsrev=-3 vfbcv=4.5",
        ),
    ] {
        let deck = format!(
            "* Native BSIM4 inverter
.model mn nmos level=54 vth0=.5 {n}
.model mp pmos level=54 vth0=-.5 {p}
Vdd dd 0 1.8
Vin in 0 PWL(0 0 10p 0 50p 1.8 150p 1.8 190p 0) AC 1
Mp out in dd dd mp l=160n w=1.1u
Mn out in 0 0 mn l=160n w=1.1u
Cout out 0 4f"
        );
        let mut b = zams_solve::parse_spice_str(&deck, None)?.builtin_builder()?;
        let calls = b.track_native_bsim4();
        assert_eq!(b.native_bsim4_thresholds().len(), 2);
        let c = b.build()?;
        assert!(c.osdi_model_info(0).is_none());
        for workers in [1, 4, 8] {
            let trace = run(
                c.worker_clone()?,
                workers,
                ReducedPreset::Ax,
                Cell::Inverter,
            )?;
            assert!(calls().0 > 0);
            if let Some(first) = &reference {
                assert_eq!(first.trajectory, trace.trajectory);
                exact(&first.linear, &trace.linear);
                exact(&first.wave, &trace.wave);
                exact(&first.crossings, &trace.crossings);
            } else {
                reference = Some(trace);
            }
        }
    }
    Ok(())
}

fn native_bias(c: &Circuit, workers: usize, devices: usize) -> Result<Vec<f64>> {
    let c = c.worker_clone()?;
    c.set_osdi_workers(workers);
    let mut x = c.dc(0., &Backend::Sparse)?;
    let currents: Vec<_> = c.builtin_bsim4_currents(&x)?.collect();
    assert_eq!(currents.len(), devices);
    x.extend(c.charges_at(0., &x)?);
    x.extend(currents.into_iter().flatten());
    assert!(x.iter().all(|v| v.is_finite()));
    Ok(x)
}

// This integration test is also included in the solver's unit tests.
#[allow(clippy::duplicate_mod)]
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

fn sky130_models() -> Option<std::path::PathBuf> {
    let root = osdi_dir::osdi_dir().join("pdk_models/sky130-models");
    // The basic bundle only ships the 1.8 V cells.
    root.join("cells/nfet_g5v0d10v5").is_dir().then_some(root)
}

#[test]
fn sky130_hv_tt_dac_geometry_at_five_volts_if_present() -> Result<()> {
    let Some(root) = sky130_models() else {
        eprintln!("SKY130 bundle lacks the 5 V TT cards");
        return Ok(());
    };
    // Exercise the bin boundary at 0.5 um with explicit diffusion geometry.
    let mut deck = String::from("* 5 V bias\n.options scale=1u\nVd d 0 5\nVg g 0 2.5\n.include \"models/parameters/lod.spice\"\n");
    for (kind, pins) in [("n", "d g 0 0"), ("p", "0 g d d")] {
        let cell = format!("{kind}fet_g5v0d10v5");
        for suffix in ["tt", "mismatch"] {
            deck.push_str(&format!(
                ".include \"cells/{cell}/sky130_fd_pr__{cell}__{suffix}.corner.spice\"\n"
            ));
        }
        deck.push_str(&format!("X{kind} {pins} sky130_fd_pr__{cell} w=8 l=0.5 ad=1.6 as=1.8 pd=9 ps=10 nrd=0.1 nrs=0.1\n"));
    }
    let mut flat = zams_solve::parse_spice_str(&deck, Some(&root))?;
    for m in flat.elements().iter().filter(|e| e.kind == 'm') {
        assert!(m.args[0].ends_with("%2e31"), "{}", m.args[0]);
    }
    let c = flat.builtin_builder()?.build()?;
    let one = native_bias(&c, 1, 2)?;
    assert!(one[c.branch("vd").unwrap().0] < -1e-6);
    for workers in [4, 8] {
        exact(&one, &native_bias(&c, workers, 2)?);
    }
    for card in flat.models.values_mut() {
        card.numeric.retain(|(key, _)| {
            !matches!(key.as_str(), "aigc" | "aigbacc" | "ntox" | "bvs" | "vfbcv")
        });
    }
    exact(&one, &native_bias(&flat.builtin_builder()?.build()?, 1, 2)?);
    Ok(())
}

// Opt in with the SkyWater primitive model tree, including LVT, HVT and HV cells.
#[test]
fn sky130_native_bsim4_all_corners_if_present() -> Result<()> {
    use std::fmt::Write;
    let Some(root) = sky130_models() else {
        return Ok(());
    };
    for (cell, bins) in [
        ("nfet_01v8_lvt", 88),
        ("pfet_01v8_hvt", 198),
        ("nfet_g5v0d10v5", 88),
        ("pfet_g5v0d10v5", 88),
    ] {
        let stem = format!("cells/{cell}/sky130_fd_pr__{cell}");
        let sign = if cell.starts_with('n') { 1. } else { -1. };
        for corner in ["tt", "ff", "ss", "sf", "fs"] {
            let mut deck = format!(
                "* {cell} {corner}
.include \"models/parameters/lod.spice\"
.include \"{stem}__{corner}.corner.spice\"
.include \"{stem}__mismatch.corner.spice\"
Vd d 0 {}
Vg g 0 {}\n",
                sign * 0.9,
                sign * 1.6
            );
            // Instantiate each subcircuit at the midpoint of a different bin.
            let cards =
                std::fs::read_to_string(root.join(format!("{stem}__{corner}.pm3.spice"))).unwrap();
            for (i, line) in cards.lines().filter(|s| s.contains("lmin")).enumerate() {
                let bound = |key| {
                    line.split_once(key)
                        .unwrap()
                        .1
                        .split_once('=')
                        .unwrap()
                        .1
                        .split_whitespace()
                        .next()
                        .unwrap()
                        .parse::<f64>()
                        .unwrap()
                };
                let l = (bound("lmin") + bound("lmax")) * 0.5;
                let w = (bound("wmin") + bound("wmax")) * 0.5;
                writeln!(deck, "X{i} d g 0 0 sky130_fd_pr__{cell} l={l:e} w={w:e}").unwrap();
            }
            let mut flat = zams_solve::parse_spice_str(&deck, Some(&root))?;
            let selected: std::collections::BTreeSet<_> = flat
                .elements()
                .iter()
                .filter(|e| e.kind == 'm')
                .map(|e| e.args[0].rsplit_once("%2e").unwrap().1)
                .collect();
            assert_eq!(selected.len(), bins, "{cell} {corner}");
            let mut b = flat.builtin_builder()?;
            assert_eq!(b.native_bsim4_thresholds().len(), bins);
            let calls = b.track_native_bsim4();
            let c = b.build()?;
            assert!(c.osdi_model_info(0).is_none());
            let solve = |c: &Circuit, workers| native_bias(c, workers, bins);
            let one = solve(&c, 1)?;
            for workers in [4, 8] {
                exact(&one, &solve(&c, workers)?);
            }
            assert!(calls().0 > 0);
            for card in flat.models.values_mut() {
                card.numeric.retain(|(key, _)| {
                    !matches!(key.as_str(), "bvs" | "xjbvs" | "ijthsrev" | "vfbcv")
                });
            }
            exact(&one, &solve(&flat.builtin_builder()?.build()?, 1)?);
            eprintln!("{cell} {corner}: {bins} native bins, 1/4/8T at 0 ULP");
        }
    }
    Ok(())
}

// Optional worker fixture. Keep the actual HVT bin and instance intact.
#[test]
fn b01_qualification_if_present() -> Result<()> {
    use std::{fs, path::Path};
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let Ok(deck) = fs::read_to_string(root.join("decks/b01_1conv.sp"))
        .or_else(|_| fs::read_to_string(root.join("../decks/b01_1conv.sp")))
    else {
        return Ok(());
    };
    let include = |suffix: &str| {
        deck.lines()
            .filter_map(|line| line.strip_prefix(".include "))
            .map(|name| name.trim_matches('"'))
            .find(|name| name.ends_with(suffix))
            .map(Path::new)
            .unwrap()
    };
    let pex = fs::read_to_string(include("/pex_c.spice")).unwrap();
    let x = pex.lines().find(|line| line.starts_with("X2312 ")).unwrap();
    let dir = include("pfet_01v8_hvt__tt.corner.spice").parent().unwrap();
    let tt = fs::read_to_string(dir.join("sky130_fd_pr__pfet_01v8_hvt__tt.pm3.spice")).unwrap();
    let mismatch = fs::read_to_string(include("pfet_01v8_hvt__mismatch.corner.spice")).unwrap();
    let source = format!("* B01 first transistor\n.options scale=1e-6\n{mismatch}\n{tt}\n{x}\n");
    let flat = zams_solve::parse_spice_str(&source, None)?;
    let model = &flat.elements()[0].args[0];
    assert!(model.ends_with("%2e80"), "{model}");
    let card = &flat.models[model];
    assert!(card.numeric.contains(&("bvs".into(), 12.8)));
    assert!(card.numeric.contains(&("vfbcv".into(), -0.1446893)));
    let c = parse_netlist(&source)?;
    assert!(c.osdi_model_info(0).is_none());
    assert_eq!(c.builtin_bsim4_currents(&c.initial())?.count(), 1);
    Ok(())
}
