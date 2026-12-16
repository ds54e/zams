//! Berkeley BSIM4 (ECL-2.0) four-terminal devices and a differential current switch.
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
#[path = "support/tier2.rs"]
mod tier2;

use std::{f64::consts::TAU, fmt::Write, path::PathBuf};
use zams_solve::{linear::Backend, parse_spice_str, Config, Method, Result, Simulator, SpiceDeck};

#[path = "../../zams-osdi/tests/support/bsim4_ecl.rs"]
mod berkeley;
use berkeley::library;

fn close(actual: f64, reference: f64) {
    assert!(
        (actual - reference).abs() < 2e-5 * reference.abs() + 1e-21,
        "{actual:e} vs {reference:e}"
    );
}

#[test]
fn terminal_op_matches_bias_derivatives_and_ac() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    terminals(path)
}

fn terminals(path: PathBuf) -> Result<()> {
    for (kind, sign, gate_resistance) in [("nmos", 1., 0), ("pmos", -1., 1)] {
        let mut deck = parse_spice_str(
            &format!(
                "four-terminal test
.model dut {kind} level=54 vtho={} binunit=2 k1=0.53 k2=-0.0186 rshg=1
Vd d 0 {}
Vg g 0 {} AC 1
M1 d g 0 0 dut w=4u l=0.5u nf=2 m=2 rgatemod={gate_resistance} dtemp=5
.ac lin 1 1k 1k",
                sign * 0.6,
                sign * 0.8,
                sign
            ),
            None,
        )?;
        deck.libraries.push(path.clone());
        let mut circuit = unsafe { deck.build_circuit()? };
        let drain = circuit.branch("vd").unwrap().0;
        let gate = circuit.branch("vg").unwrap().0;
        let x = circuit.dc(0., &Backend::Sparse)?;
        let before = circuit.charges_at(0., &x)?;
        let op = circuit.mos_operating_point(0, &x)?;
        let id = op.id.unwrap();
        let gm = op.gm.unwrap();
        let gds = op.gds.unwrap();
        let cgg = op.cgg.unwrap();
        assert!(sign * id > 1e-6 && gm > 0. && gds > 0. && cgg > 1e-16);
        close(id, -x[drain]);
        close(op.gm_over_id.unwrap(), gm / id.abs());
        let [vgs, vds, unknown] = circuit.dc_opvars(0, &x, ["Vgs", "vds", "unknown"])?;
        close(vgs.unwrap(), sign);
        close(vds.unwrap(), sign * 0.8);
        assert!(unknown.is_none());
        let q = circuit
            .dc_opvars(0, &x, ["qd", "qg", "qs", "qb"])?
            .map(Option::unwrap);
        assert!(q.iter().sum::<f64>().abs() < 1e-25);
        assert_eq!(before, circuit.charges_at(0., &x)?);
        let ac = circuit.ac_sweep(deck.ac.as_ref().unwrap(), &Backend::Sparse)?;
        close(gm, -ac[0].x[drain].re);
        close(cgg, -ac[0].x[gate].im / (TAU * 1e3));
        for (name, bias, slope) in [("vg", sign, gm), ("vd", sign * 0.8, gds)] {
            let mut current = |dv: f64| -> Result<f64> {
                let x =
                    circuit.operating_point(Some(&x), Some((name, bias + dv)), &Backend::Sparse)?;
                Ok(-x[drain])
            };
            close(slope, (current(1e-5)? - current(-1e-5)?) / 2e-5);
        }
    }
    Ok(())
}

fn build_fixture(deck: &SpiceDeck) -> Result<zams_solve::Circuit> {
    let c = unsafe { deck.build_circuit()? };
    Ok(c)
}

fn evaluate(deck: &SpiceDeck, workers: usize) -> Result<Vec<u64>> {
    let c = build_fixture(deck)?;
    c.set_osdi_workers(workers);
    let left = c.node("left").unwrap().0;
    let right = c.node("right").unwrap().0;
    let x = c.dc(0., &Backend::Sparse)?;
    assert!(x[left] > x[right] + 0.05, "{x:?}");
    let mut values = x.clone();
    for i in [0, 1, 1278, 1279] {
        let op = c.mos_operating_point(i, &x)?;
        values.extend([op.id, op.gm, op.gds, op.cgg, op.gm_over_id].map(Option::unwrap));
    }
    let grid = deck.ac.as_ref().unwrap().frequencies()?;
    let ac = c.map_ac_frequencies(&grid, None, workers, &Backend::Sparse, |p| p)?;
    assert!(ac[0].x[left].re < 0. && ac[0].x[right].re > 0.);
    assert!(ac.last().unwrap().x[left].im.abs() > 1e-4);
    for point in ac {
        values.extend(point.x.iter().flat_map(|z| [z.re, z.im]));
    }
    let cfg = Config {
        osdi_workers: workers,
        adaptive: false,
        method: Method::BackwardEuler,
        initial_step: 20e-12,
        max_step: 20e-12,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, cfg, vec![], true)?;
    while sim.time < 400e-12 {
        sim.step(400e-12)?;
        values.push(sim.time);
        values.extend_from_slice(&sim.x);
        values.extend(sim.circuit.charges_at(sim.time, &sim.x)?);
    }
    assert!(sim.x[right] > sim.x[left] + 0.05, "{:?}", sim.x);
    assert!(values.iter().all(|v| v.is_finite()));
    Ok(values.into_iter().map(f64::to_bits).collect())
}

#[test]
fn bsim4_nested_dc_secants_1t_20t_zero_ulp() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let mut src = String::from(
        "gate transfer curves
.model dut nmos level=54 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg 0 g -1
.dc Vg -1 -0.8 0.05 Vd 0.8 1 0.2
",
    );
    // All twenty batches contribute to the same drain and gate currents.
    for i in 0..1280 {
        writeln!(src, "M{i} d g 0 0 dut w={}u l=0.5u", 1 + i % 3).unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let run = |workers| -> Result<_> {
        let c = unsafe { deck.build_circuit()? };
        c.set_osdi_workers(workers);
        assert!(c.can_predict_dc());
        let points = c.dc_sweep_nested(
            deck.dc.as_ref().unwrap(),
            deck.dc2.as_ref().unwrap(),
            &Backend::Auto,
        )?;
        assert_eq!(points.len(), 10);
        let drain = c.branch("vd").unwrap().0;
        let gate = c.node("g").unwrap().0;
        for row in points.as_chunks::<5>().0 {
            assert!(row.windows(2).all(|w| w[0].x[drain] < w[1].x[drain]));
            assert!(row.iter().all(|p| (p.x[gate] + p.inner).abs() < 1e-12));
        }
        Ok(points
            .into_iter()
            .flat_map(|p| p.x)
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn bsim4_ecl_dc_ac_tran_1t_20t_zero_ulp() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    differential(path)
}

fn differential(path: PathBuf) -> Result<()> {
    let mut src = String::from(
        "differential pair
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vcc cc 0 1.8
Vin input 0 PWL(0 0.92 200p 1.08) AC 1
Vref ref 0 1
Rl cc left 5
Rr cc right 5
It tail 0 64m
.ac dec 10 1Meg 10G
",
    );
    // Twenty 64-device batches share rails and both outputs. This exercises
    // concurrent evaluation and deterministic reduction of overlapping stamps.
    for i in 0..640 {
        writeln!(src, "Ma{i} left input tail 0 dut w=2u l=0.5u").unwrap();
        writeln!(src, "Mb{i} right ref tail 0 dut w=2u l=0.5u").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    assert_eq!(evaluate(&deck, 1)?, evaluate(&deck, 20)?);
    Ok(())
}

#[test]
fn instance_overrides_do_not_leak_across_the_card_cache() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let mut deck = parse_spice_str(
        "parallel devices
.model dut nmos level=14 vth0=0.6 k1=0.53 k2=-0.0186 rshg=1
Vd d 0 0.8
Vg g 0 1
M1 d g 0 0 dut l=500n w=2u
M2 d g 0 0 dut l=500n w=2u m=3 rgatemod=1
M3 d g 0 0 dut l=500n w=2u temp=57
M4 d g 0 0 dut l=500n w=2u dtemp=30
M5 d g 0 0 dut l=500n w=2u",
        None,
    )?;
    deck.libraries.push(path.clone());
    let c = unsafe { deck.build_circuit()? };
    let x = c.dc(0., &Backend::Sparse)?;
    // Only M2 has an internal gate voltage.
    assert_eq!(x.len(), 5);
    let sample = |i| -> Result<_> {
        Ok(c.dc_opvars(i, &x, ["id", "gm", "gds", "cgg"])?
            .map(Option::unwrap))
    };
    let one = sample(0)?;
    for (single, triple) in one.into_iter().zip(sample(1)?) {
        close(triple, 3. * single);
    }
    assert_eq!(one, sample(4)?);
    assert_ne!(one, sample(2)?);
    assert_eq!(sample(2)?, sample(3)?);
    for instance in [
        "d g 0 dut",
        "d g 0 0 dut nf=1.2",
        "d g 0 0 dut u0=0.05",
        "d g 0 0 dut temp=-300",
    ] {
        let mut bad = parse_spice_str(&format!("invalid\n.model dut bsim4\nM1 {instance}"), None)?;
        bad.libraries.push(path.clone());
        assert!(unsafe { bad.circuit_builder() }.is_err(), "{instance}");
    }
    Ok(())
}

#[path = "bsim4_ecl/noise.rs"]
mod noise;

fn mos_currents(src: &str, library: PathBuf, drains: &[&str]) -> Result<Vec<f64>> {
    let mut deck = parse_spice_str(src, None)?;
    assert!(deck.libraries.is_empty());
    deck.libraries.push(library);
    let run = |workers| -> Result<_> {
        let c = build_fixture(&deck)?;
        c.set_osdi_workers(workers);
        let x = c.dc(0., &Backend::Sparse)?;
        assert!(x.iter().all(|v| v.is_finite()));
        let currents = drains.iter().map(|d| -x[c.branch(d).unwrap().0]).collect();
        Ok((
            currents,
            x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
        ))
    };
    let (currents, serial) = run(1)?;
    assert_eq!(serial, run(20)?.1);
    Ok(currents)
}

// Set ZAMS_GF180_MODEL_FILE to sm141064.ngspice to exercise the foundry
// wrappers as well as the standalone fixture. Only the pinned DSO is loaded.
#[test]
fn gf180_primitive_dc_1t_20t_zero_ulp() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    let fixture = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/support/gf180_bins.lib");
    let foundry = std::env::var_os("ZAMS_GF180_MODEL_FILE").map(PathBuf::from);
    for model in std::iter::once(fixture).chain(foundry) {
        let cards = format!(".lib '{}' typical", model.display());
        let mut src = format!(
            "GF180 nominal
.param fnoicor=0 sw_stat_global=0 sw_stat_mismatch=0
{cards}
Vn3 n3 0 3.3
Vp3 p3 0 -3.3
Vn6 n6 0 6
Vp6 p6 0 -6
Vnat nat 0 6
Rn3 n3 dn3 2
Rp3 p3 dp3 2
Rn6 n6 dn6 2
Rp6 p6 dp6 2
Rnat nat dnat 2
.subckt row dn3 dp3 dn6 dp6 dnat n3 p3 n6 p6 nat
Xn3 dn3 n3 0 0 gf180mcu_fd_pr__nfet_03v3 w=2u l=.28u nf=2
Xp3 dp3 p3 0 0 gf180mcu_fd_pr__pfet_03v3 w=2u l=.28u nf=2
Xn6 dn6 n6 0 0 gf180mcu_fd_pr__nfet_06v0 w=2u l=.6u
Xp6 dp6 p6 0 0 gf180mcu_fd_pr__pfet_06v0 w=2u l=.5u
Xnat dnat nat 0 0 gf180mcu_fd_pr__nfet_06v0_nvt w=2u l=1.8u
.ends
"
        );
        // 20 batches of 64 devices share the five free drain voltages.
        for i in 0..256 {
            writeln!(src, "X{i} dn3 dp3 dn6 dp6 dnat n3 p3 n6 p6 nat row").unwrap();
        }
        let ids = mos_currents(&src, path.clone(), &["vn3", "vp3", "vn6", "vp6", "vnat"])?;
        for (id, rail) in ids.iter().zip([3.3, -3.3, 6., -6., 6.]) {
            assert!((1e-6..1.).contains(&(2. * id / rail)), "{ids:?}");
        }
    }
    Ok(())
}

#[test]
fn bsim3v3_native_geometry_bins() -> Result<()> {
    let mut src = String::from("BSIM3 native binning
.model nb.1 nmos level=8 version=3.3.0 binunit=1 tox=8n vtho=.5 lvtho=.1 wvtho=.08 pvtho=.04 lmin=.2u lmax=1u wmin=.2u wmax=5u
.model nb.2 nmos level=49 version=3.3 binunit=1 tox=8n vth0=.5 lmin=1u lmax=2u wmin=.2u wmax=5u
.model reference nmos level=49 tox=8n vth0=.78
.model pb pmos level=53 tox=8n vth0=-.5
Vd d 0 1.5
Vr r 0 1.5
Vg g 0 2
Vp p 0 -1.5
Vb b 0 1.5
Vsi si 0 1.5
.model metric nmos level=49 binunit=2 tox=8n vth0=.5 lvth0=1e-7 wvth0=8e-8 pvth0=4e-14
.subckt devices d g r p b si
M1 d g 0 0 nb l=.5u w=2u
M2 r g 0 0 reference l=.5u w=2u
M3 p p 0 0 pb l=1u w=2u
M4 b g 0 0 nb l=1u w=2u
M5 si g 0 0 metric l=.5u w=2u
.ends
");
    for i in 0..256 {
        writeln!(src, "X{i} d g r p b si devices").unwrap();
    }
    let deck = parse_spice_str(&src, None)?;
    let elements = deck.elements();
    let elements: Vec<_> = elements.iter().filter(|e| e.kind == 'm').collect();
    assert_eq!(elements.len(), 1280);
    assert_eq!(elements[0].args[0], "nb%2e1");
    assert_eq!(elements[3].args[0], "nb%2e2");
    let Some(path) = std::env::var_os("ZAMS_BSIM3_OSDI") else {
        return Ok(());
    };
    let ids = mos_currents(&src, path.into(), &["vd", "vr", "vp", "vb", "vsi"])?;
    assert!(ids[0] > 1e-6 && ids[2] < -1e-6 && ids[3] > 1e-6, "{ids:?}");
    close(ids[0], ids[1]);
    close(ids[4], ids[1]);
    Ok(())
}
