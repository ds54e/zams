#[allow(unused_imports)]
use crate::osdi_dir;

use std::f64::consts::TAU;
use zams_solve::{linear::Backend, parse_netlist, parse_spice_str, Circuit, Result};

fn spice(deck: &str) -> Result<Circuit> {
    // All models in these decks are built in.
    unsafe { parse_spice_str(deck, None)?.build_circuit() }
}

fn relative(got: f64, expected: f64, limit: f64) {
    assert!(
        (got - expected).abs() <= limit * expected.abs(),
        "{got:e} vs {expected:e} (limit {limit:e})"
    );
}

// Intrinsic cards from IHP diodes.lib (external RS removed for probing) and
// sg13g2_svaricaphv_mod.lib. Oracle values are ngspice-47 @d[id], [gd], [cd]
// with GMIN=1e-30. The stamp itself is also checked against independent
// centered differences, including forward depletion continuation and TT.
const AREA: &str = "level=3 tnom=27 is=2.315e-19 n=1.009 ik=1.434e-7 cj0=9.371e-16 m=.3036 vj=.696 fc=.5 bv=11.64 ibv=3.458e-7 tlev=1 tcv=-.001 isr=7.413e-19 xti=5.039 eg=1.20 tt=7.009e-7";
const SIDE: &str = "is=2.45e-17 jsw=5.959e-10 n=4 ns=1.029 cjo=1.444e-15 vj=.3357 m=.1052 cjp=1.117e-9 php=.457 mjsw=.2595 fc=.95 cta=1e-6";

#[test]
fn ihp_area_and_sidewall_dc_ac_and_conservation() -> Result<()> {
    for (params, geometry, t, v, expected) in [
        (
            AREA,
            "area=2",
            27.,
            0.52,
            [2.029775319e-10, 7.675079635e-9, 8.039743110e-15],
        ),
        (
            AREA,
            "area=2",
            85.,
            0.52,
            [2.545459486e-8, 7.124370573e-7, 5.023751141e-13],
        ),
        (
            SIDE,
            "off area=8.2973e-12 pj=12.12u",
            27.,
            -0.4,
            [-7.219448068e-15, 2.144949171e-17, 1.149993865e-14],
        ),
        (
            SIDE,
            "off area=8.2973e-12 pj=12.12u",
            27.,
            0.4,
            [2.430744928e-8, 9.132991494e-7, 1.936227038e-14],
        ),
        (
            SIDE,
            "off area=8.2973e-12 pj=12.12u",
            85.,
            0.4,
            [3.059364497e-6, 9.633400636e-5, 2.558972197e-14],
        ),
    ] {
        for build in [spice, parse_netlist as fn(&str) -> Result<Circuit>] {
            let c = build(&format!("* intrinsic junction\n.options gmin=1e-30\n.temp {t}\nVx a k {v} AC 1\nVk k 0 .125\nD1 a k dm {geometry}\n.model dm D({params})"))?;
            let a = c.node("a").unwrap().0;
            let k = c.node("k").unwrap().0;
            let branch = c.branch("vx").unwrap().0;
            let sample = |v| -> Result<(f64, f64)> {
                let mut x = c.initial();
                x[k] = 0.125;
                x[a] = x[k] + v;
                let q = c.charges(&x)?;
                assert_eq!(q[a], -q[k]);
                Ok((c.dc_residual(0., &x)?[a], q[a]))
            };
            relative(sample(v)?.0, expected[0], 5e-5);
            let y = c.map_ac_frequencies(&[1e3], None, 1, &Backend::Auto, |p| p.x[branch])?[0];
            relative(-y.re, expected[1], 5e-5);
            relative(-y.im / (TAU * 1e3), expected[2], 5e-5);
            let h = 2e-6;
            let (iplus, qplus) = sample(v + h)?;
            let (iminus, qminus) = sample(v - h)?;
            relative(-y.re, (iplus - iminus) / (2. * h), 1e-6);
            relative(-y.im / (TAU * 1e3), (qplus - qminus) / (2. * h), 1e-6);
        }
    }
    Ok(())
}

#[test]
fn semiconductor_cap_uses_scoped_geometry_temperature_and_multiplier() -> Result<()> {
    let lines = "Vx a b 1 AC 1\nVb b 0 .125\n.temp 40\n.options scale=2";
    let model = ".model plate C(cj={density} cjsw=.5 tc1=.01 tc2=.001 tnom=30)";
    let instance = "C1 a b plate l={length} w=4 m=2 scale=.25 ic=.125";
    let flat = parse_netlist(&format!(
        "* semi-cap\n.param density=3 length=2\n{lines}\n{instance}\n{model}"
    ))?;
    let scoped = spice(&format!("* semi-cap\n{lines}\n.model plate C(cj=1)\nX1 a b cell density=3\n.subckt cell a b density=1 length=2\n{instance}\n{model}\n.ends"))?;
    for build in [spice, parse_netlist as fn(&str) -> Result<Circuit>] {
        let empty = build(
            "* zero area
V1 a 0 1
C1 a 0 plate l=0 w=2u
.model plate C(cj=1)",
        )?;
        assert_eq!(
            empty.charges(&empty.dc(0., &Backend::Auto)?)?[empty.node("a").unwrap().0],
            0.
        );
    }
    let expected = (3. * 4. * 8. + 4. + 8.) * 0.5 * 1.2;
    for c in [flat, scoped] {
        let x = c.dc(0., &Backend::Auto)?;
        let q = c.charges(&x)?;
        relative(q[c.node("a").unwrap().0], expected, 1e-12);
        assert_eq!(q[c.node("a").unwrap().0], -q[c.node("b").unwrap().0]);
    }
    Ok(())
}

#[test]
fn semiconductor_cap_validates_inputs_even_when_the_total_is_nonnegative() {
    for (model, instance, field) in [
        ("cj=-1 cjsw=2", "l=1 w=1", "cj"),
        ("cj=8 cjsw=-1", "l=1 w=1", "cjsw"),
        ("cj=0", "l=0 w=1 m=-1", "m"),
        ("cj=0", "l=0 w=1 scale=0", "scale"),
        ("cj=0 tnom=26 tc1=-1", "l=1 w=1", "temperature factor"),
    ] {
        let deck =
            format!("* semiconductor cap\nV1 a 0 1\n.model cp C({model})\nC1 a 0 cp {instance}");
        for build in [spice, parse_netlist as fn(&str) -> Result<Circuit>] {
            let Err(error) = build(&deck) else {
                panic!("accepted invalid {field} in {deck}");
            };
            assert!(error.to_string().contains(field), "{error}");
        }
    }
}

#[test]
fn breakdown_geometry_temperature_and_explicit_cap_coefficients() -> Result<()> {
    let build = |level, tlev, tcv, v| {
        spice(&format!("* breakdown\n.temp 57\nV1 a 0 {v}\nD1 a 0 dm 3 off\n.model dm D(level={level} is=1e-20 bv=5 ibv=10u tnom=27 tlev={tlev} tcv={tcv} cj=2p tlevc=1 cta=.01)"))
    };
    for (level, tlev, tcv, v, ibv) in [
        (1, 0, -0.01, -5.3, 1e-5),
        (3, 1, -0.01, -6.5, 3e-5),
        (3, 2, 0.01, -3.5, 3e-5),
    ] {
        let c = build(level, tlev, tcv, v)?;
        relative(
            c.dc(0., &Backend::Auto)?[c.branch("v1").unwrap().0],
            ibv,
            1e-5,
        );
        let mut x = c.initial();
        x[c.node("a").unwrap().0] = 1e-8;
        relative(
            c.charges(&x)?[c.node("a").unwrap().0] / 1e-8,
            6e-12 * 1.3,
            1e-7,
        );
    }
    Ok(())
}

#[test]
fn intrinsic_anodes_and_noise_follow_netlist_instance_order() -> Result<()> {
    let c = spice(
        "* mixed\nD1 a 0 dm pj=1\nD2 b 0 1e-12 0.03\n.model dm D(level=3 rs=100 jsw=1e-15 rsw=200)",
    )?;

    assert_ne!(c.diode_anode(0), c.node("a").unwrap());
    assert_eq!(c.diode_anode(1), c.node("b").unwrap());
    assert_eq!(c.diode_white_noise(0, &c.initial()).count(), 4);
    assert_eq!(c.diode_white_noise(1, &c.initial()).count(), 1);
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi IHP SG13G2 diode models"]
fn unmodified_ihp_antenna_subcircuits_match_ngspice47() -> Result<()> {
    let library = osdi_dir::osdi_dir().join("pdk_models/ihp-sg13g2-models/models/diodes.lib");
    let library = library.display();
    for (temp, currents) in [
        (
            -40.,
            [
                [1.2419945e-12, 7.2839027e-11, 8.8117878e-9],
                [8.8300552e-13, 5.1487050e-11, 8.3224704e-9],
            ],
        ),
        (
            27.,
            [
                [2.4164826e-9, 1.0915259e-7, 3.3512797e-7],
                [1.6823548e-9, 6.2456938e-8, 9.5642047e-9],
            ],
        ),
        (
            125.,
            [
                [3.7166159e-7, 8.1288381e-6, 1.8608743e-6],
                [3.3026486e-7, 4.4453604e-6, 4.6256288e-9],
            ],
        ),
    ] {
        let c = spice(&format!("* real antenna cells\n.include \"{library}\"\n.temp {temp}\n.options gmin=1e-22 reltol=1e-9 abstol=1e-20\nV1 a 0 .6 AC 1\nV2 b 0 .6 AC 1\nX1 a 0 dantenna l=.85u w=1.2u\nX2 b 0 dpantenna l=.85u w=1.2u"))?;
        let bias = c.dc(0., &Backend::Auto)?;
        for (name, [dc, g, b]) in ["v1", "v2"].into_iter().zip(currents) {
            let row = c.branch(name).unwrap().0;
            let y = c.map_ac_frequencies(&[1e6], None, 1, &Backend::Auto, |p| p.x[row])?[0];
            relative(-bias[row], dc, 1e-3);
            relative(-y.re, g, 1e-3);
            relative(-y.im, b, 1e-3);
        }
    }
    Ok(())
}

#[test]
fn area_and_sidewall_have_independent_temperature_scaled_series_resistances() -> Result<()> {
    let c = spice("* separate junctions\n.temp 77\nV1 a 0 0 AC 1\nD1 a 0 dm area=3 pj=4\n.model dm D(level=3 tnom=27 eg=0 xti=0 is=2m jsw=7m n=1.2 ns=1.5 rs=3 rsw=5 trs=.02 trs2=.001)")?;
    let vt = 1.380649e-23 / 1.602176634e-19 * 350.15;
    let rs_factor = 1. + 50. * (0.02 + 50. * 0.001);
    let expected =
        3. / (1.2 * vt / 2e-3 + 3. * rs_factor) + 4. / (1.5 * vt / 7e-3 + 5. * rs_factor);
    let row = c.branch("v1").unwrap().0;
    let y = c.map_ac_frequencies(&[0.], None, 1, &Backend::Auto, |p| p.x[row])?[0];
    relative(-y.re, expected, 1e-10);
    Ok(())
}

#[test]
fn breakdown_uses_both_calibrated_junctions_with_explicit_rsw() -> Result<()> {
    for (params, reverse_bias, ibv, tol) in [
        ("level=3 is=1e-14 jsw=1e-14 bv=5 ibv=1m", 5., 1e-3, 1e-8),
        // Both leakages set the onset, but only the bottom avalanches.
        ("level=3 is=1e-14 jsw=1e-14 bv=5 ibv=1m rsw=0", 5., 5e-4, 1e-8),
        // With no bottom IS the separate sidewall carries only leakage.
        ("level=3 is=0 jsw=2e-14 bv=5 ibv=1m rsw=1meg", 5.1, 2e-14, 1e-5),
        // IHP dinneredge_mod has separate bottom and sidewall series paths.
        ("level=3 tnom=27 tlev=2 eg=1.11 ns=1 is=3.89e-20 jsw=7.239e-20 n=1.01 ik=3e-6 ikp=10e-6 xti=1.529 bv=9.7 ibv=1e-12 nbv=.1 tcv=698.557e-6 isr=20e-18 rs=5e4 rsw=12e3", 9.7, 3.495365889e-13, 1e-4),
    ] {
        let c = spice(&format!("* I(-BV)\nV1 a 0 -{reverse_bias}\nD1 a 0 dm area=1 pj=1\n.model dm D({params})\n.options gmin=1e-30 reltol=1e-10 abstol=1e-22"))?;
        relative(c.dc(0., &Backend::Auto)?[c.branch("v1").unwrap().0], ibv, tol);
    }
    Ok(())
}

#[test]
fn omitted_sidewall_emission_is_unity_in_voltage_and_temperature_laws() -> Result<()> {
    // ngspice-47 @d1[id] with default N=1 and NS omitted, V(a)=0.15 and GMIN=1e-30.
    for (temp, expected) in [(37., 1.6367634334130076e-12), (67., 1.385290945465382e-11)] {
        let c = spice(&format!("* sidewall\n.options gmin=1e-30\n.temp {temp}\nD1 a 0 dm pj=2\n.model dm D(is=0 jsw=3e-15 tnom=37 eg=.7 xti=3.5)"))?;
        let a = c.node("a").unwrap().0;
        let mut bias = c.initial();
        bias[a] = 0.15;
        relative(c.dc_residual(0., &bias)?[a], expected, 5e-6);
    }
    Ok(())
}

#[test]
fn ngspice47_sidewall_emission_inherits_nonunity_n_unless_explicit() -> Result<()> {
    // @d1[id] at V(a)=0.15. Away from TNOM, explicit NS=2 changes JSW(T).
    for (temp, ns, expected) in [
        (37., "", 9.328031325735401e-14),
        (67., "", 9.95258137723896e-13),
        (67., "ns=2", 2.6678523024192804e-13),
        (67., "ns=1", 1.385290945465382e-11),
    ] {
        let c = spice(&format!("* sidewall\n.options gmin=1e-30\n.temp {temp}\nD1 a 0 dm pj=2\n.model dm D(is=0 jsw=3e-15 n=2 {ns} tnom=37 eg=.7 xti=3.5)"))?;
        let a = c.node("a").unwrap().0;
        let mut bias = c.initial();
        bias[a] = 0.15;
        relative(c.dc_residual(0., &bias)?[a], expected, 5e-6);
    }
    Ok(())
}

#[test]
fn sidewall_defaults_use_the_model_scope_in_dc_and_ac() -> Result<()> {
    let c = spice(
        "* local TNOM with and without a model override
        .options gmin=1e-30
        .subckt cell p q r
        .options tnom=57
        .model bottom D(is=1.64e-14)
        .model edge D(is=0 jsw=3.19e-14 n=1.6 cjp=1p)
        .model fixed D(is=0 jsw=3.19e-14 n=1.6 cjp=1p tnom=27)
        D1 p 0 bottom
        D2 q 0 edge pj=2
        D3 r 0 fixed pj=2
        .ends
        X1 a b c cell
        Va a 0 .55 AC 1
        Vb b 0 .552 AC 1
        Vc c 0 .552 AC 1",
    )?;
    let rows = ["va", "vb", "vc"].map(|name| c.branch(name).unwrap().0);
    // ngspice-47 OP with TNOM explicit on each card, NS left unset.
    let dc = c.dc(0., &Backend::Sparse)?;
    let currents = [
        4.286691855554776e-7,
        6.025177778563409e-10,
        3.959774313492428e-8,
    ];
    for (row, expected) in rows.into_iter().zip(currents) {
        relative(-dc[row], expected, 1e-5);
    }
    let frequencies: Vec<_> = (1..=40).map(|i| f64::from(i) * 1e3).collect();
    let sweep = |workers| {
        c.map_ac_frequencies(&frequencies, None, workers, &Backend::Sparse, |p| {
            rows.map(|row| (p.x[row].re.to_bits(), p.x[row].im.to_bits()))
        })
    };
    let serial = sweep(1)?;
    assert_eq!(serial, sweep(20)?);
    // At either nominal temperature the sidewall slope uses N at TEMP.
    let vt = 1.6 * 300.15 * (1.380649e-23 / 1.602176634e-19);
    for i in [1, 2] {
        relative(-f64::from_bits(serial[0][i].0), currents[i] / vt, 1e-5);
    }
    Ok(())
}

#[test]
fn linear_capacitance_and_potential_coefficients_use_model_tnom() -> Result<()> {
    for temp in [45., 65.] {
        let c = spice(&format!("* bottom and sidewall capacitance\n.temp {temp}\nV1 a 0 -.3 AC 1\nD1 a 0 dm pj=2\n.model dm D(tnom=45 tlevc=1 cjo=2p vj=.7 m=.5 cta=.01 tpb=.002 cjp=3p php=.9 mjsw=.3 ctp=.02 tphp=.003)"))?;
        let dt = temp - 45.;
        let cap = |c0, potential, m: f64, tc, tp| {
            let vj: f64 = potential - tp * dt;
            c0 * (1. + tc * dt) * (1. + 0.3 / vj).powf(-m)
        };
        let expected = cap(2e-12, 0.7, 0.5, 0.01, 0.002) + cap(6e-12, 0.9, 0.3, 0.02, 0.003);
        let row = c.branch("v1").unwrap().0;
        let y = c.map_ac_frequencies(&[1e3], None, 1, &Backend::Auto, |p| p.x[row])?[0];
        relative(-y.im / (TAU * 1e3), expected, 1e-12);
    }
    Ok(())
}

#[test]
fn flicker_and_high_injection_match_parallel_unit_diodes() -> Result<()> {
    let vt = 1.380649e-23 / 1.602176634e-19 * 300.15;
    for unit_current in [0.75e-18, 3e-18] {
        let bias = vt * (unit_current / 1e-18_f64).ln_1p();
        let ik = 0.75e-18;
        let corrected = if unit_current > 1e-18 {
            unit_current / (1. + (unit_current / ik).sqrt())
        } else {
            unit_current
        };
        for instances in ["D1 a 0 dm m=2", "D1 a 0 dm\nD2 a 0 dm"] {
            let c = spice(&format!("* parallel junctions\n.options gmin=0\nV1 a 0 {bias} AC 1\n{instances}\n.model dm D(is=1e-18 ik={ik} tt=1n kf=.25 af=1.5)"))?;
            let a = c.node("a").unwrap().0;
            let branch = c.branch("v1").unwrap();
            let mut x = c.initial();
            x[a] = bias;
            relative(c.dc_residual(0., &x)?[a], 2. * corrected, 1e-12);
            relative(c.charges(&x)?[a], 2. * corrected * 1e-9, 1e-12);
            let psd = c.noise_sweep(&[10.], (branch, zams_solve::GROUND), "v1", &Backend::Auto)?[0]
                .output_psd;
            let unit_psd = 2. * 1.602176634e-19 * corrected + 0.25 * corrected.powf(1.5) / 10.;
            relative(psd, 2. * unit_psd, 1e-12);
        }
    }
    Ok(())
}

#[test]
fn unit_area_standard_diode_preserves_is_sensitivity() -> Result<()> {
    for build in [spice, parse_netlist as fn(&str) -> Result<Circuit>] {
        for instance in ["area=1", "m=1", "area=1 m=1"] {
            let c = build(&format!(
                "* standard diode\n.options gmin=0\nV1 a 0 .2\nD1 a 0 dm {instance}\n.model dm D(is=1e-14)"
            ))?;
            let table = c.dc_sensitivity(
                (c.branch("v1").unwrap(), zams_solve::GROUND),
                &Backend::Auto,
            )?;
            let i = table
                .parameters
                .iter()
                .position(|(name, _)| name == "d1.is")
                .unwrap();
            relative(
                table.points[0].derivatives[i].re * 1e-14,
                table.points[0].output.re,
                1e-12,
            );
            assert!(table.points[0].output.re < 0.);
        }
    }
    Ok(())
}

#[test]
fn shared_junction_flicker_uses_total_unit_current() -> Result<()> {
    let noise = |model: &str, instances: &str, af: i32, kf: f64| -> Result<_> {
        let c = spice(&format!("* diode flicker\n.options gmin=0 reltol=1e-10\nI1 0 a 1m AC 1\n{instances}\n.model dm D(n=1 ns=1 {model} kf={kf} af={af})"))?;
        let output = (c.node("a").unwrap(), zams_solve::GROUND);
        let run =
            |workers| c.noise_sweep_with_workers(&[1., 10.], output, "i1", workers, &Backend::Auto);
        let serial = run(1)?;
        for (a, b) in serial.iter().zip(run(20)?) {
            assert_eq!(a.input_psd.to_bits(), b.input_psd.to_bits());
            assert_eq!(a.output_psd.to_bits(), b.output_psd.to_bits());
        }
        Ok(serial.into_iter().map(|p| p.input_psd).collect::<Vec<_>>())
    };
    let split = "is=1e-14 jsw=1e-9";
    let single = "D1 a 0 dm pj=10u";
    for (af, kf) in [(2, 1e-12), (1, 1e-12), (2, 0.)] {
        let combined = noise("is=2e-14 jsw=0", single, af, kf)?;
        let divided = noise(split, single, af, kf)?;
        let multiple = noise(split, "D1 a 0 dm pj=10u m=2", af, kf)?;
        let parallel = noise(split, "D1 a 0 dm pj=10u\nD2 a 0 dm pj=10u", af, kf)?;
        for (i, hz) in [1., 10.].into_iter().enumerate() {
            let shot = 2. * 1.602176634e-19 * 1e-3;
            relative(divided[i], combined[i], 1e-10);
            relative(divided[i], shot + kf * 1e-3_f64.powi(af) / hz, 1e-9);
            relative(multiple[i], parallel[i], 1e-10);
            relative(multiple[i], shot + 2. * kf * 5e-4_f64.powi(af) / hz, 1e-9);
        }
    }
    // Separate, identical 10-ohm paths have independent flicker sources.
    let series = noise("is=1e-14 jsw=1e-9 rs=10 rsw=100u", single, 2, 1e-12)?;
    let reference = noise("is=1e-14 rs=10", "D1 a 0 dm\nD2 a 0 dm", 2, 1e-12)?;
    for (a, b) in series.into_iter().zip(reference) {
        relative(a, b, 1e-10);
    }
    Ok(())
}

#[test]
fn zero_geometry_diode_is_open_without_losing_its_terminals() -> Result<()> {
    for geometry in ["0", "area=0", "area=0 pj=0", "area=0 pj=4u"] {
        let c = spice(&format!(
            "* empty junction followed by an active diode
.options gmin=1u
V1 d 0 1 AC 1
R1 d 0 1k
D1 d 0 dm {geometry}
.model dm d(is=1e-14 rs=2 cjo=1p tt=1n)
D2 b 0 db pj=1
.model db d(jsw=1e-14)"
        ))?;
        let d = c.node("d").unwrap();
        let branch = c.branch("v1").unwrap().0;
        let x = c.dc(0., &Backend::Sparse)?;
        assert_eq!(c.diode_anode(0), d);
        assert_eq!(c.diode_anode(1), c.node("b").unwrap());
        assert_eq!(x[branch], -1e-3);
        let caps = c.diode_caps(0, &x)?;
        assert_eq!(caps.nodes, [d, zams_solve::GROUND]);
        assert_eq!(caps.c, [0.; 4]);
        let y = c.map_ac_frequencies(&[1e6], None, 1, &Backend::Sparse, |p| p.x[branch])?[0];
        assert_eq!((y.re, y.im), (-1e-3, 0.));
    }
    let c = spice(
        "* SKY130-style MOS junction
.subckt fet d s ad=0 pd=0
R1 d s 1k
D1 s d dm area='ad/2' pj='pd/2'
.model dm d is=1e-14 jsw=1e-12
.ends
Vd d 0 1
X1 d 0 fet",
    )?;
    assert_eq!(c.dc(0., &Backend::Auto)?[c.branch("vd").unwrap().0], -1e-3);
    Ok(())
}

#[test]
fn zero_area_opens_shared_series_path_but_keeps_independent_sidewall() -> Result<()> {
    for build in [spice, parse_netlist as fn(&str) -> Result<Circuit>] {
        let sample = |area, params| -> Result<_> {
            let c = build(&format!("* sidewall\n.options gmin=0\nV1 a 0 0.2 AC 1\nD1 a 0 dm area={area} pj=1\n.model dm D(is=1f jsw=1n cjp=2p {params})"))?;
            let row = c.branch("v1").unwrap().0;
            let i = -c.dc(0., &Backend::Auto)?[row];
            let y = c.map_ac_frequencies(&[1e6], None, 1, &Backend::Auto, |p| p.x[row])?[0];
            Ok((i, y.abs()))
        };
        let near = sample(1e-9, "rs=10")?;
        assert!(near.0 > 0. && near.0 <= 2.1e-11);
        let tiny = sample(1e-15, "rs=10")?;
        assert!(tiny.0.abs() < 1e-16 && tiny.1 < 1e-15);
        assert_eq!(sample(0., "rs=10")?, (0., 0.));
        for area in [0., 1e-15] {
            let direct = sample(area, "rs=0")?;
            assert!(direct.0 > 1e-6 && direct.1 > 1e-5);
            let independent = sample(area, "rs=10 rsw=0")?;
            relative(independent.0, direct.0, 1e-12);
            relative(independent.1, direct.1, 1e-12);
            let separate = sample(area, "rs=10 rsw=1000")?;
            assert!(separate.0 > 0. && separate.0 < direct.0);
        }
    }
    Ok(())
}

#[test]
fn breakdown_only_diode_clamps_without_saturation_current() -> Result<()> {
    for level in ["", "level=1", "level=3"] {
        let c = spice(&format!(
            "* breakdown only
.temp 27
.options tnom=27 gmin=1e-30
V1 in 0 6.1 AC 1
R1 in out 1k
D1 0 out dz
.model dz D({level} is=0 bv=5.1 ibv=1m)"
        ))?;
        let out = c.node("out").unwrap().0;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let dc = c.dc(0., &Backend::Sparse)?[out];
            relative(dc, 5.1, 1e-9);
            let ac =
                c.map_ac_frequencies(&[1e3], None, workers, &Backend::Sparse, |p| p.x[out])?[0];
            // At BV the differential resistance is VT / IBV.
            let vt = 8.617333262e-5 * 300.15;
            relative(ac.re, vt / (1. + vt), 1e-5);
            Ok((dc.to_bits(), ac.re.to_bits(), ac.im.to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn zero_saturation_junction_capacitance_uses_default_level_one() -> Result<()> {
    for build in [spice, parse_netlist as fn(&str) -> Result<Circuit>] {
        let response = |level: &str| -> Result<_> {
            let c = build(&format!(
                "* junction capacitor
V1 in 0 6.1 AC 1
R1 in out 1k
D1 0 out dz
.model dz D({level} is=0 cjo=1p)"
            ))?;
            let out = c.node("out").unwrap().0;
            let dc = c.dc(0., &Backend::Auto)?[out];
            let ac = c.map_ac_frequencies(&[1e8], None, 1, &Backend::Auto, |p| p.x[out])?[0];
            relative(dc, 6.1, 1e-8);
            assert!(ac.im < 0.);
            Ok((dc, ac))
        };
        assert_eq!(response("")?, response("level=1")?);
    }
    Ok(())
}

#[test]
fn sidewall_diffusion_follows_intrinsic_current_with_or_without_rsw() -> Result<()> {
    // ngspice at 0.7 V and 10 MHz, TT=10 ns. Only the sidewall conducts.
    let check = |level, area, rsw, r: f64| -> Result<()> {
        let c = spice(&format!("* diffusion\n.options gmin=0 reltol=1e-10\nV1 a 0 .7 AC 1\nD1 a 0 dm area={area} pj=1\n.model dm D(level={level} is=0 jsw=1e-14 tt=10n {rsw})"))?;
        let row = c.branch("v1").unwrap().0;
        let dc = c.dc(0., &Backend::Sparse)?;
        let vt = 1.380649e-23 / 1.602176634e-19 * 300.15;
        let g = (1e-14 - dc[row]) / vt;
        let b = TAU * 1e7 * 1e-8 * g;
        let denom = (1. + r * g).powi(2) + (r * b).powi(2);
        let run = |workers| {
            c.map_ac_frequencies(&[1e7; 20], None, workers, &Backend::Sparse, |p| {
                [p.x[row].re.to_bits(), p.x[row].im.to_bits()]
            })
        };
        let serial = run(1)?;
        assert_eq!(serial, run(20)?);
        let [re, im] = serial[0].map(f64::from_bits);
        relative(-re, (g + r * (g * g + b * b)) / denom, 1e-9);
        relative(-im, b / denom, 1e-9);
        if r == 0. {
            relative(re, -0.2192, 5e-4);
            relative(im, -0.1377, 5e-4);
        }
        Ok(())
    };
    for (rsw, r) in [("", 0.), ("rsw=0", 0.), ("rsw=4", 4.)] {
        check(1, 1, rsw, r)?;
        check(3, 0, rsw, r)?;
    }
    Ok(())
}

#[test]
fn level_one_and_geometry_preserve_model_card_sensitivities() -> Result<()> {
    use zams_solve::{DcMismatchAxis, DcMismatchParameter, GROUND};
    for (level, geometry, area) in [
        ("level=1", "", 1.),
        ("", "area=2", 2.),
        ("", "m=2", 2.),
        ("level=1", "area=2 m=3", 6.),
    ] {
        let c = spice(&format!("* sensitivity\n.options gmin=0\nV1 a 0 .5 AC 1\nD1 a 0 dm {geometry}\n.model dm D({level} is=1p cjo=3p)"))?;
        let output = (c.branch("v1").unwrap(), GROUND);
        let vt = 1.380649e-23 / 1.602176634e-19 * 300.15;
        let expected = -area * (0.5_f64 / vt).exp_m1();
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let table = c.dc_sensitivity(output, &Backend::Sparse)?;
            let i = table
                .parameters
                .iter()
                .position(|(name, _)| name == "d1.is")
                .unwrap();
            assert_eq!(table.parameters[i].1, 1e-12);
            let derivative = table.points[0].derivatives[i].re;
            relative(derivative, expected, 1e-12);
            let axis = DcMismatchAxis {
                parameter: DcMismatchParameter::Primitive("d1.is".into()),
                sigma: 1e-14,
            };
            let result = c.dc_mismatch(output, &[axis], None, &Backend::Sparse)?;
            assert_eq!(result.axes[0].nominal, 1e-12);
            relative(result.axes[0].derivative, expected, 1e-12);
            let ac = c.ac_sensitivity(&[1e6], output, &Backend::Sparse)?;
            let j = ac
                .parameters
                .iter()
                .position(|(name, _)| name == "d1.cjo")
                .unwrap();
            assert_eq!(ac.parameters[j].1, 3e-12);
            let slope = ac.points[0].derivatives[j].im;
            relative(slope, -TAU * 1e6 * area * 2_f64.sqrt(), 1e-12);
            Ok([derivative, result.axes[0].derivative, slope].map(f64::to_bits))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn multiplied_reverse_leakage_includes_series_and_bias_derivatives() -> Result<()> {
    let build = |rs| {
        spice(&format!(
            "* reverse continuation
.options gmin=0 reltol=1e-12 abstol=1e-18
V1 a 0 -.12 AC 1
D1 a 0 dm area=2 m=3
.model dm D(level=1 is=1u rs={rs})"
        ))
    };
    let c = build(12000.)?;
    let branch = c.branch("v1").unwrap();
    let output = (branch, zams_solve::GROUND);
    let dc = c.dc_sensitivity(output, &Backend::Sparse)?;
    let ac = c.ac_sensitivity(&[1e3], output, &Backend::Sparse)?;
    let sample = |rs| -> Result<_> {
        let c = build(rs)?;
        let i = c.dc(0., &Backend::Sparse)?[branch.0];
        let y = c.map_ac_frequencies(&[1e3], None, 1, &Backend::Sparse, |p| p.x[branch.0].re)?[0];
        Ok([i, y])
    };
    let hi = sample(12001.)?;
    let lo = sample(11999.)?;
    for (i, table) in [dc, ac].iter().enumerate() {
        let j = table
            .parameters
            .iter()
            .position(|(name, _)| name == "d1.rs")
            .unwrap();
        assert_eq!(table.parameters[j].1, 12000.);
        relative(
            table.points[0].derivatives[j].re,
            (hi[i] - lo[i]) / 2.,
            1e-6,
        );
    }
    Ok(())
}

#[test]
fn local_temperature_tracks_current_charge_and_series_noise_at_one_and_twenty_workers() -> Result<()>
{
    for build in [spice, parse_netlist as fn(&str) -> Result<Circuit>] {
        for (model, geometry) in [
            ("rs=10", ""),
            ("level=1 rs=20", "area=2"),
            (
                "level=3 rs=10 trs=.01 jsw=1p rsw=8 cjp=3p tlevc=1 cta=.002 ctp=.003",
                "pj=2",
            ),
        ] {
            let run = |ambient, local: &str, workers| -> Result<_> {
                let c = build(&format!(
                    "* junctions
                    .options gmin=0 temp={ambient}
                    I1 0 a 10u ac 1
                    D1 a 0 dj {geometry} {local}
                    .model dj d(tnom=27 is=1p cjo=1p vj=.9 tt=1n kf=1e-14 af=1.5 {model})"
                ))?;
                c.set_osdi_workers(workers);
                let a = c.node("a").unwrap();
                let x = c.dc(0., &Backend::Auto)?;
                let q = c.charges(&x)?;
                let j = c.diode_anode(0);
                let cap = c.ac_jacobians(0., &x)?.1.get(j.0, j.0);
                assert!(q[j.0] > 0. && cap > 0.);
                let white: Vec<_> = c.diode_white_noise(0, &x).map(|s| s.2).collect();
                let rs = if geometry == "pj=2" { 13. } else { 10. };
                relative(white[0], 4. * 1.380649e-23 * 330.15 / rs, 1e-14);
                let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e3).collect();
                let sweep = c.noise_sweep_with_workers(
                    &grid,
                    (a, zams_solve::GROUND),
                    "i1",
                    workers,
                    &Backend::Auto,
                )?;
                Ok(x.into_iter()
                    .chain(q)
                    .chain([cap])
                    .chain(white)
                    .chain(sweep.into_iter().flat_map(|p| [p.input_psd, p.output_psd]))
                    .map(f64::to_bits)
                    .collect::<Vec<_>>())
            };
            let reference = run(57, "", 1)?;
            for local in ["dtemp=30", "temp=57 dtemp=20"] {
                for workers in [1, 20] {
                    assert_eq!(run(27, local, workers)?, reference, "{model} {local}");
                }
            }
        }
    }
    Ok(())
}

#[test]
fn local_diode_temperature_is_private_and_checked_before_stamping() -> Result<()> {
    for build in [spice, parse_netlist as fn(&str) -> Result<Circuit>] {
        let deck = |local: &str| {
            build(&format!(
                "* temperature
            .temp 27
            V1 a 0 .4
            V2 b 0 .4
            D1 a 0 dj {local}
            D2 b 0 dj
            .model dj d(is=1e-14 tnom=27)"
            ))
        };
        let c = deck("temp=57 dtemp=20")?;
        let x = c.dc(0., &Backend::Auto)?;
        // ngspice-47, TEMP overrides DTEMP.
        relative(-x[c.branch("v1").unwrap().0], 8.38975e-7, 1e-5);
        assert!(x[c.branch("v2").unwrap().0].abs() < 1e-7);
        for bad in ["temp=-273.15", "dtemp=-301"] {
            let err = deck(bad).unwrap_err().to_string();
            assert!(err.contains("temperature"), "{err}");
        }
    }
    Ok(())
}

#[test]
fn issue_2194_reverse_current_cannot_bypass_bottom_series_resistance() -> Result<()> {
    // ngspice-47, tightened tolerances to resolve the millivolt onset shift.
    for (rsw, current, expected, forward) in [
        ("rsw=12k", "1m", 23.6418952, 3.608443),
        ("rsw=12k", "100u", 11.13594, 3.608443),
        ("", "1m", 23.6391764, 14.808723),
    ] {
        let c = spice(&format!("* IHP isolbox edge
D1 0 a dm area=3.6 pj=3.6
D2 0 b dm area=3.6 pj=0
D3 c 0 dm area=3.6 pj=3.6
I1 0 a {current}
I2 0 b {current}
I3 0 c 1m
.model dm d level=3 tnom=27 is=3.89e-20 n=1.01 jsw=7.239e-20 ns=1 bv=9.7 ibv=1e-12 nbv=.1 rs=50k {rsw}
.options gmin=1e-30 reltol=1e-10 abstol=1e-16"))?;
        let x = c.dc(0., &Backend::Auto)?;
        let v = |name| x[c.node(name).unwrap().0];
        relative(v("a"), expected, 1e-6);
        relative(
            v("b"),
            if current == "1m" {
                23.6391764
            } else {
                11.13322
            },
            1e-6,
        );
        relative(v("c"), forward, 1e-6);
    }
    Ok(())
}
