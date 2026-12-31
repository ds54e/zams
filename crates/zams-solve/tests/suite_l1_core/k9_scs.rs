//! End-to-end dialect parity. Compare every MNA unknown (including branch
//! currents) at bias and at common physical times through both pulse edges.
use zams_solve::{linear::Backend, parse_spice_str, Simulator};

const SPICE: &str = "SPICE reference
Vdrive in 0 PULSE(0.1 0.8 1n 1n 1n 5n 10n)
.options reltol=2e-5
.tran 0.5n 16n 0 0.25n
";
const SPECTRE: &str = "// title-free Spectre input
simulator lang=spectre
drive (in 0) vsource type=pulse val0=0.1 val1=0.8 delay=1n rise=1n fall=1n width=5n period=10n
simulatorOptions options reltol=2e-5
transient tran stop=16n maxstep=0.25n step=0.5n
";

fn compare(sp: &str, scs: &str) {
    let reference = parse_spice_str(&format!("{SPICE}{sp}"), None).unwrap();
    let actual = parse_spice_str(&format!("{SPECTRE}{scs}"), None).unwrap();
    assert_eq!(reference.tran, actual.tran);
    let config = reference.transient_config().unwrap();
    let actual_config = actual.transient_config().unwrap();
    assert_eq!(actual_config.rtol, config.rtol);
    assert_eq!(actual_config.max_step, config.max_step);
    let reltol = config.rtol;

    assert_eq!(reference.elements().len(), actual.elements().len());
    for (a, b) in reference.elements().iter().zip(actual.elements()) {
        assert_eq!((a.kind, &a.nodes), (b.kind, &b.nodes));
    }
    // Both decks use only built-in devices.
    let a = unsafe { reference.build_circuit() }.unwrap();
    let b = unsafe { actual.build_circuit() }.unwrap();
    let out = b.node("out").unwrap();
    assert_eq!(a.node("out"), Some(out));
    // The two dialects use different instance names. Match branch
    // unknowns by corresponding devices, including the drive itself.
    let mut rows: Vec<_> = (0..a.initial().len()).collect();
    for (spice, spectre) in reference.elements().iter().zip(actual.elements()) {
        match (a.branch(&spice.name), b.branch(&spectre.name)) {
            (Some(i), Some(j)) => rows[i.0] = j.0,
            (None, None) => (),
            _ => panic!("unmatched branch {}", spice.name),
        }
    }
    assert_eq!(
        rows[a.branch("vdrive").unwrap().0],
        b.branch("drive").unwrap().0
    );
    let mut permutation = rows.clone();
    permutation.sort_unstable();
    assert!(permutation.into_iter().eq(0..rows.len()));
    let dc = a.dc(0., &Backend::Auto).unwrap();
    let bias = b.dc(0., &Backend::Auto).unwrap();
    assert_eq!(dc.len(), bias.len());
    for (i, (a, b)) in dc.iter().zip(rows.iter().map(|&i| &bias[i])).enumerate() {
        assert!((a - b).abs() <= 1e-9, "DC unknown {i}: {a} != {b}");
    }
    let mut a = Simulator::new(a, config, vec![], true).unwrap();
    let mut b = Simulator::new(b, actual_config, vec![], true).unwrap();
    let mut excursion = 0.0_f64;
    for sample in 1..=32 {
        let t = f64::from(sample) * 0.5e-9;
        a.advance(t).unwrap();
        b.advance(t).unwrap();
        for (i, (a, b)) in a.x.iter().zip(rows.iter().map(|&i| &b.x[i])).enumerate() {
            assert!(
                (a - b).abs() <= reltol * a.abs().max(b.abs()),
                "transient unknown {i} at {t}: {a} != {b}"
            );
        }
        excursion = excursion.max((b.voltage(out) - bias[out.0]).abs());
    }
    assert!(excursion > 1e-6, "output never responded to drive");
}

macro_rules! pair {
    ($name:ident, $sp:literal, $scs:literal) => {
        #[test]
        fn $name() {
            compare($sp, $scs);
        }
    };
}

pair!(
    divider,
    "R1 in out 1k\nR2 out 0 2k",
    "top (in out) resistor r=1k\nbottom (out 0) resistor r=2k"
);
pair!(bridge,
    "R1 in out 1k\nR2 out 0 1k\nR3 in mid 2k\nR4 mid 0 3k\nR5 mid out 4k",
    "a (in out) resistor r=1k\nb (out 0) resistor r=1k\nc (in mid) resistor r=2k\nd (mid 0) resistor r=3k\ne (mid out) resistor r=4k");
pair!(
    current_bias,
    "R1 in out 1k\nI1 0 out 200u",
    "R1 (in out) resistor r=1k\nbias (0 out) isource type=dc dc=200u"
);
pair!(
    series_battery,
    "V2 out in 0.25\nRload out 0 1k",
    "offset (out in) vsource dc=.25\nload (out 0) resistor r=1k"
);
pair!(
    rc_lowpass,
    "R1 in out 2k\nC1 out 0 1p",
    "r (in out) resistor r=2k\nx (out 0) capacitor c=1p"
);
pair!(
    rc_highpass,
    "C1 in out 1p\nR1 out 0 2k",
    "cap (in out) capacitor c=1p\nr (out 0) resistor r=2k"
);
pair!(
    rl_lowpass,
    "L1 in out 2u\nR1 out 0 1k",
    "coil (in out) inductor l=2u\nload (out 0) resistor r=1k"
);
pair!(
    rl_highpass,
    "R1 in out 1k\nL1 out 0 2u",
    "series (in out) resistor r=1k\ncoil (out 0) inductor l=2u"
);
pair!(
    series_rlc,
    "L1 in a 1u\nR1 a out 2k\nC1 out 0 2p",
    "l (in a) inductor l=1u\nr (a out) resistor r=2k\nc (out 0) capacitor c=2p"
);
pair!(rc_ladder,
    "R1 in a 1k\nR2 a out 2k\nC1 a 0 1p\nC2 out 0 .5p",
    "r1 (in a) resistor r=1k\nr2 (a out) resistor r=2k\nc1 (a 0) capacitor c=1p\nc2 (out 0) capacitor c=.5p");
pair!(capacitive_feedthrough,
    "R1 in out 4k\nC1 in out .5p\nC2 out 0 2p\nR2 out 0 20k",
    "r (in out) resistor r=4k\ncf (in out) capacitor c=.5p\ncl (out 0) capacitor c=2p\nrl (out 0) resistor r=20k");
pair!(
    diode_clamp,
    "R1 in out 2k\nD1 out 0 limiter\n.model limiter D (IS=2e-14 N=1.1)",
    "r (in out) resistor r=2k\nlimit (out 0) limiter\nmodel limiter diode (is=2e-14 n=1.1)"
);
pair!(diode_detector,
    ".model rect D (IS=1e-13)\nD1 in out rect\nR1 out 0 2k\nC1 out 0 1p",
    "model rect diode is=1e-13\ndetect (in out) rect\nr (out 0) resistor r=2k\nc (out 0) capacitor c=1p");
pair!(scoped_model,
    ".subckt clamp a b\n.param nlocal=1.3\n.model lim D (n=nlocal)\nD1 a b lim\n.ends\nX1 in out clamp\nR1 out 0 1k",
    "subckt clamp (a b)\nparameters nlocal=1.3\nmodel lim diode n=nlocal\njunction (a b) lim\nends clamp\nX1 (in out) clamp\nload (out 0) resistor r=1k");
pair!(
    scale_factors,
    "R1 in out 2meg\nR2 out 0 1meg\nI1 out 0 1n",
    "r1 (in out) resistor r=2MOhm\nr2 (out 0) resistor r=(1M / 1m)*1m\nbias (out 0) isource dc=1n"
);
pair!(forward_parameters,
    ".param unit={total/2} total=4k\nR1 in out {unit+1k}\nR2 out 0 total",
    "parameters unit=(total / 2) total=4k\nr (in out) resistor r=unit + 1k\nload (out 0) resistor r=total");
pair!(instance_overrides,
    "X1 in a leg ratio=2\nX2 a out leg\n.subckt leg p q ratio=3\nR1 p q {ratio*1k}\n.ends\nRload out 0 1k",
    "X1 (in a) leg ratio=2\nX2 (a out) leg\nsubckt leg p q\nparameters ratio=3\nr (p q) resistor r=ratio*1k\nends\nload (out 0) resistor r=1k");
pair!(nested_global,
    ".global rail\nVrail rail 0 .2\nX1 in out cell\n.subckt cell p q\nXinner p q leaf\n.subckt leaf a b\nR1 a b 1k\nR2 b rail 1k\n.ends\n.ends",
    "global 0 rail\nrailSrc (rail 0) vsource dc=.2\nX1 (in out) cell\nsubckt cell (p q)\nXinner (p q) leaf\nsubckt leaf (a b)\nr1 (a b) resistor r=1k\nr2 (b rail) resistor r=1k\nends leaf\nends cell");
pair!(pulse_current,
    "R1 in out 1k\nI1 0 out pulse(0 1m 2n .5n .5n 2n 8n)",
    "r (in out) resistor r=1k\nstim (0 out) isource type=pulse val1=1m val0=0 delay=2n rise=.5n fall=.5n width=2n period=8n");
pair!(
    sine_superposition,
    "R1 in out 1k\nI1 0 out sin(50u 100u 100meg)",
    "r (in out) resistor r=1k\nstim (0 out) isource type=sine sinedc=50u ampl=100u freq=100M"
);

#[test]
fn spectre_rejects_named_ground_at_the_first_global_even_after_use() {
    for name in ["vss!", "gnd", "GND"] {
        let src = format!(
            "simulator lang=spectre
drive (out {name}) vsource dc=1
global {name} 0
global 0 rail"
        );
        let err = parse_spice_str(&src, None).unwrap_err().to_string();
        assert!(
            err.contains("<input>:3:") && err.contains("ground") && err.contains(name),
            "{err}"
        );
    }
}

#[test]
fn spectre_rejects_ordinary_gnd_nets_at_their_source() {
    for (body, line, name) in [
        ("load (out gnd) resistor r=1k", 2, "gnd"),
        ("global 0 GND", 2, "GND"),
        ("global 0\ncall (GnD) cell\nsubckt cell p\nends", 3, "GnD"),
        ("subckt cell p\nload (p Gnd) resistor r=1k\nends", 3, "Gnd"),
    ] {
        let src = format!("simulator lang=spectre\n{body}");
        let err = parse_spice_str(&src, None).unwrap_err().to_string();
        assert!(
            err.contains(&format!("<input>:{line}:"))
                && err.contains("ground")
                && err.contains(name),
            "{err}"
        );
    }
}

#[test]
fn adjacent_calls_with_identical_arguments_use_their_own_language() {
    let text = "simulator lang=spectre
parameters a=2
subckt cell (p) a=1 b=1
load (p 0) resistor r=10*a+b
ends cell
u1 (left) cell a=3 b=a m=a
simulator lang=spice
X2 right cell a=3 b=a m=a
simulator lang=spectre
u3 (last) cell a=3 b=a m=a";
    let deck = parse_spice_str(text, None).unwrap();
    let values: Vec<_> = deck.elements().iter().map(|r| &r.args[0]).collect();
    // Both b and the copy count m read 2 in Spectre and 3 in SPICE.
    assert_eq!(values, ["16", "11", "16"]);
    let err = parse_spice_str(&text.replace("parameters a=2", ""), None).unwrap_err();
    assert!(err.to_string().contains("undefined parameter a"), "{err}");
}

#[test]
fn spectre_gnd_formal_binds_through_nested_calls_and_primitives() {
    let src = "simulator lang=spectre
parameters offset=-0.0
drive (rail 0) vsource dc=1
top (out) divider
subckt divider (gnd)
upper (rail gnd) resistor r=1k
bottom (gnd) leg
ends divider
subckt leg (gnd)
lower (gnd 0) resistor r=1k
ends leg
global 0
global rail";
    let template = zams_solve::SpiceTemplate::spectre(
        src,
        "<input>".as_ref(),
        ".".as_ref(),
        &mut Default::default(),
    )
    .unwrap()
    .unwrap();
    for deck in [template.point(0).unwrap(), template.point_flat(0).unwrap()] {
        assert_eq!(deck.parameters["offset"].to_bits(), (-0.0_f64).to_bits());
        assert_eq!(deck.elements()[1].nodes, ["rail", "out"]);
        assert_eq!(deck.elements()[2].nodes, ["out", "0"]);
    }
    let circuit = zams_solve::parse_netlist(src).unwrap();
    let solve = |workers| {
        circuit.set_osdi_workers(workers);
        let x = circuit.dc(0., &Backend::Auto).unwrap();
        assert_eq!(x[circuit.node("out").unwrap().0], 0.5);
        x.into_iter().map(f64::to_bits).collect::<Vec<_>>()
    };
    assert_eq!(solve(1), solve(20));
}

#[test]
fn spice_gnd_alias_and_global_do_not_select_a_spectre_ground() {
    let spice = ".GLOBAL rail
V1 rail GND 1
X1 out cell
.subckt cell gnd
R1 rail gnd 1k
.ends";
    for header in [
        "native SPICE",
        "simulator lang=spectre\nsimulator lang=spice",
    ] {
        let deck = parse_spice_str(&format!("{header}\n{spice}"), None).unwrap();
        assert_eq!(deck.elements().len(), 2);
        for element in deck.elements() {
            assert_eq!(element.nodes, ["rail", "0"]);
        }
    }

    let src = format!("{spice}\nsimulator lang=spectre\nglobal vss!");
    let err = parse_spice_str(&format!("simulator lang=spice\n{src}"), None)
        .unwrap_err()
        .to_string();
    assert!(err.contains("<input>:9:") && err.contains("vss!"), "{err}");
}

#[test]
fn mixed_subcircuit_resolves_gnd_by_card_language() {
    let src = "simulator lang=spectre
subckt cell (GND)
upper (rail GND) resistor r=1k
simulator lang=spice
Rlower rail GND 1k
simulator lang=spectre
ends cell
call (out) cell
global 0 rail";
    let deck = parse_spice_str(src, None).unwrap();
    assert_eq!(deck.elements()[0].nodes, ["rail", "out"]);
    assert_eq!(deck.elements()[1].nodes, ["rail", "0"]);
}

#[test]
fn pwl_at_the_circuit_entry_point() {
    let c = zams_solve::parse_netlist("simulator lang=spectre\nfeed (out 0) vsource type=pwl wave=[0 0 1ns 2V 2ns 0]\nload (out 0) resistor r=1kOhm").unwrap();
    let out = c.node("out").unwrap();
    let mut sim = Simulator::new(c, Default::default(), vec![], true).unwrap();
    sim.advance(0.5e-9).unwrap();
    assert!((sim.voltage(out) - 1.).abs() < 1e-9);
}

#[test]
fn malformed_instance_overrides_and_case_distinct_nets_are_located() {
    for (body, line, detail) in [
        ("subckt cell p n\nparameters gain=1\nr (p n) resistor r=gain\nends\ncall (a 0) cell typo=2", 6, "typo"),
        ("parameters Rval=1k\nparameters rval=2k", 3, "case-distinct"),
        ("parameters x=2^3", 2, "XOR"),
        ("fine tran stop=2n step=1n\nslow tran stop=4n step=2n", 3, "duplicate tran"),
        ("r (a A) resistor r=1", 2, "case-distinct"),
        ("subckt cell p\nends cell\nI0 (a b) cell", 4, "port count"),
        ("subckt cell p", 2, "missing ends"),
        ("v (p 0) vsource type=pwl wave=[0 1 2]", 2, "pairs"),
    ] {
        let err = parse_spice_str(&format!("simulator lang=spectre\n{body}"), None).unwrap_err().to_string();
        assert!(err.contains(&format!("<input>:{line}:")) && err.contains(detail), "{err}");
    }
}

pair!(mixed_languages_and_length_units,
    "R1 in out 130\nR2 out 0 1k",
    "parameters w=1um l=130nm\nsimulator lang=spice\nR1 in out {1k*l/w} ; ratio\nsimulator lang=spectre\nr2 (out 0) resistor r=1k");

pair!(spectre_call_to_spice_subcircuit,
    "Xload in out cell\n.subckt cell p n\nR1 p n 2k\n.ends\nR2 out 0 1k",
    "load (in out) cell\nsimulator lang=spice\n.SUBCKT Cell p n\nRcell p n\n+ 2k\n.ENDS CELL\nsimulator lang=spectre\nr2 (out 0) resistor r=1k");

#[test]
fn mixed_spice_skips_files_in_inactive_nested_branches() {
    let src = "simulator lang=spectre\nload (out 0) resistor r=1k\nsimulator lang=spice\n.if 0\n.if undefined\n.include missing.inc\n.endif\n.else\nV1 out 0 1\n.endif";
    let deck = parse_spice_str(src, None).unwrap();
    assert_eq!(deck.elements().len(), 2);
}

#[test]
fn elseif_selects_only_the_first_matching_branch() {
    for (first, second, expected) in [(1, 1, 1.), (0, 1, 2.), (0, 0, 3.)] {
        let src = format!(
            "simulator lang=spectre
load (out 0) resistor r=1k
simulator lang=spice
.if {first}
V1 out 0 1
.elseif {second}
V2 out 0 2
.elseif 0
.include absent.inc
.else
V3 out 0 3
.endif
.if 0
.if undefined
.elseif undefined
.else
.include absent.inc
.endif
.endif"
        );
        let c = zams_solve::parse_netlist(&src).unwrap();
        assert_eq!(
            c.dc(0., &zams_solve::linear::Backend::Sparse).unwrap()[c.node("out").unwrap().0],
            expected
        );
    }
}

#[test]
fn declared_diode_master_precedes_primitive_even_before_declaration() {
    let input = "simulator lang=spectre
        drive (a 0) vsource dc=0.2
        top (a 0) diode
        subckt nested (p)
        local (p 0) diode
        model diode diode is=3p n=1.2
        ends nested
        child (a) nested
        model diode diode is=1p";
    let deck = parse_spice_str(input, None).unwrap();
    assert_eq!(deck.elements()[1].args, ["diode"]);
    assert_eq!(deck.elements()[2].args, ["child.diode"]);
    let reference = parse_spice_str("* explicit\nVdrive a 0 .2\nD1 a 0 dtop\nD2 a 0 dlocal\n.model dtop d(is=1p)\n.model dlocal d(is=3p n=1.2)", None).unwrap();
    let expected = unsafe { reference.build_circuit().unwrap() }
        .dc(0., &Backend::Auto)
        .unwrap();
    for c in [
        unsafe { deck.build_circuit().unwrap() },
        zams_solve::parse_netlist(input).unwrap(),
    ] {
        assert_eq!(c.dc(0., &Backend::Auto).unwrap(), expected);
    }
    let primitive = parse_spice_str("simulator lang=spectre\nj (a 0) diode", None).unwrap();
    assert!(primitive.elements()[0].args.is_empty());
}

#[test]
fn spectre_rejects_digits_after_a_scale_or_unit() {
    for body in [
        "r (p 0) resistor r=4k7",
        "parameters gain=(1+2M3)*4",
        "r (p 0) resistor r=1k.5",
        "c (p 0) capacitor c=1e2pF3",
        "v (p 0) vsource type=pwl wave=[0 0 1n5 1]",
    ] {
        let message = parse_spice_str(&format!("simulator lang=spectre\n{body}"), None)
            .unwrap_err()
            .to_string();
        assert!(
            message.contains("<input>:2:") && message.contains("invalid Spectre number"),
            "{message}"
        );
    }
}

pair!(
    scaled_numbers_and_identifier_digits,
    "R1 in out 4700\nR2 out 0 2500",
    "parameters r4k7=4.7kOhm\nr1 (in out) resistor r=r4k7\nr2 (out 0) resistor r=1e0k+1.5k"
);

#[test]
fn dc_keyword_parameters_remain_expressions_without_ac_excitation() {
    for name in ["ac", "dc", "pulse", "pwl", "sin", "exp", "sffm", "am"] {
        let text = format!(
            "simulator lang=spectre
parameters {name}=0.25
bias (v 0) vsource dc={name}
feed (0 i) isource type=dc dc={name} + 0.5
load (i 0) resistor r=2"
        );
        let c = zams_solve::parse_netlist(&text).unwrap();
        let v = c.node("v").unwrap().0;
        let i = c.node("i").unwrap().0;
        let x = c.dc(0., &Backend::Auto).unwrap();
        assert_eq!((x[v], x[i]), (0.25, 1.5), "{name}");
        assert!(matches!(
            c.map_ac_frequencies(&[1e3], None, 1, &Backend::Auto, |p| p),
            Err(zams_solve::api::AmsError::ProtocolViolation(msg)) if msg.contains("nonzero AC excitation")
        ));

        // Drive an isolated node so the AC solve can also verify that neither
        // DC expression introduced a phasor on its own terminal.
        let driven = format!("{text}\ntest (isolated 0) vsource dc=0 mag=1");
        let c = zams_solve::parse_netlist(&driven).unwrap();
        let v = c.node("v").unwrap().0;
        let i = c.node("i").unwrap().0;
        let ac = c
            .map_ac_frequencies(&[1e3], None, 1, &Backend::Auto, |p| (p.x[v], p.x[i]))
            .unwrap();
        assert_eq!(ac[0], Default::default(), "{name}");
    }
}

#[test]
fn bare_diode_uses_the_nominal_thermal_voltage() {
    let current = |master: &str, temp: i32, tnom: i32| {
        let c = zams_solve::parse_netlist(&format!(
            "simulator lang=spectre\nopts options temp={temp} tnom={tnom}\nvs (a 0) vsource dc=0.5\nd1 (a 0) {master}\nmodel md diode"
        )).unwrap();
        let read = |workers| {
            c.set_osdi_workers(workers);
            -c.dc(0., &Backend::Auto).unwrap()[c.branch("vs").unwrap().0]
        };
        let serial = read(1);
        assert_eq!(serial.to_bits(), read(20).to_bits());
        serial
    };
    for (temp, tnom) in [(125, 125), (75, 27), (27, 27)] {
        assert_eq!(current("diode", temp, tnom), current("md", temp, tnom));
    }
    assert!((current("diode", 125, 125) - 21.3e-9).abs() < 0.1e-9);
}

#[test]
fn continued_product_is_part_of_the_spectre_parameter() {
    let deck = parse_spice_str(
        r"simulator lang=spectre
* ordinary comment
parameters base=2k total=base \
    * 3
* another comment
load (p 0) resistor r=total",
        None,
    )
    .unwrap();
    assert_eq!(deck.elements()[0].args, ["6000"]);
}

#[test]
fn pwl_vector_preserves_spaced_expressions_and_ac_excitation() {
    for source in [
        "drive (out 0) vsource type=pwl wave=[0,0,dt + dt, peak * 2, 3 * dt, - 1] mag=peak + 1 phase=90",
        "drive (out 0) vsource mag=2.5 phase=90 type=pwl wave=[0 0 (dt + dt) (peak * 2) 3 * dt -1]",
        // Mixed-language front ends can lower AC and wrap each vector fragment.
        "simulator lang=spice\nVdrive out 0 PWL({0,0,} {(dt} {+} {dt),} {peak} {*} {2,3} {*} {dt,-1}) AC 2.5 90",
    ] {
        let deck = parse_spice_str(
            &format!("simulator lang=spectre
parameters dt=1n peak=1.5
{source}
simulator lang=spectre
load (out 0) resistor r=1k"),
            None,
        ).unwrap();
        assert_eq!(deck.ac_polar(0), Some((2.5, 90.)));
        // Only a voltage source and resistor.
        let c = unsafe { deck.build_circuit() }.unwrap();
        let out = c.node("out").unwrap();
        let mut sim = Simulator::new(c, Default::default(), vec![], true).unwrap();
        for (time, value) in [(1e-9, 1.5), (2e-9, 3.), (2.5e-9, 1.)] {
            sim.advance(time).unwrap();
            assert!((sim.voltage(out) - value).abs() < 1e-12);
        }
    }
}

#[test]
fn mixed_spice_scale_sets_mos_overlap_and_capacitor_area() {
    let text = "simulator lang=spectre
model nch mos1 cox=0 cgso=1m cgdo=0 cgbo=2m
fet (d g 0 0) nch w=10 l=1
simulator lang=spice
.options scale=1u
.model plate c cj=1
Cref a 0 plate w=10 l=1";
    let c = zams_solve::parse_netlist(text).unwrap();
    let (_, cap) = c.ac_jacobians(0., &c.initial()).unwrap();
    let diag = |name| {
        let i = c.node(name).unwrap().0;
        cap.get(i, i)
    };
    assert!((diag("a") / 10e-12 - 1.).abs() < 1e-14);
    assert!((diag("g") / 12e-9 - 1.).abs() < 1e-14);
}

#[test]
fn mixed_spice_scale_selects_mos1_bin_before_stamping() {
    let text = "simulator lang=spectre
subckt cell (d g) width=10
fet (d g 0 0) nch w=width l=1
ends cell
top (d g) cell
model nch.1 mos1 lmin=0 lmax=2u wmin=0 wmax=5u cox=0 cgso=1m cgdo=0 cgbo=0
model nch.2 mos1 lmin=0 lmax=2u wmin=5u wmax=11u cox=0 cgso=2m cgdo=0 cgbo=0
simulator lang=spice
.options scale=1u";
    let c = zams_solve::parse_netlist(text).unwrap();
    let (_, cap) = c.ac_jacobians(0., &c.initial()).unwrap();
    let g = c.node("g").unwrap().0;
    assert!((cap.get(g, g) / 20e-9 - 1.).abs() < 1e-14);
}
