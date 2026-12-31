#[allow(unused_imports)]
use crate::control_probe;
#[allow(unused_imports)]
use crate::native;
#[allow(unused_imports)]
use crate::osdi_dir;
use osdi_dir::osdi_dir;
use std::path::Path;
fn control_probe() -> &'static Path {
    control_probe::library(false)
}
use zams_solve::{linear::Backend, parse_spice_str, Simulator};

#[test]
fn issue_1090_one_terminal_n_card_keeps_the_model_and_parameters() {
    for pin in ["o", "(o)"] {
        let deck = parse_spice_str(
            &format!("load\nN1 {pin} mload scale=2\n.model mload gload g=1m"),
            None,
        )
        .unwrap();
        let load = &deck.elements()[0];
        assert_eq!(load.nodes, ["o"]);
        assert_eq!(load.args, ["mload", "scale", "2"]);
    }
    for invalid in ["N1 mload", "N1 o unknown", "M1 o mload"] {
        assert!(parse_spice_str(&format!("bad\n{invalid}\n.model mload gload"), None).is_err());
    }
    let deck = parse_spice_str("bad\nN1 o mn\n.model mn nmos level=54", None).unwrap();
    let err = super::dc_ac_sweeps::build_primitives(&deck).unwrap_err();
    assert!(err.to_string().contains("requires D, G, S, B terminals"));
}

#[test]
fn diode_temperature_dc_sweep_and_initial_conditions() {
    let mut deck = parse_spice_str(
        "D1 title text\n.temp -40\n.options tnom=27 reltol = 1e-4\n\
         .model MyDiode D (IS=2e-14\n+ N=1.2) ; continuation\n\
         Vbias In 0 DC 0.1\nD1 IN 0 myDiode\nR1 Out 0 1k\nC1 Out 0 1p\n\
         .ic V(OUT)=0.4 v(Aux)=0.7\nR2 aux 0 2k\n.control\n\
         dc vbias 0 0.24 0.12\ntran 1p 1n\n.endc\n.end",
        None,
    )
    .unwrap();
    assert_eq!(deck.dc.as_ref().unwrap().source, "vbias");
    deck.set_dc_source("VBIAS", 0.24).unwrap();
    // This deck contains only built-in elements.
    let circuit = unsafe { deck.build_circuit() }.unwrap();
    let x = circuit.dc(0., &Backend::Auto).unwrap();
    let vt = 1.2 * (1.380649e-23 / 1.602176634e-19) * (273.15 - 40.);
    let ratio: f64 = (273.15 - 40.) / 300.15;
    let isat = 2e-14 * ratio.powf(3. / 1.2) * ((ratio - 1.) * 1.11 / vt).exp();
    let current = isat * (0.24_f64 / vt).exp_m1() + 1e-12 * 0.24;
    assert!((x[circuit.branch("Vbias").unwrap().0] + current).abs() < 1e-20);
    let out = circuit.node("out").unwrap();
    let aux = circuit.node("aux").unwrap();
    let mut sim = Simulator::new(circuit, deck.transient_config().unwrap(), vec![], true).unwrap();
    assert_eq!(sim.voltage(out), 0.4);
    assert_eq!(sim.voltage(aux), 0.7);
    sim.advance(1e-12).unwrap();
    assert!(sim.voltage(out) < 0.4);
    assert_eq!(sim.voltage(aux), 0.);
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn relative_include_top_level_library_m_prefix_and_clipped_pulse() {
    let base = osdi_dir().join("oracle");
    let deck = parse_spice_str(
        "PSP103 pulsed transistor\n.include models/ihp_sg13g2_lv_flat_tt.mod\n\
         pre_osdi ../osdi/psp103.osdi\nVd d 0 DC 1.2\n\
         Vg g 0 PULSE(0 1 1n 2n 2n 1n 8n)\n\
         M1 D G 0 0 SG13G2_LV_NMOS_PSP w=0.5u l=0.13u\n.tran 0.1n 10n\n.end",
        Some(&base),
    )
    .unwrap();
    // The library is the pinned IHP artifact in the local oracle.
    let circuit = unsafe { deck.build_circuit() }.unwrap();
    let g = circuit.node("G").unwrap();
    assert_eq!(circuit.next_break(0.), Some(1e-9));
    let (step, stop) = deck.tran.unwrap();
    let mut config = deck.transient_config().unwrap();
    config.initial_step = step;
    config.adaptive = false;
    let mut sim = Simulator::new(circuit, config, vec![], true).unwrap();
    sim.advance(stop).unwrap();
    assert!((sim.voltage(g) - 0.5).abs() < 1e-12);
}

#[test]
fn portable_native_checkpoint_checks_instance_size() -> zams_solve::Result<()> {
    let build = |size| {
        let source = format!(
            "native checkpoint\npre_osdi {}\n.model probe control_probe\nV1 p 0 0.1\nN1 p 0 probe size={size}\n.end",
            control_probe().display()
        );
        let deck = parse_spice_str(&source, None)?;
        Simulator::new(
            unsafe { deck.build_circuit()? },
            Default::default(),
            vec![],
            true,
        )
    };
    let original = build(1.)?;
    let cp = original.checkpoint(&[])?;
    let mut same = build(1.)?;
    same.resume(&cp)?;
    let mut resized = build(2.)?;
    assert_eq!(cp.layout_hash(), resized.checkpoint(&[])?.layout_hash());
    assert!(resized.resume(&cp).is_err());
    // Seed the nominal key before forking. The worker must recompute the
    // parameter hash from its edited recipe, including on a second fork.
    let changed = original
        .circuit
        .worker_clone_with_recipe(&[(0, "size", 2.)])?;
    let mut worker = Simulator::new(changed.worker_clone()?, Default::default(), vec![], true)?;
    assert!(worker.resume(&cp).is_err());
    worker.resume(&resized.checkpoint(&[])?)?;
    Ok(())
}

#[test]
fn native_gmin_bound_step_and_fatal_endpoint() -> zams_solve::Result<()> {
    use zams_solve::Method;
    let so = control_probe();
    for (options, gmin, trtol) in [
        ("", 1e-12, None),
        (".option gmin=2e-7 trtol=3", 2e-7, Some(3.)),
    ] {
        let source = format!(
            "native control probe\n{options}\npre_osdi {}\n.model probe control_probe\n\
             V1 p 0 1 AC 1\nN1 p 0 probe\n.ac lin 1 1k 1k\n.tran 10p 10p\n.end",
            so.display()
        );
        let deck = parse_spice_str(&source, None)?;
        let mut circuit = unsafe { deck.build_circuit() }?;
        let bias = circuit.operating_point(None, None, &Backend::Auto)?;
        let p = circuit.node("p").unwrap().0;
        let (_, q_dc) = circuit.jacobians(0., &bias)?;
        let (_, q_ac) = circuit.ac_jacobians(0., &bias)?;
        // The mock returns 1 nF only when the OSDI AC flag is set.
        assert_eq!(q_dc.get(p, p), 0.);
        assert_eq!(q_ac.get(p, p), 1e-9);
        assert_eq!(circuit.jacobians(0., &bias)?.1.get(p, p), 0.);
        for adaptive in [false, true] {
            let c = unsafe { deck.build_circuit() }?;
            let k = c.branch("v1").unwrap();
            let current = c.ac_sweep(&deck.ac.unwrap(), &Backend::Sparse)?[0].x[k.0];
            assert_eq!(current.re, -gmin);
            assert!((current.im + std::f64::consts::TAU * 1e-6).abs() < 1e-18);
            let mut cfg = deck.transient_config()?;
            assert_eq!(cfg.trtol, trtol);
            cfg.initial_step = 10e-12;
            cfg.adaptive = adaptive;
            cfg.method = Method::TrBdf2;
            let mut s = Simulator::new(c, cfg, vec![], true)?;
            assert_eq!(s.x[k.0], -gmin);
            for _ in 0..2 {
                let (d, _) = s.step(10e-12)?;
                assert!(d.end - d.start <= 1e-12);
            }
            let t = s.time;
            let x = s.x.clone();
            let err = s.step(3e-12).unwrap_err();
            assert!(err.to_string().contains("OSDI fatal:"), "{err}");
            assert_eq!(s.stats.rejected, 0);
            assert_eq!(t, s.time);
            assert_eq!(x, s.x);
            println!(
                "OSDI gmin={gmin:e} I(V1)={:e} A trtol={trtol:?} adaptive={adaptive}, 1 ps bound and fatal endpoint at 3 ps",
                s.x[k.0]
            );
        }
    }
    Ok(())
}

#[test]
fn local_tnom_binds_at_model_declaration_without_leaking() -> zams_solve::Result<()> {
    let deck = parse_spice_str(
        "nominal temperatures
        .option tnom=27
        .subckt cell p ref=57
        .model dm d(is=1.64e-14)
        .subckt leaf a
        .option tnom=12
        D1 a 0 dm
        .ends
        Xleaf p leaf
        .options TNOM={ref} reltol=1e-8
        .ends
        Xhot a cell
        Xroom b cell ref=27
        Va a 0 .55
        Vb b 0 .55
        .options gmin=1e-30",
        None,
    )?;
    assert_eq!(deck.options["tnom"], "27");
    assert_eq!(deck.options["reltol"], "1e-8");
    let c = unsafe { deck.build_circuit()? };
    let x = c.dc(0., &Backend::Auto)?;
    // ngspice-47 with the two nominal temperatures explicit on the models.
    for (name, current) in [("va", 4.286691855554776e-7), ("vb", 2.817233436642303e-5)] {
        assert!((x[c.branch(name).unwrap().0] / current + 1.).abs() < 1e-5);
    }
    Ok(())
}

#[test]
fn inductor_ic_initializes_the_branch_before_operating_point_solve() -> zams_solve::Result<()> {
    let deck = parse_spice_str(
        "initial currents
        .subckt coil p seed=1m
        L1 p 0 1u IC = {-2 * seed}
        R1 p 0 1k
        .ends
        X1 a coil seed=3m
        X2 b coil m=2
        L2 c 0 1m ic=4m
        R2 c 0 1k",
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    let initial = c.initial();
    let dc = c.dc(0., &Backend::Auto)?;
    for (name, current) in [("x1.l1", -0.006), ("x2.l1", -0.004), ("l2", 0.004)] {
        let row = c.branch(name).unwrap().0;
        assert_eq!(initial[row], current);
        assert_eq!(dc[row], 0.);
    }
    Ok(())
}

#[test]
fn inductor_ic_accepts_expressions_in_both_readers() -> zams_solve::Result<()> {
    let source = "* initial branch currents
        .param seed=2m
        L1 a 0 1u IC = {-(seed + 1m) * 2}
        L2 b 0 2 * 1u ic={seed}
        R1 a 0 1k
        R2 b 0 1k";
    let deck = parse_spice_str(source, None)?;
    for c in [zams_solve::parse_netlist(source)?, unsafe {
        deck.build_circuit()?
    }] {
        let initial = c.initial();
        assert_eq!(initial[c.branch("l1").unwrap().0], -0.006);
        assert_eq!(initial[c.branch("l2").unwrap().0], 0.002);
    }
    Ok(())
}

#[test]
fn hierarchical_instances_resolve_scoped_values_before_stamping() -> zams_solve::Result<()> {
    use zams_solve::GROUND;
    let mut deck = parse_spice_str(
        "two independent copies
         .global rail
         XA a outer size=2
         XB b outer
         .param unit = {base / 2} base = 2K
         + amplitude = '2^(3^2) / 512' eps=1.5e-6
         .subckt outer p params: size=3
         .subckt inner y scale=1
         .param r = {gain * unit} gain=scale
         Vbias feed GND DC amplitude
         R1 feed y r
         R2 y 0 unit
         R3 mid rail 1MEG
         C1 mid gnd {2p * scale}
         .ic v(mid) = '{(-2^2 + 2**3) * scale / 10}'
         .ends inner
         Xleaf p inner params: scale = {size + 1}
         .ends outer
         Vrail rail 0 2
         .option vntol={eps * 2}
         .tran {2p} {3 * 10n} 0 {1n}
         .dc xa.xleaf.vbias 0 {amplitude} {amplitude/4}
         .end",
        None,
    )?;
    assert!((deck.ic["xa.xleaf.mid"] - 1.2).abs() < 1e-14);
    assert!((deck.ic["xb.xleaf.mid"] - 1.6).abs() < 1e-14);
    assert_eq!(deck.transient_config()?.atol, 3e-6);
    assert_eq!(deck.dc.as_ref().unwrap().step, 0.25);
    deck.set_dc_source("XA.XLEAF.VBIAS", 2.)?;
    let c = unsafe { deck.build_circuit() }?;
    let x = c.dc(0., &Backend::Auto)?;
    assert_eq!(c.node("gnd"), Some(GROUND));
    assert!(c.node("xa.xleaf.rail").is_none());
    assert!(c.node("xa.xleaf.gnd").is_none());
    assert!(c.branch("xa.xleaf.vbias").is_some());
    assert!((x[c.node("a").unwrap().0] - 0.5).abs() < 1e-12);
    assert!((x[c.node("b").unwrap().0] - 0.2).abs() < 1e-12);
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn hierarchical_osdi_models_includes_and_both_mos_prefixes() -> zams_solve::Result<()> {
    use zams_solve::parse_spice_file;
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = root
        .join("target")
        .join(format!("spice-hierarchy-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("mos.inc"), ".model local mos1_smoke(type=1 vto={vt} kp='2 * 100u')\nM1 d g 0 gnd local w={w_n} l={l_min}\nN2 d g gnd 0 local w={w_n/2} l=l_min").unwrap();
    std::fs::write(
        dir.join("cell.inc"),
        ".subckt cell d g vt=0.35\n.param w_n=0.5u l_min=0.18u\n.include mos.inc\n.ends cell",
    )
    .unwrap();
    std::fs::write(dir.join("main.sp"),format!("two scoped models\npre_osdi {}\n.include cell.inc\nX1 d1 gate cell\nX2 d2 gate cell vt=0.6\nV1 d1 0 1\nV2 d2 0 1\nVg gate 0 1",osdi_dir().join("oracle/osdi/mos1_smoke.osdi").display())).unwrap();
    let deck = parse_spice_file(dir.join("main.sp"))?;
    let c = unsafe { deck.build_circuit() }?;
    let x = c.dc(0., &Backend::Auto)?;
    let (a, b) = (x[c.branch("v1").unwrap().0], x[c.branch("v2").unwrap().0]);
    assert!(a < b && b < 0., "{a}, {b}");
    std::fs::remove_dir_all(dir).unwrap();
    Ok(())
}

#[test]
fn expression_and_hierarchy_diagnostics() {
    // A provider can declare a string-valued gain. Do not interpret that
    // token as a floating-point value before the descriptor is available.
    let deck = parse_spice_str("title\n.model local native gain=NaN", None).unwrap();
    assert_eq!(
        deck.models["local"].strings,
        [("gain".into(), "NaN".into())]
    );
    for (card, diagnostic) in [
        ("R1 p 0 {missing}", "undefined parameter missing"),
        (".param a=b b={c} c=a", "circular .param"),
        (".param broken = 1/(2-2)", "division by zero"),
        (".param bad=1e300^2", "non-finite"),
        (".param bad={sqrt(-1)}", "non-finite"),
        (".option chgtol=missing/2", "undefined parameter missing"),
        (".option custom=1", "unknown .options name custom"),
        (".model local r rsh=NaN", "non-finite"),
        (".param bad='4**'", "syntax"),
        (
            ".subckt a x\nXb x b\n.ends\n.subckt b y\nXa y a\n.ends\nXtop 0 a",
            "recursive subcircuit",
        ),
        (".subckt a x y\n.ends\nXbad 0 a k=1", "port count mismatch"),
        ("Xmissing 0 mystery", "unknown subcircuit mystery"),
        (".subckt a x\n.ends b", "unmatched .ends"),
    ] {
        let err = parse_spice_str(&format!("title\n{card}"), None)
            .unwrap_err()
            .to_string();
        assert!(err.contains(diagnostic), "{card}: {err}");
    }
}

#[test]
fn geometry_expression_square_root() -> zams_solve::Result<()> {
    let deck = parse_spice_str(
        "mismatch scaling\n.param l=2 w=8 mult=4 factor={1/SQRT(l*w*mult)}",
        None,
    )?;
    assert_eq!(deck.parameters["factor"], 0.125);
    Ok(())
}

#[test]
fn expressions_in_sources_switches_and_diodes() -> zams_solve::Result<()> {
    let deck = parse_spice_str(
        "components
        .param z=0 h=1n r=1k
        .model sw1 sw(ron={r/100} roff='r^4' vt={1/2} vh=z)
        .model pn d(is={10f} n={1+0.2})
        V1 p 0 pulse(z {1+1} h h h {2*h} {6*h})
        I1 0 p pwl(z z {5*h} '1m/2')
        S1 p a p 0 sw1
        S2 a b p 0 {r/2} {1g} {1/2} z
        D1 a 0 pn
        D2 b 0 {10f} {25m}
        L1 a c {2u}
        R1 c 0 r
        .tran h {10*h}",
        None,
    )?;
    let c = unsafe { deck.build_circuit() }?;
    let mut sim = Simulator::new(c, deck.transient_config()?, vec![], true)?;
    sim.advance(2e-9)?;
    assert_eq!(sim.voltage(sim.circuit.node("p").unwrap()), 2.);
    Ok(())
}

#[test]
fn local_definitions_are_lexical_and_overrides_support_forward_dependencies(
) -> zams_solve::Result<()> {
    let deck = parse_spice_str(
        "scopes
        .param a=2
        .subckt outer p
        .subckt leaf y
        R1 y 0 900
        .ends
        Xfirst p top a={a*3} b={c+1} c=4
        Xlast p leaf
        .ends
        .subckt leaf y
        R1 y 0 {a+b}
        .ends
        .subckt top x
        Xinner x leaf a=a b=b
        .ends
        Xo pad outer
        .dc v1 -1 2* (a+1) 0.1
        .option chgtol=1 + 2 reltol = 2 * 1e-5 klu
        V1 pad 0 dc (1 + 2)",
        None,
    )?;
    let e = deck.elements();
    assert_eq!(e[0].name, "xo.xfirst.xinner.r1");
    assert_eq!(e[0].nodes, ["pad", "0"]);
    assert_eq!(e[0].args, ["11"]);
    assert_eq!(e[1].args, ["900"]);
    assert_eq!(deck.dc.as_ref().unwrap().stop, 6.);
    assert_eq!(deck.options["chgtol"], "3");
    assert_eq!(deck.options["klu"], "true");
    unsafe { deck.build_circuit() }?;
    Ok(())
}

#[test]
fn control_commands_do_not_create_elements_or_declarations() {
    let deck = parse_spice_str(
        "controls\n.subckt cell p\n.control\nlet a = 1\n.include missing\n.param v=7\n\
         .endc\nR1 p 0 v\n.ends\n.param v=3\nX1 p cell\nV1 p 0 1\n\
         .CONTROL\nlet a = 1\npre_osdi mock.osdi\ndc v1 0 1 0.1\ntran 1p 1n\n.ENDC",
        None,
    )
    .unwrap();
    assert_eq!(deck.elements().len(), 2);
    assert_eq!(deck.elements()[0].args, ["3"]);
    assert_eq!(deck.dc.unwrap().source, "v1");
    assert_eq!(deck.tran, Some((1e-12, 1e-9)));
    assert_eq!(deck.libraries, [Path::new("./mock.osdi")]);
}

#[test]
fn parameter_free_variables_use_the_definition_scope() {
    let deck = parse_spice_str(
        "lexical capture\n.param scale=2\n.subckt outer p scale=3\n\
         .subckt leaf p offset=0\n.param r={scale+offset}\nR1 p 0 r\n.ends\n\
         .subckt caller p\n.param scale=100\nX1 p leaf offset=scale\n.ends\n\
         X2 p caller\n.ends\nXa a outer\nXb b outer scale=4",
        None,
    )
    .unwrap();
    // Both the free variable and the explicit argument see caller's .param.
    assert_eq!(deck.elements()[0].args, ["200"]);
    assert_eq!(deck.elements()[1].args, ["200"]);
}

#[test]
fn spice_x_arguments_require_a_declaration_or_an_active_consumer() {
    let text = "free arguments
X1 out wrapper rload=3k
.subckt wrapper p
X2 p leaf
.ends
.subckt leaf p
R1 p 0 {rload}
.ends
.subckt unused p
R2 p 0 {rlaod}
.ends";
    let deck = parse_spice_str(text, None).unwrap();
    assert_eq!(deck.elements()[0].args, ["3000"]);
    for cell in ["leaf p rload=1k", "leaf p"] {
        let typo = text
            .replace("leaf p", cell)
            .replace("{rload}", "1k")
            .replace("rload=3k", "rlaod=3k");
        let error = parse_spice_str(&typo, None).unwrap_err().to_string();
        assert!(
            error.contains("<input>:2: unknown parameter rlaod on wrapper (instance x1)"),
            "{error}"
        );
    }
}

#[test]
fn shadow_gradient_includes_dc_charge_and_stage_history() -> zams_solve::Result<()> {
    use zams_solve::{
        adjoint::{AdjointTape, ParamSpec},
        Config, Method,
    };
    let h = 0.25e-12;
    let stop = 7. * h;
    let nominal = 0.8;
    for method in [
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::TrBdf2,
        Method::SpiceTrap,
    ] {
        for ic in ["", ".ic v(p)=0.4"] {
            let sim = |size| {
                let text = format!(
                    "parameter-dependent RC
pre_osdi {}
.model probe control_probe
V1 in 0 PWL(0 1 1p 1.5)
R1 in p 1k
N1 p 0 probe size={size:.17e}
{ic}
.end",
                    control_probe().display()
                );
                let d = parse_spice_str(&text, None)?;
                Simulator::new(
                    unsafe { d.build_circuit() }?,
                    Config {
                        method,
                        adaptive: false,
                        initial_step: h,
                        max_step: h,
                        ..Default::default()
                    },
                    vec![],
                    true,
                )
            };
            let mut base = sim(nominal)?;
            let node = base.circuit.node("p").unwrap();
            let mut objective = vec![0.; base.x.len()];
            objective[node.0] = 1.;
            let spec = ParamSpec {
                instance: 0,
                name: "size".into(),
                step: 1e-5,
            };
            let tape = AdjointTape::record(&mut base, stop)?;
            let adj = tape.param_gradient(&objective, &[spec], 1)?[0];
            let output = |size| -> zams_solve::Result<f64> {
                let mut s = sim(size)?;
                s.advance(stop)?;
                Ok(s.voltage(node))
            };
            let dp = 2e-5;
            let fd = (output(nominal + dp)? - output(nominal - dp)?) / (2. * dp);
            assert!(
                (adj / fd - 1.).abs() < 1e-7,
                "{method:?} {ic} adj={adj:e} fd={fd:e}"
            );
        }
    }
    Ok(())
}

#[test]
fn dc_limits_voltage_steps_with_only_native_devices() {
    let net = format!(
        "Native DC step\npre_osdi {}\n.model m control_probe\nV1 p 0 4\nN1 p 0 m size=1\n.end",
        control_probe().display()
    );
    let deck = parse_spice_str(&net, None).unwrap();
    let circuit = unsafe { deck.build_circuit() }.unwrap();
    let x = circuit.dc(0., &Backend::Auto).unwrap();
    assert_eq!(x[circuit.node("p").unwrap().0], 4.);
    // From a cold start this needs four updates of at most one volt and
    // a final unlimited residual check at the solution.
    assert!(circuit.dc_stats().iterations >= 5);
}

#[test]
fn stateless_dc_portfolio_propagates_a_native_fatal() -> zams_solve::Result<()> {
    use zams_solve::{CircuitBuilder, GROUND};
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(control_probe())? };
    let p = b.node("p");
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), 1.)],
        &[p, GROUND],
        27.,
    )?;
    let nominal = b.build()?;
    assert_eq!(nominal.dc(0., &Backend::Auto)?, [0.]);
    let c = nominal.worker_clone_with_recipe(&[(0, "size", -2.)])?;
    let err = c.dc(0., &Backend::Auto).unwrap_err();
    assert!(err.to_string().contains("OSDI fatal:"), "{err}");
    assert_eq!(c.dc_op(0., &[0.25], &Backend::Auto)?, [0.25]);
    Ok(())
}

#[test]
fn floating_terminals_can_cross_an_absolute_device_threshold() -> zams_solve::Result<()> {
    use zams_solve::{CircuitBuilder, Config, Method, Source, TralConfig, GROUND};
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(control_probe())? };
    let p = b.node("p");
    let n = b.node("n");
    let h = 2f64.powi(-41);
    let end = 32. * h;
    let ramp = Source::Pwl(vec![(0., 0.9), (end, 1.1)]);
    let branch = b.voltage(p, GROUND, ramp.clone());
    b.voltage(n, GROUND, ramp);
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), -1.)],
        &[p, n],
        27.,
    )?;
    let cfg = Config {
        method: Method::BackwardEuler,
        adaptive: false,
        initial_step: h,
        max_step: h,
        tral: Some(TralConfig::default()),
        ..Config::default()
    };
    let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
    // An exact synchronization at the horizon would hide stale intermediate stamps.
    while sim.time < end {
        sim.step(end)?;
        let expected = if sim.voltage(p) > 1. { -0.01 } else { 0. };
        assert!((sim.x[branch.0] - expected).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn floating_native_branches_conserve_current_and_charge_during_droop() {
    use zams_solve::{CircuitBuilder, Config, Method, Source, TralConfig, GROUND};
    // 32 devices per parallel chunk exercise all 64 workers.
    let h = 2f64.powi(-41);
    let end = 32. * h;
    let mut builder = CircuitBuilder::new();
    unsafe { builder.load_osdi_library(control_probe()) }.unwrap();
    let p = builder.node("p");
    let n = builder.node("n");
    let positive = builder.voltage(p, GROUND, Source::Pwl(vec![(0., 1.), (end, 0.92)]));
    let negative = builder.voltage(n, GROUND, Source::Pwl(vec![(0., 0.875), (end, 0.795)]));
    let size = [("size".into(), 1.)];
    for instance in 0..2048 {
        builder
            .add_osdi_instance("control_probe", &[], &[], &size, &[p, n], 27.)
            .unwrap();
        builder
            .declare_osdi_common_mode(instance, &["p", "n"])
            .unwrap();
    }
    let circuit = builder.build().unwrap();
    let mut reference = None;
    for workers in [1, 8, 64] {
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: h,
            max_step: h,
            osdi_workers: workers,
            tral: Some(TralConfig::default()),
            ..Config::default()
        };
        let mut sim =
            Simulator::new(circuit.worker_clone().unwrap(), config, vec![], true).unwrap();
        let before = sim.tral_stats();
        while sim.time < end {
            sim.step(end).unwrap();
            assert_ne!(sim.x[positive.0], 0.);
            assert_eq!(sim.x[positive.0] + sim.x[negative.0], 0.);
            let q = sim.accepted_charge();
            assert_eq!(q[p.0] + q[n.0], 0.);
        }
        let after = sim.tral_stats();
        let hits = after.latent_hits - before.latent_hits;
        let total = after.total_device_evals - before.total_device_evals;
        assert!(100 * hits >= 82 * total && total > 0, "{hits}/{total}");
        assert_eq!(
            *reference.get_or_insert(sim.trajectory_hash),
            sim.trajectory_hash
        );
    }
}

#[test]
fn single_deck_sparse_native_checkpoints_replay_bit_exactly() -> zams_solve::Result<()> {
    use std::fmt::Write;
    use zams_solve::{api::*, AnalogSolverBridge, BridgeCheckpoint, Config, Method};

    let mut source = format!(
        "native sparse ladder\npre_osdi {}\n.model probe control_probe\nVdrive n0 0 PWL(0 0.17 2p 0.91)\n",
        control_probe().display()
    );
    for i in 1..36 {
        writeln!(
            source,
            "R{i} n{} n{i} {}\nN{i} n{i} 0 probe size=1.3",
            i - 1,
            17 + i
        )
        .unwrap();
    }
    // Cross-links keep the pattern out of numerical star dispatch.
    source.push_str("Rlink n1 n34 120\nClink n5 n23 0.7f\n.end");
    let deck = parse_spice_str(&source, None)?;
    let make = |dc| {
        // All native instances use the in-tree control probe.
        let c = unsafe { deck.build_circuit()? };
        assert!(c.initial().len() > 32);
        Simulator::new(
            c,
            Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 0.25e-12,
                max_step: 0.25e-12,
                ..Default::default()
            },
            vec![],
            dc,
        )
    };
    let mut original = make(true)?;
    original.advance(1e-12)?;
    let mut bytes = Vec::new();
    original.save_analog(&mut bytes)?;
    assert!(bytes.starts_with(b"ZAMSCKP\0"));
    // The destination has never factored the DC pencil.
    let mut restored = make(false)?;
    restored.restart_analog(bytes.as_slice())?;
    while original.time < 2e-12 {
        let a = original.step(2e-12)?.0;
        let b = restored.step(2e-12)?.0;
        for (left, right) in [
            (&*a.first, &*b.first),
            (&*a.stage, &*b.stage),
            (&*a.last, &*b.last),
        ] {
            assert!(left
                .iter()
                .map(|v| v.to_bits())
                .eq(right.iter().map(|v| v.to_bits())));
        }
        assert_eq!(original.trajectory_hash, restored.trajectory_hash);
    }

    let bridge = || AnalogSolverBridge::new(make(true)?, 1e-12, 2);
    let mut live = bridge()?;
    let cut = PhysTime::from_sec(0.875e-12, 1e-12)?;
    live.seal(SvTick(0), cut)?;
    let image = live.checkpoint()?;
    assert!(image.as_bytes().starts_with(b"ZAMSBRCKP1"));
    let mut resumed = bridge()?;
    resumed.restore_checkpoint(&BridgeCheckpoint::read_from(image.as_bytes())?)?;
    for at in [cut, PhysTime::at(SvTick(2))] {
        for b in [&mut live, &mut resumed] {
            b.seal(SvTick(0), at)?;
        }
        assert_eq!(
            live.committed_trajectory_hash(),
            resumed.committed_trajectory_hash()
        );
        for i in 0..original.x.len() {
            let node = zams_solve::Node(i);
            assert_eq!(
                live.voltage_at(at, node)?.to_bits(),
                resumed.voltage_at(at, node)?.to_bits()
            );
        }
    }
    Ok(())
}

#[test]
fn mil_is_distinct_from_milli_in_literals_and_expressions() -> zams_solve::Result<()> {
    let input = "* ngspice-47 unit scales\nV1 p 0 1mil\nV2 n 0 2.5MIL\nV3 x 0 1M";
    let deck = parse_spice_str(
        &format!("{input}\n.param trace=1MiL\nV4 y 0 {{2*trace}}"),
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    assert_eq!(c.dc(0., &Backend::Auto)?[c.node("y").unwrap().0], 50.8e-6);
    for c in [c, zams_solve::parse_netlist(input)?] {
        let x = c.dc(0., &Backend::Auto)?;
        for (node, want) in [("p", 25.4e-6), ("n", 63.5e-6), ("x", 1e-3)] {
            assert!((x[c.node(node).unwrap().0] - want).abs() < 1e-19);
        }
    }
    Ok(())
}

#[test]
fn duplicate_x_names_are_rejected_in_each_lexical_scope() {
    for instances in [
        "Xa p cell\nxA q cell",
        ".subckt parent p q\nXa p cell\nxA q cell\n.ends\nXtop p q parent",
    ] {
        let text = format!(
            "* duplicate\n.subckt cell a\nR1 a private 1k\nR2 private 0 1k\n.ends\n{instances}"
        );
        let err = parse_spice_str(&text, None).unwrap_err().to_string();
        assert!(err.contains("duplicate subcircuit instance xa"), "{err}");
    }
}

#[test]
fn nested_multiplier_specializes_siblings_in_flat_and_compact_decks() -> zams_solve::Result<()> {
    let text = ".param copies=2
        V1 a 0 1 ac 1
        V2 b 0 1 ac 1
        Xone a outer m={copies}
        Xtwo b outer M=5
        .subckt outer p
        Xinner p cell
        .ends
        .subckt cell p
        R1 p 0 1k
        C1 p 0 1n
        I1 p 0 1m ac 2m
        .ends";
    let t = zams_solve::SpiceTemplate::from_lines(
        text.lines()
            .map(|line| zams_solve::SpiceLine {
                text: line.trim().to_owned(),
                source: None,
            })
            .collect(),
    )?;
    for deck in [t.point(0)?, t.point_flat(0)?] {
        let c = unsafe { deck.build_circuit()? };
        let dc = c.dc(0., &Backend::Auto)?;
        let ac = c.map_ac_frequencies(&[1e3], None, 1, &Backend::Auto, |p| p.x)?;
        // ngspice-47 OP and AC at 1 kHz with m=2 and m=5.
        for (name, current, re, im) in [
            ("v1", -4e-3, -6e-3, -1.256637061435917e-5),
            ("v2", -1e-2, -1.5e-2, -3.141592653589793e-5),
        ] {
            let i = c.branch(name).unwrap().0;
            assert!((dc[i] - current).abs() < 1e-16);
            assert!((ac[0][i].re - re).abs() < 1e-16);
            assert!((ac[0][i].im - im).abs() < 1e-18);
        }
    }
    Ok(())
}

#[test]
fn hierarchical_m_composes_but_formal_m_is_consumed_once() -> zams_solve::Result<()> {
    let deck = parse_spice_str(
        "* formal and implicit m
        .model dm d(is=1f m=0.4 cjo=1p)
        .model native mos
        .subckt unit p
        D1 p 0 dm m=2
        M1 p p 0 0 native w=1u
        L1 p 0 12n
        Q1 p p 0 qmod 2
        .ends
        .subckt group p
        Xunit p unit m=3
        .ends
        .subckt wrapper p params: M=1
        M1 p p 0 0 native w=1u m={m}
        D1 p 0 dm m={m}
        R1 p 0 {1000/m}
        .ends
        .model qmod npn
        Xg a group m=2
        Xw b wrapper m=4",
        None,
    )?;
    let args = |name| {
        &deck
            .elements()
            .iter()
            .find(|e| e.name == name)
            .unwrap()
            .args
    };
    assert_eq!(args("xg.xunit.d1"), &["dm", "m", "12"]);
    assert_eq!(args("xg.xunit.m1"), &["native", "w", "1u", "$mfactor", "6"]);
    assert_eq!(args("xg.xunit.l1")[0].parse::<f64>().unwrap(), 2e-9);
    assert_eq!(args("xg.xunit.q1"), &["qmod", "2"]);
    let q = deck
        .elements()
        .iter()
        .find(|e| e.name == "xg.xunit.q1")
        .unwrap();
    assert_eq!(q.multiplier, 6.);
    assert_eq!(args("xw.m1"), &["native", "w", "1u", "m", "4"]);
    assert_eq!(args("xw.d1"), &["dm", "m", "4"]);
    assert_eq!(args("xw.r1"), &["250"]);
    for m in ["0", "-1", "1e309"] {
        assert!(parse_spice_str(
            &format!("* invalid\n.subckt load p\nr1 p 0 1k\n.ends\nx1 a load m={m}"),
            None
        )
        .is_err());
    }
    Ok(())
}

#[test]
fn named_switch_model_validates_parameters_in_both_readers() -> zams_solve::Result<()> {
    for key in ["VTH", "hyst", "rofn"] {
        let card = format!(".model gate SW (Ron=1 Roff=1meg {key}=0.7)");
        let compact = format!("{card}\nS1 p 0 c 0 gate");
        let scoped = format!("* switch\n.subckt stage p c\n{compact}\n.ends\nX1 p c stage");
        let err = parse_spice_str(&scoped, None).unwrap_err().to_string();
        assert!(err.contains("<input>:3:"), "{err}");
        for message in [
            err,
            zams_solve::parse_netlist(&compact)
                .err()
                .unwrap()
                .to_string(),
        ] {
            assert!(
                message.contains("SW model parameter")
                    && message.contains(&key.to_ascii_lowercase()),
                "{message}"
            );
        }
    }
    for params in ["", "(RON=2 ROFF=1meg VT=.5 VH=.1)"] {
        let text = format!(".model gate SW {params}\nS1 p 0 c 0 gate\nV1 c 0 1\nI1 0 p 1");
        let compact = zams_solve::parse_netlist(&text)?;
        let deck = parse_spice_str(&format!("* switch\n{text}"), None)?;
        // Only built-in components.
        for circuit in [compact, unsafe { deck.build_circuit()? }] {
            let p = circuit.node("p").unwrap();
            let sim = Simulator::new(circuit, Default::default(), vec![], true)?;
            assert_eq!(sim.voltage(p), if params.is_empty() { 1. } else { 2. });
        }
    }
    Ok(())
}

#[test]
fn hierarchical_multiplier_uses_the_native_instance_key() -> zams_solve::Result<()> {
    let deck = parse_spice_str(
        "* native multiplier
    .model mos psp103va
    .model cm c(cj=1p)
    .model dm d
    .subckt stage p
    M1 p p 0 0 mos
    N1 p p 0 0 mos
    M2 p p 0 0 mos m=2
    N2 p p 0 0 mos $mfactor=4
    C1 p 0 cm l=1u w=1u
    D1 p 0 dm
    .ends
    X1 a stage m=3",
        None,
    )?;
    for (name, key, value) in [
        ("m1", "$mfactor", "3"),
        ("n1", "$mfactor", "3"),
        ("m2", "m", "6"),
        ("n2", "$mfactor", "12"),
        ("c1", "m", "3"),
        ("d1", "m", "3"),
    ] {
        let e = deck
            .elements()
            .iter()
            .find(|e| e.name == format!("x1.{name}"))
            .unwrap();
        assert!(e.args.ends_with(&[key.into(), value.into()]), "{e:?}");
    }
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi PSP103"]
fn inherited_m_builds_psp103_instances() -> zams_solve::Result<()> {
    let deck = parse_spice_str(
        "* PSP103
    pre_osdi osdi/psp103.osdi
    .include oracle/models/ihp_sg13g2_lv_flat_tt.mod
    .subckt stage d g
    M1 d g 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u
    N1 d g 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u
    .ends
    X1 a b stage m=2
    X2 ref b stage
    Vref ref 0 1
    V1 a 0 1
    V2 b 0 0.7",
        Some(&osdi_dir()),
    )?;
    // The library is the pinned PSP103 artifact in the local oracle.
    let c = unsafe { deck.build_circuit()? };
    let x = c.dc(0., &Backend::Auto)?;
    let reference = x[c.branch("vref").unwrap().0];
    let doubled = x[c.branch("v1").unwrap().0];
    assert!(reference.abs() > 1e-8);
    assert!(
        (doubled / reference - 2.).abs() < 1e-5,
        "{doubled} vs {reference}"
    );
    Ok(())
}

#[test]
fn decimal_units_round_once_for_literals_and_parameters() -> zams_solve::Result<()> {
    for (token, decimal) in [
        ("10u", "1e-5"),
        ("3N", "3e-9"),
        ("3000p", "3e-9"),
        ("30E-1n", "3e-9"),
        ("1e+1U", "1e-5"),
        ("1e310m", "1e307"),
        ("1e-325T", "1e-313"),
        ("1e-999999999999999999999k", "0"),
        ("1e+2Meg", "1e8"),
        ("1mil", "25.4e-6"),
    ] {
        let deck = parse_spice_str(&format!("units\n.param x={token}"), None)?;
        assert_eq!(
            deck.parameters["x"].to_bits(),
            decimal.parse::<f64>().unwrap().to_bits(),
            "{token}"
        );
    }
    for stop in ["10u", "1e-5", "{tend}", "{10u}"] {
        let deck = parse_spice_str(
            &format!("endpoint\n.param tend=10u\nV1 out 0 1\n.tran 1u {stop}"),
            None,
        )?;
        assert_eq!(deck.tran.unwrap().1.to_bits(), 1e-5_f64.to_bits());
    }
    for token in ["1e308k", "1e999999999999999999999k", "1e+u", "1us", "inf"] {
        assert!(
            parse_spice_str(&format!("bad\n.tran 1u {token}"), None).is_err(),
            "{token}"
        );
    }
    Ok(())
}

#[test]
fn scalar_temperature_tracks_the_last_assignment_at_each_point() -> zams_solve::Result<()> {
    let solve = |directives: &str| -> zams_solve::Result<Vec<_>> {
        let text = format!(
            "{directives}\nV1 monitor 0 {{temp}}\nI1 0 out 1m\nD1 out 0 dx\n.model dx d(is=1e-14)"
        );
        let template = zams_solve::SpiceTemplate::from_lines(
            text.lines()
                .map(|line| zams_solve::SpiceLine {
                    text: line.into(),
                    source: None,
                })
                .collect(),
        )?;
        (0..template.grid().point_count())
            .map(|i| {
                let deck = template.point(i)?;
                let c = unsafe { deck.build_circuit()? };
                let x = c.dc(0., &Backend::Auto)?;
                Ok((x[c.node("monitor").unwrap().0], x[c.node("out").unwrap().0]))
            })
            .collect()
    };
    let cold = solve(".temp 40")?[0];
    let hot = solve(".temp 60")?[0];
    assert_eq!((cold.0, hot.0), (40., 60.));
    assert!(cold.1 > hot.1);
    assert_eq!(solve(".temp 40\n.options temp=60")?, [cold]);
    assert_eq!(solve(".options temp=60\n.temp 40")?, [cold]);
    assert_eq!(
        solve(".temp 10\n.option temp=20\n.temp 30\n.options temp=40 tnom=27 TEMP = 50 + 10")?,
        solve(".temp 30")?
    );
    assert_eq!(
        solve(".step param x list 3 5\n.temp 20\n.option temp={10*x+10}")?,
        [solve(".temp 20")?[0]; 2]
    );
    assert_eq!(
        solve(".temp 30\n.temp 60 40\n.option temp=20")?,
        [hot, cold]
    );
    assert_eq!(
        solve(".param temp=7\n.temp 40\n.option temp=60")?,
        [(7., cold.1)]
    );
    for sweep in [".temp 40 60", ".step temp list 40 60"] {
        assert_eq!(
            solve(&format!(".param temp=7\n{sweep}"))?,
            [(7., cold.1), (7., hot.1)]
        );
    }
    assert_eq!(solve(".temp 40\n.option temp={temp+1}")?, [cold]);
    assert!(solve(".option temp=60").is_err());
    for expr in ["{missing}", "{1/0}", ""] {
        let err =
            parse_spice_str(&format!("bad\n.temp 20\n.option temp={expr}"), None).unwrap_err();
        assert!(err.to_string().contains("<input>:3"), "{err}");
    }
    Ok(())
}

#[test]
fn mixed_dc_ac_and_transient_sources_keep_independent_values() -> zams_solve::Result<()> {
    let text = "* mixed sources
V1 in 0 DC 3 AC 2 SIN(1 2 1meg)
I1 0 out 4m PULSE(1m 2m 10n 10n 10n 300n 500n) AC 3m
R1 out 0 1k
.tran 1n 1u";
    let mut deck = parse_spice_str(text, None)?;
    for mut c in [
        zams_solve::parse_netlist(text.split(".tran").next().unwrap())?,
        unsafe { deck.build_circuit()? },
    ] {
        let [a, b] = ["in", "out"].map(|n| c.node(n).unwrap());
        let dc = c.dc(0., &Backend::Auto)?;
        assert_eq!([dc[a.0], dc[b.0]], [3., 4.]);
        let ac = c.map_ac_frequencies(&[1e6], None, 1, &Backend::Auto, |p| {
            [p.x[a.0].re, p.x[b.0].re]
        })?;
        assert_eq!(ac[0], [2., 3.]);
        let swept = c.operating_point(None, Some(("v1", -1.)), &Backend::Auto)?;
        assert_eq!([swept[a.0], swept[b.0]], [-1., 4.]);
        let mut sim = Simulator::new(c, deck.transient_config()?, vec![], true)?;
        assert_eq!([sim.voltage(a), sim.voltage(b)], [1., 1.]);
        sim.advance(250e-9)?;
        assert_eq!([sim.voltage(a), sim.voltage(b)], [3., 2.]);
    }
    deck.set_dc_source("v1", 9.)?;
    let c = unsafe { deck.build_circuit()? };
    let a = c.node("in").unwrap();
    assert_eq!(c.dc(0., &Backend::Auto)?[a.0], 9.);
    assert_eq!(
        Simulator::new(c, deck.transient_config()?, vec![], true)?.voltage(a),
        1.
    );
    Ok(())
}

#[test]
fn zero_bias_sin_and_pulse_start_from_the_waveform() -> zams_solve::Result<()> {
    let text = "* zero bias
V1 a 0 DC 0 SIN(1 2 1meg)
V2 b 0 0 PULSE(2 4 10n 10n 10n 300n 500n)
.tran 1n 1u";
    let deck = parse_spice_str(text, None)?;
    let mut reference = None;
    for workers in [1, 20] {
        let c = unsafe { deck.build_circuit()? };
        let [a, b] = ["a", "b"].map(|n| c.node(n).unwrap());
        let dc = c.dc(0., &Backend::Auto)?;
        assert_eq!([dc[a.0], dc[b.0]], [0., 0.]);
        let mut config = deck.transient_config()?;
        config.osdi_workers = workers;
        let mut sim = Simulator::new(c, config, vec![], true)?;
        assert_eq!([sim.voltage(a), sim.voltage(b)], [1., 2.]);
        sim.advance(250e-9)?;
        assert_eq!([sim.voltage(a), sim.voltage(b)], [3., 4.]);
        assert_eq!(
            sim.trajectory_hash,
            *reference.get_or_insert(sim.trajectory_hash)
        );
    }
    Ok(())
}

#[test]
fn hierarchical_globals_require_a_reachable_declaration() -> zams_solve::Result<()> {
    for (instance, expected) in [("", "x1.bias"), ("X2 in wrapper", "bias")] {
        let deck = parse_spice_str(
            &format!(
                "global declared in a later sibling's nested cell
                .subckt cell p
                R1 p bias 1k
                .ends
                .subckt wrapper p
                .subckt spare q
                .global BIAS
                R2 q bias 1k
                .ends
                Xs p spare
                .ends
                Vbias bias 0 0.2
                X1 in cell
                {instance}"
            ),
            None,
        )?;
        let r = deck.elements().iter().find(|e| e.name == "x1.r1").unwrap();
        assert_eq!(r.nodes, ["in", expected]);
    }
    Ok(())
}

#[test]
fn hierarchical_body_parameter_m_overrides_without_replication() -> zams_solve::Result<()> {
    let deck = parse_spice_str(
        "body parameter and enclosing multiplier
        .param copies=5
        .subckt load p copies=1
        .param M=2
        R1 p 0 {1k*m}
        .ends
        .subckt pair a b
        X1 a load m=4
        X2 b load
        X3 a load copies=3 m=copies
        X4 b load m=copies copies=3
        .ends
        Xp out ref pair m=2",
        None,
    )?;
    let elements = deck.elements();
    assert_eq!(elements[0].args, ["2000"]);
    assert_eq!(elements[1].args, ["1000"]);
    assert_eq!(elements[2].args, ["1500"]);
    assert_eq!(elements[3].args, ["2500"]);
    Ok(())
}
