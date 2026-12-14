use super::*;

fn cards(src: &str) -> Cards {
    Cards {
        lines: src
            .lines()
            .map(|text| SpiceLine {
                text: text.into(),
                source: None,
            })
            .collect(),
        ..Default::default()
    }
}

fn elaborate(src: &str) -> Result<SpiceDeck> {
    Ok(Template::new(&cards(src), 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0)
}

#[test]
fn foundry_levels_preserve_polarity_and_native_models() {
    for (level, target, kinds) in [
        ("14", "bsim4_ecl", ["NMOS", "PMOS"]),
        ("54.0", "bsim4_ecl", ["NMOS", "PMOS"]),
        ("103.60", "psp103va", ["NMOS", "PMOS"]),
        ("72", "bsimcmg_va", ["NMOS", "PMOS"]),
        ("77", "bsimbulk", ["NMOS", "PMOS"]),
        ("70", "bsimsoi_va", ["NMOS", "PMOS"]),
        ("9", "vbic13_4t", ["NPN", "PNP"]),
    ] {
        for (kind, polarity) in kinds.into_iter().zip([1., -1.]) {
            let src = format!(".model bin {kind}(LEVEL={level})\n.model native psp103va type=-1");
            let deck = elaborate(&src).unwrap();
            let model = &deck.models["bin"];
            assert_eq!(model.model_type, target);
            assert!(model.numeric.contains(&("type".into(), polarity)));
            assert_eq!(deck.models["native"].numeric, [("type".into(), -1.)]);
        }
    }
}

#[test]
fn level_54_preserves_ecl_binunit_and_descriptor() -> Result<()> {
    for units in [1, 2] {
        let deck = elaborate(&format!(
            ".param units={units}\n.model nch nmos LEVEL=54 BINUNIT={{units}}\nM1 d g 0 0 nch"
        ))?;
        let model = &deck.models["nch"];
        assert_eq!(model.model_type, "bsim4_ecl");
        assert!(model.numeric.contains(&("binunit".into(), units as f64)));
    }
    Ok(())
}

#[test]
fn port_fields_have_distinct_replayable_draws() -> Result<()> {
    let draw = "{agauss(50,1,1)}";
    for seed in 0..32 {
        let key = DrawKey::new(seed, 0).named("p1");
        let port = |args: &str| {
            crate::rf::spice_port("p1", args, |field, s| {
                value(s, &Env::new(), key.named(field))
            })
        };
        let p = port(&format!("a 0 num=1 z0={draw} dc={draw}"))?;
        assert_ne!(p.dc, p.z0);
        for args in [
            format!("a 0 1 {draw} {draw}"),
            format!("a 0 {draw} DC {draw}"),
            format!("a 0 {draw} R={draw} PORT=1"),
            format!("a 0 dc={draw} portnum=1 r={draw}"),
        ] {
            let q = port(&args)?;
            assert_eq!((q.number, q.z0, q.dc), (p.number, p.z0, p.dc));
        }
    }
    Ok(())
}

#[test]
fn parasitics_exclude_mos_model_and_space_separated_parameters() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("pins.dspf");
    let cards = cards("M1 d g 0 0 nf l 1u w 10u\n.model nf nmos level=54");
    let bind = |net: &str, pin: usize| -> Result<SpiceDeck> {
        std::fs::write(
            &path,
            format!("*|NET {net} 0\n*|I (tap M1 {pin} I 0 0 0)\nRw {net} tap 100\n"),
        )?;
        let network = Arc::new(crate::rc::Network::load(&path)?);
        let template = Template::with_pins(&cards, 0, Some(network), DrawKey::default())?;
        Ok(template.elaborate(0, &mut BTreeSet::new())?.0)
    };
    // Matching the net to the model name would let a bad pin rewrite it.
    let err = bind("nf", 5).expect_err("model accepted as a pin");
    assert!(
        err.to_string().contains("unknown extraction pin m1:5"),
        "{err}"
    );
    let deck = bind("d", 1)?;
    let mos = &deck.elements()[0];
    assert_eq!(mos.nodes, ["tap", "g", "0", "0"]);
    assert_eq!(mos.args[0], "nf");
    assert_eq!(mos.args[1], "l");
    assert_eq!(mos.args[2].parse::<f64>()?, 1e-6);
    assert_eq!(mos.args[3], "w");
    assert_eq!(mos.args[4].parse::<f64>()?, 1e-5);
    Ok(())
}

#[test]
fn scale_uses_drawn_parameters_and_scales_only_instance_geometry_before_binning() {
    let src = ".param l=2 w=3
.subckt cell a
M1 a a 0 0 family l=200 length={l} width={w} ad=6 as=7 pd=8 ps=9 nf=2 sa=5 sb=4 sd=3 sc=2
N2 a a 0 0 family length 2 width 3 sa 5
R1 a 0 {l*w}
.model family.0 nmos level=54 lmin=1 lmax=10 wmin=1 wmax=10
.model family.1 nmos level=54 lmin=1u lmax=10u wmin=0 wmax=10u vth0={l*w} binunit=1
.ends
X1 a cell
.options reltol=1e-4 scale=1u";
    let deck = elaborate(src).unwrap();
    assert_eq!((deck.parameters["l"], deck.parameters["w"]), (2., 3.));
    let [m, n, r] = deck.elements() else {
        panic!("expected two native devices and a resistor")
    };
    for e in [m, n] {
        let params: Env = e.args[1..]
            .as_chunks::<2>()
            .0
            .iter()
            .map(|[key, value]| (key.clone(), value.parse().unwrap()))
            .collect();
        if e.kind == 'm' {
            assert_eq!(e.args[0], "x1.family%2e1");
            assert_eq!((params["l"], params["w"]), (2e-6, 3e-6));
            for (k, x) in [
                ("ad", 6e-12),
                ("as", 7e-12),
                ("pd", 8e-6),
                ("ps", 9e-6),
                ("nf", 2.),
                ("sa", 5e-6),
                ("sb", 4e-6),
                ("sd", 3e-6),
                ("sc", 2e-6),
            ] {
                assert!((params[k] - x).abs() < x * 1e-14);
            }
        } else {
            assert_eq!(e.args[0], "x1.family%2e0");
            assert_eq!(
                (params["length"], params["width"], params["sa"]),
                (2., 3., 5.)
            );
        }
    }
    let card = &deck.models[&m.args[0]];
    assert!(card.numeric.contains(&("vth0".into(), 6.)));
    assert!(card.numeric.contains(&("binunit".into(), 1.)));
    assert_eq!(r.args[0].parse::<f64>().unwrap(), 6.);
    assert!(!deck.options.contains_key("scale"));
    let cards = cards(src);
    let reference = Template::new(&cards, 0)
        .unwrap()
        .reference_lines(0, &cards, &mut BTreeSet::new())
        .unwrap();
    assert!(reference.iter().any(|l| l.text.contains("scale=1u")));
    assert!(reference
        .iter()
        .any(|l| l.text.starts_with("m1 ") && l.text.contains(" l=2e0")));
}

#[test]
fn vbic_uses_the_lexical_model_and_folds_only_the_private_ihp_dummy() {
    let src = ".model qmod pnp level=9
.subckt npn13G2 c b e bn
.param selft=0
Rt t 0 R = 1e9
Qh c b e s t qmod dtemp=2
Rsub s bn 100
.model qmod npn level=9
.ends
X1 c b 0 0 npn13G2
Qp (c b 0 0) qmod 2";
    let deck = elaborate(src).unwrap();
    let [h, r, p] = deck.elements() else {
        panic!("unexpected device count")
    };
    assert_eq!(h.name, "x1.nqh");
    assert_eq!(h.nodes, ["c", "b", "0", "x1.s"]);
    assert_eq!(h.args[0], "x1.qmod");
    assert!(h
        .args
        .windows(2)
        .any(|w| w[0] == "sw_et" && w[1].parse::<f64>() == Ok(0.)));
    assert_eq!(r.name, "x1.rsub");
    assert_eq!((p.kind, p.args[0].as_str()), ('n', "qmod"));
    assert_eq!(p.args[1], "m");
    assert_eq!(p.args[2].parse::<f64>().unwrap(), 2.);
    let renamed = src
        .replace("Rt t 0", "Rthermal 0 theta")
        .replace("s t qmod", "s theta qmod");
    assert_eq!(elaborate(&renamed).unwrap().elements()[0].name, "x1.nqh");
    assert!(elaborate(&format!("{renamed}\n.global theta")).is_err());
    for bad in [
        src.replace("1e9", "1e6"),
        src.replace("Rsub", "Cthermal t 0 1p\nRsub"),
        src.replace("Rsub", "Bmonitor watch 0 V=I(rt)\nRsub"),
        src.replace("s t qmod", "t t qmod"),
        format!("{src}\n.global t"),
    ] {
        assert!(elaborate(&bad)
            .err()
            .unwrap()
            .to_string()
            .contains("thermal"));
    }
    for name in ["npn13G2", "npn13G2l", "npn13G2v", "custom_hbt"] {
        let wrapper = src.replace("npn13G2", name);
        assert_eq!(elaborate(&wrapper).unwrap().elements()[0].name, "x1.nqh");
        let external = wrapper
            .replace(name, &format!("{name}_5t"))
            .replace("c b e bn\n", "c b e bn t\n")
            .replace("X1 c b 0 0 ", "X1 c b 0 0 heat ");
        let error = elaborate(&external).err().unwrap().to_string();
        assert!(
            error.contains(&format!("{name}_5t external thermal")),
            "{error}"
        );
    }
    assert!(
        elaborate(".subckt npn13G2_5t a b c d t\nR1 a t 1k\n.ends\nX1 a b c d t npn13G2_5t")
            .is_ok()
    );
}

#[test]
fn process_and_mismatch_follow_named_draws_across_hierarchy() -> Result<()> {
    let src = ".param mc_pr_switch=1 mc_mm_switch=1
.param process={gauss (10,0.1,1)*mc_pr_switch}
.subckt cell a mm_ok=1
.param local='agauss(0,mc_mm_switch,mm_ok)'
N1 a a 0 0 mod process={process} mismatch={local} extra={agauss(0,1,1)}
.model mod mos4
.ends
.subckt pair a
X1 a cell
X2 a cell
.ends
XA a pair
XB a pair";
    let samples = |src: &str, seed, run| -> Result<BTreeMap<String, Env>> {
        let cards = cards(src);
        let deck = Template::new(&cards, seed)?
            .elaborate_run(0, run, &mut BTreeSet::new())?
            .0;
        Ok(deck
            .elements()
            .iter()
            .map(|e| {
                (
                    e.name.clone(),
                    e.args[1..]
                        .as_chunks::<2>()
                        .0
                        .iter()
                        .map(|[k, v]| (k.clone(), v.parse().unwrap()))
                        .collect(),
                )
            })
            .collect())
    };
    let first = samples(src, 19, 7)?;
    let reordered = src
        .replace("XA a pair\nXB a pair", "xb a pair\nxa a pair")
        .replace("X1 a cell\nX2 a cell", "X2 a cell\nX1 a cell")
        .replace(".param local", ".param aaa={gauss(100,1,1)}\n.param local")
        .replace("extra={", "earlier={agauss(0,1,1)} extra={");
    let other = samples(&reordered, 19, 7)?;
    let next = samples(src, 19, 8)?;
    let reseeded = samples(src, 20, 7)?;
    let mut distinct = BTreeSet::new();
    for (name, params) in &first {
        assert_eq!(params["process"], first["xa.x1.n1"]["process"]);
        for (key, val) in params {
            assert_eq!(other[name][key], *val);
            assert_ne!(next[name][key], *val);
            assert_ne!(reseeded[name][key], *val);
        }
        assert!(distinct.insert(params["mismatch"].to_bits()));
        assert_ne!(params["extra"], params["mismatch"]);
    }
    assert_eq!(distinct.len(), 4);
    let off = samples(&src.replace("mc_pr_switch=1", "mc_pr_switch=0"), 19, 7)?;
    for (name, v) in off {
        assert_eq!(v["process"], 0.);
        assert_eq!(v["mismatch"], first[&name]["mismatch"]);
    }
    for switch in ["mm_ok", "mc_mm_switch"] {
        let off = samples(
            &src.replace(&format!("{switch}=1"), &format!("{switch}=0")),
            19,
            7,
        )?;
        for (name, v) in off {
            assert_eq!(v["mismatch"], 0.);
            assert_eq!(v["process"], first[&name]["process"]);
        }
    }
    Ok(())
}

#[test]
fn scaled_geometry_roundoff_respects_shared_length_and_width_edges() -> Result<()> {
    let deck = elaborate(
        ".option scale=1u
.model family.0 mos4 lmin=0 lmax=220n wmin=0 wmax=1u
.model family.1 mos4 lmin=220n lmax=1u wmin=0 wmax=220n
.model family.2 mos4 lmin=220n lmax=1u wmin=220n wmax=1u
M1 d g 0 0 family l=0.22 w=0.22
M2 d g 0 0 family l=0.22 w=0.219999999
M3 d g 0 0 family l=0.219999999 w=0.22",
    )?;
    let names: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
    assert_eq!(names, ["family%2e2", "family%2e1", "family%2e0"]);
    Ok(())
}

#[test]
fn bins_respect_boundaries_shadowing_forward_and_exact_references() -> Result<()> {
    let src = ".subckt cell a
.model family.2 mos4(lmin=1 lmax=2 wmin=0 wmax=1 marker=12)
Nlocal a 0 family l=1 w=1
Nparent a 0 family l=0 w=0
.ends
X1 a cell
Medge a a 0 0 family l=2 w=1
Mexact a a 0 0 family.0
.model family.0 mos4 lmin=0 lmax=1 wmin=0 wmax=1 marker=0
.model family.1 mos4 lmin=1 lmax=2 wmin=0 wmax=1 marker=1
.model family.3 mos4 lmin=0 lmax=2 wmin=-2 wmax=-1 marker={undefined}";
    let deck = elaborate(src)?;
    assert_eq!(deck.models.len(), 3);
    let names: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
    assert_eq!(
        names,
        ["x1.family%2e2", "family%2e0", "family%2e1", "family%2e0"]
    );
    for (bad, message) in [
        (src.replace("l=2 w=1", "l=2 w=1.2"), "bin gap"),
        (
            src.replace("family.1 mos4 lmin=1", "family.1 mos4 lmin=0"),
            "bin overlap",
        ),
        (
            src.replace("Medge a a 0 0 family l=2", "Medge a a 0 0 family"),
            "missing l",
        ),
        (
            src.replace("lmin=1 lmax=2 wmin=0", "lmin=3 lmax=2 wmin=0"),
            "invalid bin bounds",
        ),
    ] {
        assert!(elaborate(&bad).err().unwrap().to_string().contains(message));
    }
    Ok(())
}

#[test]
fn statistical_model_fields_replay_in_reference_and_use_distinct_counters() -> Result<()> {
    let src = ".model m.1 nmos level=54 lmin=0 lmax=1 wmin=0 wmax=1 vth0={agauss(0,1,1)-agauss(0,1,1)} k1={agauss(0,1,1)}
M1 d g s b m l=.5 w=.5";
    let input = cards(src);
    let template = Template::new(&input, 15)?;
    let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
    let numeric: Env = deck.models["m%2e1"].numeric.iter().cloned().collect();
    assert_ne!(numeric["vth0"], 0.);
    assert_ne!(numeric["vth0"], numeric["k1"]);
    let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let model = reference
        .iter()
        .find(|l| l.text.starts_with(".model"))
        .unwrap();
    let (_, params) = header(split(&model.text).1)?;
    for key in ["vth0", "k1"] {
        assert_eq!(params[key].parse::<f64>()?, numeric[key]);
    }
    // A duplicate is a declaration error even when the first bin's
    // unevaluated payload would otherwise be discarded.
    let duplicate = format!(".model m.1 nmos level=54 lmin=0 payload={{unavailable}}\n{src}");
    let err = elaborate(&duplicate).unwrap_err().to_string();
    assert!(err.contains("duplicate .model m.1"), "{err}");
    Ok(())
}

fn sky130_library_cards(root: &Path) -> Result<Cards> {
    let mut deck = cards(".options scale=1u\nXn d g 0 0 sky130_fd_pr__nfet_01v8 l=0.15 w=1\nXp d g v v sky130_fd_pr__pfet_01v8 l=0.15 w=1");
    let mut include = |path: String| -> Result<()> {
        let card = SpiceLine {
            text: format!(".include {path}"),
            source: Some(zams_solve::SourceLine {
                file: root.join("test.sp").into(),
                line: 1,
            }),
        };
        deck.lines.extend(Cards::included(&card)?.lines);
        Ok(())
    };
    include("models/parameters/lod.spice".into())?;
    for cell in ["nfet_01v8", "pfet_01v8"] {
        for section in ["mismatch.corner", "tt.pm3"] {
            include(format!(
                "cells/{cell}/sky130_fd_pr__{cell}__{section}.spice"
            ))?;
        }
    }
    Ok(deck)
}

fn check_elaborated_size(mut deck: Cards) -> Result<()> {
    let size = |deck: &Cards| -> Result<(usize, usize)> {
        let template = Template::new(deck, 0)?;
        let models = template.elaborate(0, &mut BTreeSet::new())?.0.models.len();
        let lines = template.reference_lines(0, deck, &mut BTreeSet::new())?;
        let bytes = lines
            .iter()
            .filter(|l| !l.text.starts_with("mforce"))
            .map(|l| l.text.len() + 1)
            .sum();
        Ok((models, bytes))
    };
    let (chosen, lazy) = size(&deck)?;
    // Force exactly the old eager set of bodies in the same two scopes. Drop
    // the artificial references from both byte counts.
    deck.lines = deck
        .lines
        .into_iter()
        .flat_map(|line| {
            let (cmd, args) = split(&line.text);
            let extra = cmd.eq_ignore_ascii_case(".model").then(|| {
                let name = split(args).0;
                SpiceLine {
                    text: format!("mforce{} d g s b {name}", name.rsplit('.').next().unwrap()),
                    source: None,
                }
            });
            std::iter::once(line).chain(extra)
        })
        .collect();
    let (all, eager) = size(&deck)?;
    assert_eq!((chosen, all), (2, 288));
    assert!(eager >= 50 * lazy, "{eager} vs {lazy} bytes");
    eprintln!("Sky130 TT elaboration: {all} bins / {eager} bytes to {chosen} bins / {lazy} bytes");
    Ok(())
}

#[test]
fn sky130_288_bin_elaborated_size() -> Result<()> {
    // Sky130 01v8 TT geometry grid in nm, with the widths and lengths
    // traversed largest first as in the foundry's numbered model cards.
    let lengths = [150, 180, 250, 500, 1000, 2000, 4000, 8000, 20000, 100000];
    let nfet = [
        360, 390, 420, 520, 540, 550, 580, 600, 610, 640, 650, 740, 840, 1000, 1260, 1680, 2000,
        3000, 5000, 7000, 100000,
    ];
    let pfet = [
        420, 550, 640, 840, 1000, 1260, 1650, 1680, 2000, 3000, 5000, 7000, 100000,
    ];
    let mut src = String::new();
    for (name, kind, widths) in [("nfet", "nmos", &nfet[..]), ("pfet", "pmos", &pfet[..])] {
        let model = format!("sky130_fd_pr__{name}_01v8__model");
        writeln!(
            src,
            ".subckt {name} d g s b\nM1 d g s b {model} l=150n w=1u"
        )?;
        for (row, w) in widths.windows(2).rev().enumerate() {
            for (col, l) in lengths.windows(2).rev().enumerate() {
                let bin = row * (lengths.len() - 1) + col;
                writeln!(
                    src,
                    ".model {model}.{bin} {kind} level=54 binunit=2 lmin={}n lmax={}n wmin={}n wmax={}n",
                    l[0], l[1], w[0], w[1]
                )?;
            }
        }
        writeln!(src, ".ends\nX{name} d g s b {name}")?;
    }
    check_elaborated_size(cards(&src))?;
    if let Some(root) = crate::env_compat::SKY130_MODELS.get() {
        check_elaborated_size(sky130_library_cards(Path::new(&root))?)?;
    }
    Ok(())
}

#[test]
fn selected_temperature_drives_parameters_passives_and_solver_options() -> Result<()> {
    let input = cards(
        ".step param hot list 0 1
.param reading={temper+1}
R1 a 0 R=100 tc1=.01
C1 b 0 2 tc2=.01
.temp hot > 0 ? 30 : 25
.option tnom=20
.if hot
.options temp=hot ? max (35,40) : 25 tnom=30
.else
.temp 25
.endif
.if temper == 40
.param guard=1
.else
.param guard=0
.endif",
    );
    let template = Template::new(&input, 1)?;
    for (point, (temp, tnom, guard)) in [(25., 20., 0.), (40., 30., 1.)].into_iter().enumerate() {
        let deck = template.elaborate(point, &mut BTreeSet::new())?.0;
        assert_eq!(deck.options["temp"].parse::<f64>()?, temp);
        assert_eq!(deck.options["tnom"].parse::<f64>()?, tnom);
        assert_eq!(deck.parameters["temper"], temp);
        assert_eq!(deck.parameters["reading"], temp + 1.);
        assert_eq!(deck.parameters["guard"], guard);
        let delta = temp - tnom;
        assert_eq!(
            deck.elements()[0].args[0].parse::<f64>()?,
            100. * (1. + delta * 0.01)
        );
        assert_eq!(
            deck.elements()[1].args[0].parse::<f64>()?,
            2. * (1. + delta * (delta * 0.01))
        );
    }
    Ok(())
}

#[test]
fn temperature_sweep_overrides_selected_temperature_directives() -> Result<()> {
    let input = cards(
        ".step temp list 20 50\n.if 1\n.option temp=90 tnom=20\n.endif\nR1 a 0 {temper} tc1=.1",
    );
    let template = Template::new(&input, 1)?;
    for (i, temp) in [20., 50.].into_iter().enumerate() {
        let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(deck.options["temp"].parse::<f64>()?, temp);
        assert_eq!(deck.parameters["temper"], temp);
        assert_eq!(
            deck.elements()[0].args[0].parse::<f64>()?,
            temp * (1. + (temp - 20.) * 0.1)
        );
    }
    Ok(())
}

#[test]
fn nominal_temperature_is_scoped_to_each_instance() -> Result<()> {
    let deck = elaborate(
        ".options temp=50 tnom=30
.subckt local a n=40
R1 a 0 10 tc1=.1
.if n
.option tnom={n}
.endif
.ends
X1 a local
X2 b local n=45
X3 c local n=0
C1 c 0 10 tc1=.1",
    )?;
    let values: Vec<_> = deck
        .elements()
        .iter()
        .map(|e| e.args[0].parse::<f64>().unwrap())
        .collect();
    assert_eq!(values, [20., 15., 30., 30.]);
    assert_eq!(deck.options["tnom"].parse::<f64>()?, 30.);
    Ok(())
}

#[test]
fn passives_reject_zero_and_negative_temperature_factors() {
    for (card, tc) in [("R1", "tc1=-.1"), ("C1", "tc2=-.02")] {
        let src = format!(".temp 37\n{card} a 0 1 {tc}");
        let err = elaborate(&src).err().unwrap().to_string();
        assert!(err.contains("TC1/TC2") && err.contains("positive"), "{err}");
    }
}

#[test]
fn osdi_alias_overrides_keep_source_order_through_routing_scaling_and_binning() -> Result<()> {
    let src = ".option scale=1
.model family.1 nmos level=54 lmin=0 lmax=10 wmin=0 wmax=10 width=3 w=2
M1 a a 0 0 family width=3 w=2 l=1
N2 a a 0 0 family width 3 w 2 l 1";
    let deck = elaborate(src)?;
    for device in deck.elements() {
        assert_eq!(device.args[0], "family%2e1");
        let overrides: Vec<_> = device.args[1..]
            .as_chunks::<2>()
            .0
            .iter()
            .map(|[key, val]| (key.as_str(), val.parse::<f64>().unwrap()))
            .collect();
        let width = if device.kind == 'm' { "w" } else { "width" };
        assert_eq!(overrides, [(width, 3.), ("w", 2.), ("l", 1.)]);
    }
    let model: Vec<_> = deck.models["family%2e1"]
        .numeric
        .iter()
        .filter(|(k, _)| k == "w" || k == "width")
        .cloned()
        .collect();
    assert_eq!(model, [("width".into(), 3.), ("w".into(), 2.)]);
    Ok(())
}

#[test]
fn bare_dialect_expressions_route_to_the_constant_evaluator() -> Result<()> {
    for (rhs, expected) in [
        ("0?3:7", 7.),
        ("2==2", 1.),
        ("2!=1", 1.),
        ("1<=1", 1.),
        ("2>=2", 1.),
        ("1<2", 1.),
        ("2>1", 1.),
        ("MAX(1,5)", 5.),
        ("min(1,5)", 1.),
        ("floor(2.5)", 2.),
        ("sqrt(9)", 3.),
        ("if(0,3,4)", 4.),
        ("ceil(1.2)", 2.),
        ("abs(-1)", 1.),
        ("exp(0)", 1.),
        ("ln(1)", 0.),
        ("log(1)", 0.),
        ("cos(0)", 1.),
        ("tanh(0)", 0.),
    ] {
        assert!(dialect_expression(rhs), "{rhs}");
        let deck = elaborate(&format!("R1 a 0 {rhs}\nV1 b 0 {rhs}"))?;
        for device in deck.elements() {
            assert_eq!(device.args[0].parse::<f64>()?, expected, "{rhs}");
        }
    }
    Ok(())
}

#[test]
fn call_arguments_resolve_forward_references_after_caller_bindings() -> Result<()> {
    let src = ".param base=4
.subckt cell a
R1 a 0 {derived}
.ends
X1 a cell derived={gain*base} base=10 gain={later+1} later=2
E1 b 0 a 0 1";
    let deck = elaborate(src)?;
    assert_eq!(deck.elements()[0].args[0].parse::<f64>()?, 12.);
    let cycle = src.replace("later=2", "later={gain}");
    let error = elaborate(&cycle).err().unwrap();
    assert!(error.to_string().contains("circular"), "{error}");
    Ok(())
}

#[test]
fn reference_preserves_signed_source_fields_and_evaluates_scalar_calls() -> Result<()> {
    let input = cards(
        "V1 a 0 SIN(0 -1)
I1 0 b EXP(0 -1m) AC 1
V2 c 0 sin(0 - 1)
I2 0 d {exp(0 -1m)}
V3 e 0 DC sin(0 -1) AC 1
.tran .125 1",
    );
    let template = Template::new(&input, 0)?;
    let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    for line in &input.lines[..2] {
        assert!(
            reference.iter().any(|l| l.text == line.text),
            "{}",
            line.text
        );
    }
    let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
    let elements = deck.elements();
    assert_eq!(elements[0].args[0], "sin");
    assert_eq!(elements[1].args[0], "exp");
    assert_eq!(elements[2].args[0].parse::<f64>()?, (-1_f64).sin());
    assert_eq!(elements[3].args[0].parse::<f64>()?, (-0.001_f64).exp());
    assert_eq!(elements[4].args[0].parse::<f64>()?, (-1_f64).sin());
    Ok(())
}

#[test]
fn failed_scalar_parse_preserves_group_and_subsequent_random_draws() -> Result<()> {
    // The waveform takes the grouped-expression fallback even though ordinary
    // scalar DC + AC cards now parse directly.
    let input = cards("V1 a 0 PWL(0 {agauss(2,1,1)} 1 {agauss(2,1,1)}) AC 1\nV2 b 0 agauss(2,1,1)");
    let deck = Template::new(&input, 19)?
        .elaborate_run(0, 7, &mut BTreeSet::new())?
        .0;
    let [wave, next] = deck.elements() else {
        panic!("expected a waveform and a scalar source")
    };
    let seed = DrawKey::new(19, 7);
    assert_eq!(wave.args[0], "pwl");
    for (arg, expected_key) in [
        (&wave.args[2], seed.named("v1").field(&0u64.to_le_bytes())),
        (&wave.args[4], seed.named("v1").field(&1u64.to_le_bytes())),
        (&next.args[0], seed.named("v2")),
    ] {
        assert_eq!(
            arg.parse::<f64>()?,
            value("agauss(2,1,1)", &Env::new(), expected_key)?
        );
    }
    Ok(())
}

#[test]
fn scalar_dc_draw_is_independent_of_the_ac_clause() -> Result<()> {
    let seed = DrawKey::new(19, 7);
    for ac in ["", " AC 0", " AC 1"] {
        let input = cards(&format!(
            "V1 a 0 {{agauss(2,1,1)}}{ac}\nV2 b 0 agauss(2,1,1)"
        ));
        let deck = Template::new(&input, 19)?
            .elaborate_run(0, 7, &mut BTreeSet::new())?
            .0;
        let [first, next] = deck.elements() else {
            panic!("expected two scalar sources")
        };
        for (device, key) in [(first, seed.named("v1")), (next, seed.named("v2"))] {
            assert_eq!(
                device.args[0].parse::<f64>()?,
                value("agauss(2,1,1)", &Env::new(), key)?
            );
        }
    }
    Ok(())
}

#[test]
fn instantiated_temperature_card_sets_one_solver_temperature() -> Result<()> {
    let deck = elaborate(
        "Rbefore a 0 {temper} tc1=.1
.param offset={sqrt(temper-50)}
X1 a local hot=60
.subckt local a hot=0
.if hot
.temp {hot}
.endif
C1 a 0 {temper}
.ends
.subckt unused a
.temp 90
.ends
Rafter a 0 {offset}
.option tnom=50",
    )?;
    assert_eq!(deck.options["temp"].parse::<f64>()?, 60.);
    assert_eq!(deck.parameters["temper"], 60.);
    let values: Vec<_> = deck
        .elements()
        .iter()
        .map(|e| e.args[0].parse::<f64>().unwrap())
        .collect();
    assert_eq!(values, [120., 60., 10_f64.sqrt()]);
    Ok(())
}

#[test]
fn native_pnp_area_keyword_binds_in_the_instance_scope() -> Result<()> {
    let deck = elaborate(
        ".subckt pnpMPA c b e a=2p
.param dev_a=a*1e12
Q1 c b e mpa area=dev_a
.model mpa pnp(is=1e-19)
.ends
X1 c b 0 pnpMPA a=3p",
    )?;
    assert_eq!(deck.elements()[0].nodes, ["c", "b", "0", "0"]);
    assert_eq!(deck.elements()[0].args[1].parse::<f64>()?, 3.);
    Ok(())
}

#[test]
fn bare_model_expressions_are_evaluated_for_native_routed_and_reference_cards() -> Result<()> {
    for kind in ["mos4", "nmos level=54"] {
        let input = cards(&format!(".model mod {kind} vth0=0?1:2 vfb=1<=2"));
        let template = Template::new(&input, 1)?;
        let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
        assert!(deck.models["mod"].numeric.contains(&("vth0".into(), 2.)));
        assert!(deck.models["mod"].numeric.contains(&("vfb".into(), 1.)));
        let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        assert!(reference.iter().any(|l| l.text.contains("vth0=2e0")));
    }
    Ok(())
}

#[test]
fn temperature_declarations_and_device_guards_agree_at_the_operating_temperature() -> Result<()> {
    let deck = elaborate(
        "X1 a local
.subckt local a
.if temper < 30
.temp 40
.else
.temp 50
.option tnom=45
.endif
R1 a 0 1 tc1=.1
.ends",
    )?;
    assert_eq!(deck.options["temp"].parse::<f64>()?, 50.);
    assert_eq!(deck.elements()[0].args[0].parse::<f64>()?, 1.5);
    assert!(!deck.options.contains_key("tnom"));
    let err = elaborate(".if temper < 30\n.temp 40\n.else\n.temp 20\n.endif")
        .err()
        .unwrap();
    assert!(err
        .to_string()
        .contains("temperature declarations do not settle"));
    Ok(())
}

#[test]
fn plain_subcircuit_tnom_does_not_override_the_root_option() -> Result<()> {
    let deck =
        elaborate(".option tnom=28\n.subckt cell a\n.option tnom=50\nR1 a 0 1\n.ends\nX1 a cell")?;
    assert_eq!(deck.options["tnom"].parse::<f64>()?, 28.);
    Ok(())
}

#[test]
fn scale_must_be_positive_and_finite() {
    for scale in ["NaN", "Inf", "-Inf", "1e999", "{0/0}", "{1/0}", "0", "-1"] {
        let err = elaborate(&format!(".option scale={scale}\nR1 out 0 1")).unwrap_err();
        assert!(
            err.to_string()
                .contains("scale must be finite and positive"),
            "{scale}: {err}"
        );
    }
}

#[test]
fn subcircuit_keeps_unconditional_temperature_when_a_guard_is_unresolved() -> Result<()> {
    for guarded in [
        ".if reading > 0\nR1 a 0 {reading}\n.endif",
        ".if 0\n.temp 10\n.elseif reading > 0\nR1 a 0 {reading}\n.else\n.temp 40\n.endif",
    ] {
        for body in [
            format!(".temp 66\n{guarded}"),
            format!("{guarded}\n.temp 66"),
        ] {
            let src = format!(
                "X1 a cell reading={{sqrt(temper-50)}}\n.subckt cell a reading=99\n{body}\n.ends"
            );
            let deck = elaborate(&src)?;
            assert_eq!(deck.options["temp"].parse::<f64>()?, 66.);
            assert_eq!(deck.elements()[0].args[0].parse::<f64>()?, 4.);
            assert!(elaborate(&src.replace("sqrt(temper-50)", "undefined_arg")).is_err());
        }
    }
    Ok(())
}

#[test]
fn subcircuit_arguments_use_the_settled_temperature() -> Result<()> {
    let src = "X1 a outer reading={sqrt(temper-50)}
.subckt outer a reading=99
.if reading > 0
X2 a load resistance={reading}
.endif
.ends
.subckt load a resistance=1
R1 a 0 {resistance}
.ends
X3 b setter hot=66 reading={sqrt(temper-50)}
.subckt setter b hot=0 reading=99
.temp {hot}
R2 b 0 {reading}
.ends";
    let deck = elaborate(src)?;
    assert_eq!(deck.options["temp"].parse::<f64>()?, 66.);
    for e in deck.elements() {
        assert_eq!(e.args[0].parse::<f64>()?, 4.);
    }
    assert!(elaborate(&src.replace("hot=66", "hot=49")).is_err());
    Ok(())
}

#[test]
fn space_separated_model_values_accept_bare_functions() -> Result<()> {
    for kind in ["mos4", "nmos level 54", "nmos level=54"] {
        let input = cards(&format!(".model m {kind} vth0 max(1,2) vfb min (3, 4)"));
        let template = Template::new(&input, 0)?;
        let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
        assert!(deck.models["m"].numeric.contains(&("vth0".into(), 2.)));
        assert!(deck.models["m"].numeric.contains(&("vfb".into(), 3.)));
        let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        assert!(reference
            .iter()
            .any(|l| l.text.contains("vth0=2e0 vfb=3e0")));
    }
    Ok(())
}

#[test]
fn ngspice_folds_signed_power_inside_a_live_behavioral_law() -> Result<()> {
    let input = cards(
        ".subckt amp p n av=2 stages=3
B1 p 0 I={av^stages*v(n)}
.ends
X1 out in amp av=-2",
    );
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let card = lines
        .iter()
        .find(|l| split(&l.text).0.eq_ignore_ascii_case("b1"))
        .unwrap();
    let (_, law) = card.text.split_once('=').unwrap();
    let mut expr = Expr::parse(law)?;
    expr.bind(&mut |e| match e {
        Expr::Voltage(p, n) if p == "n" && n == "0" => Ok(Expr::Input(0)),
        _ => Err(format!("unexpected unbound operand {e:?}").into()),
    })?;
    assert_eq!(expr.eval(&[0.5], 0., 0), (-4., -8.));
    Ok(())
}

#[test]
fn ngspice_nested_resistor_keeps_nominal_value_and_coefficients() -> Result<()> {
    let input = cards(
        ".options temp=127 tnom=27
.subckt divider p out
.options tnom=77
.subckt leaf p n base=1k alpha=0.04
Rtop p n {base} tc1={alpha}
.ends
Xtop p out leaf
Rbottom out 0 3k
.ends
X1 in out divider",
    );
    let template = Template::new(&input, 0)?;
    let local = template.elaborate(0, &mut BTreeSet::new())?.0;
    for r in local.elements() {
        assert_eq!(crate::expr::scalar(&r.args[0])?, 3000.);
    }
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let top = lines.iter().find(|l| l.text.starts_with("rtop ")).unwrap();
    let (args, params) = header(split(&top.text).1)?;
    assert_eq!(args[2].parse::<f64>()?, 1000.);
    assert_eq!(params["tc1"].parse::<f64>()?, 0.04);
    assert_eq!(params["dtemp"].parse::<f64>()?, -50.);
    Ok(())
}

#[test]
fn reference_preserves_local_tnom_and_inductor_current() -> Result<()> {
    let input = cards(
        ".options tnom=27
.subckt cell p seed=2m
.options tnom=57
.model local D(is=1p)
.model fixed D(TNOM=33)
L1 p 0 1u ic={-seed}
.ends
X1 a cell",
    );
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let lines: Vec<_> = lines.iter().map(|line| line.text.as_str()).collect();
    assert!(lines.contains(&".model local D is=1p tnom=5.7e1"));
    assert!(lines.contains(&".model fixed D TNOM=33"));
    assert!(!lines.contains(&".options tnom=5.7e1"));
    assert!(lines.contains(&"l1 p 0 1e-6 ic=-2e-3"));
    let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
    let c = unsafe { deck.build_circuit()? };
    assert_eq!(c.initial()[c.branch("x1.l1").unwrap().0], -0.002);
    Ok(())
}

#[test]
fn reference_capacitor_cards_preserve_modeled_and_scalar_initial_voltages() -> Result<()> {
    let input = cards(".model mim C(cj=1)\n.subckt cap_rfcmim p n bn params: ic=0\nCic1 p bn c=1p ic=ic\nCmim p n mim l=1 w=1 ic=ic\n.ends\n.subckt cparasitic p n params: c=1p ic=0\nC1 p n c=c*2 tc1=0 ic=ic\n.ends\nX1 a b 0 cap_rfcmim ic=0.2\nX2 b 0 cparasitic ic=-0.4");
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let caps: Vec<_> = lines
        .iter()
        .map(|l| l.text.as_str())
        .filter(|s| s.starts_with('c'))
        .collect();
    assert_eq!(
        caps,
        [
            "cic1 p bn 1e-12 ic=2e-1",
            "cmim p n 1e0 ic=2e-1",
            "c1 p n 2e-12 ic=-4e-1"
        ]
    );
    template.elaborate(0, &mut BTreeSet::new())?;
    Ok(())
}

#[test]
fn supplied_global_cards_keep_dollar_identifiers_and_local_nodes() -> Result<()> {
    for prefix in ["", ".if (1)\n.endif\n"] {
        let deck = elaborate(&format!(
            "{prefix}.global VDD rail$1 $ bias
.subckt div out
R1 VDD bias 1k
R2 bias out 1k
R3 out rail$1 1k
.ends
X1 output div"
        ))?;
        let [a, b, c] = deck.elements() else {
            panic!("expected divider")
        };
        assert_eq!(a.nodes, ["vdd", "x1.bias"]);
        assert_eq!(b.nodes, ["x1.bias", "output"]);
        assert_eq!(c.nodes, ["output", "rail$1"]);
    }
    Ok(())
}
