use super::*;

#[test]
fn selected_include_cycle_preserves_intervening_eager_hops() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let deck = dir.0.join("test.sp");
    let lib = dir.0.join("models.lib");
    std::fs::write(&lib, ".lib tt\n.if 1\n.include a.inc\n.endif\n.endl")?;
    std::fs::write(dir.0.join("a.inc"), ".include b.inc")?;
    std::fs::write(dir.0.join("b.inc"), ".if 1\n.lib models.lib TT\n.endif")?;
    for enabled in [0, 1] {
        std::fs::write(
            &deck,
            format!("title\n.if {enabled}\n.lib models.lib tt\n.endif\nV1 out 0 1"),
        )?;
        let result = parse_spice_file(&deck);
        if enabled == 0 {
            result?;
        } else {
            let err = result.expect_err("active include cycle");
            assert_eq!(
                err.to_string(),
                format!(
                    "{}:3: cyclic include or .lib: a.inc -> b.inc -> models.lib[tt] -> a.inc",
                    zams_api::clean_canonicalize(&lib)?.display()
                )
            );
        }
    }
    Ok(())
}

fn output(deck: &str, included: &str) -> Result<f64> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("test.sp");
    std::fs::write(&path, deck)?;
    std::fs::write(dir.0.join("local.inc"), included)?;
    let deck = crate::deck::load_deck(&path, &Default::default())?;
    let mut circuit = deck.circuit()?;
    let point = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
    Ok(point[circuit.node("out").unwrap().0])
}

#[test]
fn bare_quoted_includes_preserve_current_sources_in_both_spice_readers() -> Result<()> {
    for header in ["title", "simulator lang=spice"] {
        let deck =
            format!("{header}\nInClUdE \"local.inc\"\nIinclude 0 out 1m\ninclude 0 out 2m\n.end");
        let v = output(&deck, "R1 out 0 1k")?;
        assert!((v - 3.).abs() < 1e-12, "{header}: {v}");
    }
    Ok(())
}

#[test]
fn bare_quoted_include_in_a_subcircuit_is_deferred() -> Result<()> {
    let deck = "local include
.subckt cell p
.if 0
include 'missing.inc'
.endif
include 'local.inc' ; load
.ends
X1 out cell
I1 0 out 1m
.end";
    let v = output(deck, "R1 p 0 1k")?;
    assert!((v - 1.).abs() < 1e-12, "{v}");
    Ok(())
}

#[test]
fn windows_pre_osdi_keeps_drive_letter_spaces_and_case() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let deck = dir.0.join("driver.sp");
    let model = r"c:\Model Kits\部品\BSIM4_ecl.osdi";
    std::fs::write(&deck, format!("title\r\npre_osdi \"{model}\"\r\n.end\r\n"))?;
    let cards = Cards::load(&deck)?;
    let [line] = cards.lines.as_slice() else {
        panic!("expected one pre_osdi card");
    };
    let path = line.text.strip_prefix("pre_osdi ").unwrap();
    if cfg!(windows) {
        assert_eq!(path, model);
    } else {
        assert_eq!(Path::new(path).file_name().unwrap(), model);
    }
    Ok(())
}

#[test]
fn windows_crlf_deferred_corner_resolves_nested_paths_from_library() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let models = dir.0.join("Model Kits 回路");
    std::fs::create_dir_all(models.join("TT cards"))?;
    let library = models.join("Corners.lib");
    std::fs::write(
        &library,
        ".lib ss\r\n.include missing.inc\r\n.endl\r\n.lib tt\r\n.include 'TT cards\\Load.inc'\r\n.endl\r\n",
    )?;
    std::fs::write(models.join("TT cards/Load.inc"), "R1 p 0\r\n+ 1000\r\n")?;
    let deck = dir.0.join("driver.sp");
    for path in [Path::new(r"Model Kits 回路\Corners.lib"), &library] {
        std::fs::write(
            &deck,
            format!(
                "title\r\n.subckt cell p\r\n.lib \"{}\" TT\r\n.ends\r\nX1 out cell\r\n.end\r\n",
                path.display()
            ),
        )?;
        let cards = Cards::load(&deck)?;
        let (parsed, ..) = Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new())?;
        let [load] = parsed.elements() else {
            panic!("expected one load from {}", path.display());
        };
        assert_eq!(load.nodes, ["out", "0"]);
        assert_eq!(load.args[0].parse::<f64>()?, 1000.);
    }
    Ok(())
}

#[test]
fn include_cache_shares_syntax_and_distinguishes_library_sections() -> Result<()> {
    let dir = crate::Scratch::new()?;
    std::fs::write(
        dir.0.join("models.lib"),
        ".lib slow\n.param n=1\n.endl\n.lib fast\n.param n=2\n.endl",
    )?;
    let include = |section, line| SpiceLine {
        text: format!(".lib models.lib {section}"),
        source: Some(SourceLine {
            file: dir.0.join("root.sp").into(),
            line,
        }),
    };
    let mut cache = IncludeCache::default();
    let first = cache.load(&include("slow", 1))?;
    let mut alias = include("SLOW", 2);
    alias.text = ".LIB './models.lib' SLOW".into();
    alias.source.as_mut().unwrap().file = dir.0.join("other.sp").into();
    let second = cache.load(&alias)?;
    assert!(Rc::ptr_eq(&first, &second));
    assert_eq!(first.params.defs["n"], "1");
    // A second section uses the same source snapshot. A new pass reads
    // the changed file, even when the path and directive are unchanged.
    std::fs::write(dir.0.join("models.lib"), ".lib fast\n.param n=3\n.endl")?;
    assert_eq!(cache.load(&include("fast", 3))?.params.defs["n"], "2");
    let mut fresh = IncludeCache::default();
    assert_eq!(fresh.load(&include("fast", 3))?.params.defs["n"], "3");
    Ok(())
}

#[test]
fn repeated_corner_matches_inline_cards_in_each_subcircuit() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let models = dir.0.join("models");
    let cells = dir.0.join("cells");
    std::fs::create_dir(&models)?;
    std::fs::create_dir(&cells)?;
    std::fs::write(
        models.join("corners.lib"),
        ".lib tt\n.include values.inc\n.endl\n.lib ss\n.include missing.inc\n.endl",
    )?;
    let values = ".param local={scale*2}\nR1 p 0\n+ {local}";
    std::fs::write(models.join("values.inc"), values)?;
    let deck = dir.0.join("root.sp");
    std::fs::write(
        &deck,
        "title\n.include cells/a.inc\n.include b.inc\nXa out1 a\nXb out2 b\nXc out3 a scale=5",
    )?;
    let elaborate = |a: &str, b: &str| -> Result<Vec<_>> {
        std::fs::write(
            cells.join("a.inc"),
            format!(".subckt a p scale=2\n{a}\n.ends"),
        )?;
        std::fs::write(
            dir.0.join("b.inc"),
            format!(".subckt b p scale=3\n{b}\n.ends"),
        )?;
        let cards = Cards::load(&deck)?;
        let (deck, ..) = Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new())?;
        Ok(deck
            .elements()
            .iter()
            .map(|e| (e.name.clone(), e.nodes.clone(), e.args.clone()))
            .collect())
    };
    let actual = elaborate(
        ".lib ../models/corners.lib TT",
        ".lib 'models/./corners.lib' tt",
    )?;
    assert_eq!(actual, elaborate(values, values)?);
    assert_eq!(
        actual.iter().map(|e| e.2[0].as_str()).collect::<Vec<_>>(),
        ["4", "6", "10"]
    );
    Ok(())
}

#[test]
fn deferred_corner_reuses_eager_syntax_and_keeps_parameter_origins() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let deck = dir.0.join("test.sp");
    let lib = dir.0.join("models.lib");
    let values = dir.0.join("values.inc");
    std::fs::write(&lib, ".lib tt\n.include values.inc\n.endl")?;
    std::fs::write(&values, "* model values\n.param gain={base}")?;
    std::fs::write(
        &deck,
        "title
.param base=2
.lib models.lib tt
.subckt cell p
.lib ./models.lib TT
R1 p 0 {gain}
.ends
X1 a cell",
    )?;
    let cards = Cards::load(&deck)?;
    std::fs::write(&values, "* model values\n.param gain={missing}")?;
    let (first, ..) = Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new())?;
    assert_eq!(first.elements()[0].args, ["2"]);
    let error = parse_spice_file(&deck).expect_err("new deck sees changed parameter");
    assert!(
        error.to_string().contains(&format!(
            "{}:2: undefined parameter missing (in parameter gain)",
            zams_api::clean_canonicalize(&values)?.display()
        )),
        "{error}"
    );
    Ok(())
}

#[test]
fn cached_corner_still_detects_a_cycle_through_a_new_caller() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let deck = dir.0.join("root.sp");
    let lib = dir.0.join("models.lib");
    std::fs::write(&lib, ".lib tt\n.include child.inc\n.endl")?;
    std::fs::write(
        dir.0.join("child.inc"),
        ".if loopback\n.lib ./models.lib TT\n.endif",
    )?;
    std::fs::write(
        &deck,
        "title
.subckt cell p loopback=0
.lib models.lib tt
R1 p 0 1k
.ends
X1 a cell
X2 b cell loopback=1",
    )?;
    let error = parse_spice_file(&deck).expect_err("second call closes the cycle");
    assert_eq!(
        error.to_string(),
        format!(
            "{}:7: {}:2: cyclic include or .lib: child.inc -> models.lib[tt] -> child.inc",
            zams_api::clean_canonicalize(&deck)?.display(),
            zams_api::clean_canonicalize(&lib)?.display()
        )
    );
    Ok(())
}

#[test]
fn included_local_m_takes_precedence_over_multiplicity() -> Result<()> {
    let deck = "local m
.subckt cell p
.include local.inc
R1 p 0 {m*1k}
.ends
X1 out cell m=4
I1 0 out 1m
.end";
    let v = output(deck, ".param m=2")?;
    assert!((v - 4.).abs() < 1e-12, "{v}");
    Ok(())
}

#[test]
fn only_a_selected_local_m_claims_the_instance_argument() -> Result<()> {
    let deck = "conditional local m
.param m=2
.subckt cell p
.include local.inc
.if m==4
R1 p 0 4k
.else
R1 p 0 1k
.endif
.ends
X1 out cell m=4
I1 0 out 1m
.end";
    for (enabled, expected) in [(1, 4.), (0, 0.25)] {
        let v = output(deck, &format!(".if {enabled}\n.param m=2\n.endif"))?;
        assert!((v - expected).abs() < 1e-12, "{enabled}: {v}");
    }
    Ok(())
}

#[test]
fn unrelated_active_include_preserves_forward_guard_binding() -> Result<()> {
    let deck = "forward parameter
.if 1
.include local.inc
.endif
.param bot=1k
.if bot>2k
V1 out 0 1
.else
V1 out 0 0
.endif
.param bot=3k
.end";
    assert_eq!(output(deck, ".param unrelated=1")?, 1.);
    // A selected assignment to bot itself requires source-order replay.
    assert_eq!(output(deck, ".if 1\n.param bot=4k\n.endif")?, 0.);
    Ok(())
}

// Each file includes the next one twice, 2^30 includes of the last in all.
#[test]
fn exponential_include_chains_are_rejected_in_both_spice_readers() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let write = |name: String, body: String| std::fs::write(dir.0.join(name), body);
    for i in 0..30 {
        let next = |kind| format!(".include {kind}{}.inc\n", i + 1).repeat(2);
        write(format!("eager{i}.inc"), next("eager"))?;
        write(
            format!("late{i}.inc"),
            format!(".if 1\n{}.endif\n", next("late")),
        )?;
    }
    write("eager30.inc".into(), "* leaf\n".into())?;
    write("late30.inc".into(), "* leaf\n".into())?;
    let path = dir.0.join("deck.sp");
    for (kind, card) in [
        ("eager", ".include eager0.inc"),
        ("late", ".if 1\n.include late0.inc\n.endif"),
    ] {
        std::fs::write(&path, format!("title\nV1 out 0 1\nR1 out 0 1k\n{card}\n"))?;
        let error = parse_spice_file(&path).unwrap_err().to_string();
        assert!(
            error.contains("repeated includes exceed the expansion limit of 16777216 lines"),
            "{error}"
        );
        // Name the include card that passed the limit.
        let (origin, _) = error.split_once(": ").unwrap();
        let (file, line) = origin.rsplit_once(':').unwrap();
        let name = Path::new(file).file_name().unwrap().to_str().unwrap();
        assert!(name.starts_with(kind), "{error}");
        assert!(line.parse::<usize>()? > 0, "{error}");
    }
    Ok(())
}

#[test]
fn ordinary_include_reuse_stays_within_the_replay_limit() -> Result<()> {
    let dir = crate::Scratch::new()?;
    std::fs::write(dir.0.join("deck.inc"), "* shared\n")?;
    let path = dir.0.join("deck.sp");
    let shared = ".include deck.inc\n".repeat(2000);
    std::fs::write(
        &path,
        format!("title\nV1 out 0 1\nR1 out 0 1k\n{shared}.if 1\n{shared}.endif\n"),
    )?;
    parse_spice_file(&path)?;
    let limit = crate::spectre::MAX_REPLAYED_LINES;
    let last = limit - crate::spectre::REPLAY_OVERHEAD;
    assert_eq!(crate::cards::replay_budget(0, last)?, limit);
    assert!(crate::cards::replay_budget(0, last + 1).is_err());
    assert!(crate::cards::replay_budget(1, usize::MAX).is_err());
    Ok(())
}

#[test]
fn sibling_instances_share_include_replay_budget() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("root.sp");
    std::fs::write(dir.0.join("leaf.inc"), "* empty\n")?;
    for instances in ["Xa out cell", "Xa out cell\nXb out cell"] {
        std::fs::write(
            &path,
            format!("title\n.subckt cell p\n.if 1\n.endif\n.include leaf.inc\nR1 p 0 1k\n.ends\nV1 out 0 1\n{instances}\n"),
        )?;
        let mut cards = Cards::load(&path)?;
        // Leave room for first visits only. The forward scan and the
        // source-order replay of one site must share a single charge.
        cards.replay.used = crate::spectre::MAX_REPLAYED_LINES;
        let result = Template::new(&cards, 0)
            .and_then(|template| template.elaborate(0, &mut BTreeSet::new()).map(|_| ()));
        if instances.contains("Xb") {
            let error = result.unwrap_err().to_string();
            assert!(error.contains("repeated includes exceed"), "{error}");
        } else {
            result?;
        }
    }
    Ok(())
}

#[test]
fn eager_sections_and_deferred_trees_charge_by_target() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("root.sp");
    std::fs::write(
        dir.0.join("models.lib"),
        ".lib slow\n.param a=1\n.endl\n.lib fast\n.param b=2\n.endl\n",
    )?;
    std::fs::write(&path, "title\n.lib models.lib slow\n.lib models.lib fast\n")?;
    let cards = Cards::load(&path)?;
    assert_eq!(cards.replay.used, 0);

    let mut cache = IncludeCache::default();
    let mut cold = ExpansionReplay::default();
    let mut warm = ExpansionReplay::default();
    for (i, name) in ["a.inc", "b.inc"].iter().enumerate() {
        std::fs::write(dir.0.join(name), ".lib models.lib SLOW\n")?;
        let line = SpiceLine {
            text: format!(".include {name}"),
            source: Some(SourceLine {
                file: path.clone().into(),
                line: i + 1,
            }),
        };
        for replay in [&mut cold, &mut warm] {
            cache.select(&line, replay, GroundPorts::default())?;
            assert_eq!(
                replay.budget.used,
                i * (crate::spectre::REPLAY_OVERHEAD + 1)
            );
        }
    }
    Ok(())
}
