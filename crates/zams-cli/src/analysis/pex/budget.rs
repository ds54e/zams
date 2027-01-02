//! Strict single-point loop budget, independent of paired blame and ECO replay.
use super::{lti, plan, Check, Exit, Flags, LoadedDeck, Metric, Result};
use crate::{
    analysis::{required, threads},
    deck::load_inputs,
    outcome::{self, CodedError},
    source_text::SourceText,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};
use zams_cli::{
    pdk_install::{hex, sha256_bytes, sha256_file},
    pex_budget::{Budget, LinearizedLoop},
    publish::replace_regular,
};
use zams_solve::{pex_s1::Probe, Circuit};

pub(crate) const HELP: &str =
    "Usage: zams why pex DECK --budget --parasitics FILE [--lyrdb PATH] [--threads N] [--json]
  Rank extracted DSPF/SPEF segments by |p dT/dp| and nets by the sum of those impacts.
  Bind each extracted net with a port or instance pin. T is the bidirectional Tian return ratio.
  --probe Vprobe --start HZ   Override the .stb probe and first frequency.
  --spec 'gain >= VALUE'      Check extracted |T|. k_log = ln(|T_pex|/|T_sch|) is report-only.
  --lyrdb PATH                Write KLayout markers in micrometres. Implies --budget.
  Print zams.pex_budget/1 directly or under summary.pex_budget with --json.";

fn stitch(path: &Path, e: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    let message = e.to_string();
    let line = message
        .strip_prefix("line ")
        .and_then(|s| s.split_once(':'))
        .and_then(|(s, _)| s.parse().ok())
        .unwrap_or(1);
    Box::new(CodedError {
        exit: Exit::Input,
        code: "STITCH-005",
        file: path.display().to_string(),
        line: Some(line),
        object: "parasitics".into(),
        hint: "Match the extraction ports, instance pins and net ownership to the schematic.",
        message,
    })
}

fn linearize(deck: &LoadedDeck, mut circuit: Circuit, name: &str) -> Result<LinearizedLoop> {
    if circuit.has_delay_history() {
        return Err(outcome::input(
            "PEX budget requires frequency-independent G and C",
        ));
    }
    let probe = Probe::from_circuit(&circuit, name).map_err(outcome::input)?;
    let bias = deck
        .resistances(&circuit)?
        .operating_point(&mut circuit, 0., None, None)?;
    let (g, c) = circuit.ac_jacobians(0., &bias)?;
    Ok(LinearizedLoop { g, c, probe })
}

// Keep partial XML off the destination, including on a late invalid label.
// As for other synced publications, recheck the target just before rename.
fn publish_markers(path: &Path, budget: &Budget<'_>, cell: &str) -> Result<()> {
    let parent = path.parent().ok_or("missing marker output directory")?;
    let stage = crate::Scratch::in_dir(parent)?;
    let tmp = stage.0.join("markers.lyrdb");
    let mut out = BufWriter::with_capacity(64 * 1024, File::create_new(&tmp)?);
    budget.write_lyrdb(cell, &mut out)?;
    out.flush()?;
    out.get_ref().sync_all()?;
    drop(out);
    replace_regular(&tmp, path)?;
    #[cfg(unix)]
    File::open(parent)?.sync_all()?;
    Ok(())
}

fn evaluate(mut flags: Flags) -> Result<(String, Check)> {
    let workers = threads(&flags)?;
    let limit = flags.get("--spec").map(|s| Metric::parse(s)).transpose()?;
    if limit.as_ref().is_some_and(|m| m.name != "gain") {
        return Err("PEX budget accepts only a gain limit such as --spec 'gain >= 1'".into());
    }
    if flags.contains_key("--collapse-shorts") || flags.contains_key("--dspf") {
        return Err("PEX budget requires the original extraction with --parasitics".into());
    }
    // Both operating points are serial. The two linear solves can run concurrently.
    flags.insert("--threads".into(), "1".into());
    flags.insert("--spef".into(), String::new());
    let path = Path::new(required(&flags, "--netlist")?);
    let extraction = Path::new(required(&flags, "--parasitics")?);
    let dest = flags
        .get("--lyrdb")
        .map(|s| crate::regular_output_path(Path::new(s)))
        .transpose()
        .map_err(outcome::output)?;
    outcome::phase(Exit::Input);
    let schematic_hash = sha256_bytes(&SourceText::load(path)?.bytes()?);
    let bytes = SourceText::load(extraction)?.bytes()?;
    let extraction_hash = sha256_bytes(&bytes);
    let (cards, network) = load_inputs(path, &flags, false, Some("stb")).map_err(|e| {
        if e.to_string().starts_with("--parasitics ") {
            stitch(extraction, e)
        } else {
            e
        }
    })?;
    let network = network.ok_or("missing parasitics")?;
    let build = |rc| {
        let plan = plan(&cards, &flags, rc)?;
        let deck = plan.point(0, &plan.models)?;
        let circuit = deck.circuit()?;
        Ok::<_, Box<dyn std::error::Error>>((deck, circuit))
    };
    let (before, schematic) = build(None)?;
    let name = lti::stb_probe(&before, &flags)?;
    let hz = if flags.contains_key("--start") {
        lti::prepare_sweep(&before, "stb", &flags)?[0]
    } else {
        before
            .stb
            .as_ref()
            .ok_or("missing .stb or --start")?
            .sweep
            .start
    };
    let (after, extracted) = build(Some(network)).map_err(|e| stitch(extraction, e))?;
    drop(cards);
    if let Some(path) = &dest {
        if before.inputs.contains(path) || after.inputs.contains(path) {
            return Err(
                Exit::Output.error(format!("--lyrdb would overwrite input {}", path.display()))
            );
        }
    }
    // The existing loader streams both inputs. Refuse to attribute a
    // different snapshot if either changed during elaboration.
    if sha256_file(path)? != hex(&schematic_hash)
        || sha256_file(extraction)? != hex(&extraction_hash)
    {
        return Err("PEX budget input changed during elaboration".into());
    }
    let (cell, segments) = after
        .parasitics
        .as_ref()
        .ok_or("missing wire provenance")?
        .budget_segments(&SourceText::decode(bytes), &before, &schematic, &extracted)
        .map_err(|e| stitch(extraction, e))?;
    outcome::phase(Exit::Exec);
    let budget = Budget::solve(
        name,
        hz,
        &linearize(&before, schematic, name)?,
        &linearize(&after, extracted, name)?,
        &segments,
        workers,
    )?;
    let mut check = Check::new("PEX port and pin stitch", "stitch", Exit::Ok);
    if let Some(metric) = limit {
        let gain = budget.extracted_gain();
        let exit = if metric.passes(gain) {
            Exit::Ok
        } else {
            Exit::Fail
        };
        check = Check::new(&flags["--spec"], "spec", exit);
        check.value = Some(gain);
        if metric.op.starts_with('<') {
            check.max = Some(metric.limit);
        } else {
            check.min = Some(metric.limit);
        }
    }
    let json = budget.json(&schematic_hash, &extraction_hash, check.exit == Exit::Ok);
    if let Some(path) = dest {
        publish_markers(&path, &budget, &cell).map_err(outcome::output)?;
        outcome::artifact(&path, &path, true).map_err(outcome::output)?;
    }
    Ok((json, check))
}

pub(crate) fn run(mut args: Vec<String>) -> Result<()> {
    // --budget is a value option for opt, a switch only for why pex.
    if let Some(i) = args.iter().position(|a| a == "--budget") {
        args.remove(i);
    }
    let Some(flags) = crate::parse_flags_with_inputs(
        args.into_iter().skip(1),
        &[
            "--netlist",
            "--parasitics",
            "--threads",
            "--probe",
            "--start",
            "--spec",
            "--lyrdb",
            "--json",
            "--temp",
            "--param-seed",
            "--set",
            "--osdi",
        ],
        |_, _| false,
        |_| Ok("--netlist"),
    )?
    else {
        return Ok(());
    };
    if outcome::json() {
        outcome::report().threads = None;
    }
    let (json, check) = evaluate(flags)?;
    outcome::check(check);
    if outcome::json() {
        outcome::field("pex_budget", json);
    } else {
        writeln!(outcome::stdout(), "{json}").map_err(outcome::output)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        machine::{array, object},
        Scratch,
    };
    use std::fs;

    const DECK: &str = "* loop
Vprobe p n 0
Gfb p 0 n 0 12m
Rp p 0 1k
Rn n 0 1k
.stb Vprobe dec 3 1meg 10meg
.end
";
    const DSPF: &str = "*|DSPF 1.3
*|DELIMITER :
*|NET p 2p
*|P (p B 0 12 3.5)
*|I (Rp:p Rp p B 0 15 3)
C1 Rp:p 0 2p
R1 p Rp:p 100
*|NET n 1u
*|P (n B 0)
C2 n 0 1u
";
    const SPEF: &str = "*SPEF \"IEEE 1481-1998\"
*DESIGN \"TOP\"
*DELIMITER :
*R_UNIT 1 OHM
*C_UNIT 1 PF
*NAME_MAP
*1 p
*2 Rp
*3 n
*D_NET *1 2
*CONN
*P *1 B *C 12 3.5
*I *2:p B *C 15 3
*CAP
1 *2:p 2
*RES
1 *1 *2:p 100
*END
*D_NET *3 1000000
*CONN
*P *3 B
*CAP
1 *3 1000000
*END
";

    fn inputs(dir: &Scratch, text: &str) -> Result<Flags> {
        let deck = dir.0.join("loop.sp");
        let pex = dir.0.join(if text.starts_with("*SPEF") {
            "loop.spef"
        } else {
            "loop.dspf"
        });
        fs::write(&deck, DECK)?;
        fs::write(&pex, text)?;
        Ok(Flags::from([
            ("--netlist".into(), deck.display().to_string()),
            ("--parasitics".into(), pex.display().to_string()),
            (
                "--lyrdb".into(),
                dir.0.join("loop.lyrdb").display().to_string(),
            ),
        ]))
    }

    fn check_ota(models: &str) -> Result<()> {
        const OTA: &str = include_str!("sky130_ota.sp");
        const RC: &str = include_str!("sky130_ota.dspf");
        let dir = Scratch::new()?;
        let mut flags = inputs(&dir, RC)?;
        fs::write(&flags["--netlist"], OTA)?;
        fs::write(dir.0.join("sky130.inc"), models)?;
        flags.insert("--spec".into(), "gain >= 1".into());
        let mut run = |workers: &str| -> Result<_> {
            flags.insert("--threads".into(), workers.into());
            let (doc, check) = evaluate(flags.clone())?;
            assert_eq!(check.exit, Exit::Ok);
            let xml = fs::read_to_string(&flags["--lyrdb"])?;
            fs::remove_file(&flags["--lyrdb"])?;
            Ok((doc, xml, check.value.unwrap().to_bits()))
        };
        let serial = run("1")?;
        assert_eq!(serial, run("4")?);
        let (doc, xml, gain_bits) = serial;
        let root = object(&doc)?;
        assert_eq!(root.len(), 7);
        assert_eq!(root["schema_version"], "1");
        assert_eq!(root["schema"], r#""zams.pex_budget/1""#);
        assert_eq!(root["status"], r#""PASS""#);
        for (field, bytes) in [
            ("schematic_sha256", OTA),
            ("parasitics_sha256", RC),
            ("budget_sha256", root["payload"]),
        ] {
            assert_eq!(
                root[field],
                crate::quoted(&hex(&sha256_bytes(bytes.as_bytes())))
            );
        }
        let payload = object(root["payload"])?;
        assert_eq!(payload["frequency_hz"].parse::<f64>()?, 1e6);
        assert_eq!(payload["k_log_mode"], r#""report_only""#);
        assert_ne!(payload["schematic_gain"], payload["extracted_gain"]);
        assert_eq!(
            payload["extracted_gain"].parse::<f64>()?.to_bits(),
            gain_bits
        );
        assert_eq!(array(payload["nets"])?.len(), 4);
        let rows = array(payload["segments"])?;
        assert_eq!(rows.len(), 11);
        assert!(xml.contains("<top-cell>sky130_ota</top-cell>"));
        assert_eq!(xml.matches("<item>").count(), rows.len());
        assert!(xml.contains("edge: (16,6;20,6)"));
        assert!(xml.contains("box: (2,4;2,4)"));
        let mut labels = xml.lines().filter(|line| line.contains("text: '"));
        let mut kinds = [0; 3];
        for (i, row) in rows.iter().enumerate() {
            let row = object(row)?;
            let rank = i + 1;
            assert_eq!(row["rank"], rank.to_string());
            let field = |key: &str| row[key].trim_matches('"');
            let (net, kind, id) = (field("net"), field("kind"), field("segment_id"));
            let label = format!("#{rank} net={net} {kind}={id} layer={}", field("layer"));
            assert!(labels.next().unwrap().contains(&label));
            match kind {
                "R" => kinds[0] += 1,
                "C_gnd" => kinds[1] += 1,
                "C_cc" => {
                    kinds[2] += 1;
                    assert_eq!((net, field("aggressor_net")), ("hi", "out"));
                    assert!(row["impact"].parse::<f64>()? > 0.);
                }
                _ => panic!("unexpected RC kind {kind}"),
            }
        }
        assert_eq!(kinds, [6, 4, 1]);

        // Even when another pin or port still anchors the net, an omitted
        // gate or a gate bound to the drain must prevent publication.
        fs::write(&flags["--lyrdb"], "previous")?;
        for bad in [
            RC.replace("*|I (Xfoldl:s Xfoldl s B 0 4 5)\n", ""),
            RC.replace("*|I (Xdrive:g Xdrive g B 0 16 6)\n", ""),
            RC.replace("*|I (Xminus:g Xminus g B 0 2 4)\n", ""),
            RC.replace("Xdrive:g Xdrive g", "Xdrive:g Xdrive d"),
        ] {
            fs::write(&flags["--parasitics"], bad)?;
            let err = evaluate(flags.clone()).unwrap_err();
            let mut report = outcome::Outcome::default();
            report.record_error(err.as_ref());
            assert_eq!(report.exit.code(), std::process::ExitCode::from(3), "{err}");
            let diagnostic = object(&report.diagnostics[0])?;
            assert_eq!(diagnostic["code"], r#""STITCH-005""#, "{err}");
            assert_eq!(diagnostic["severity"], r#""error""#);
            assert_eq!(fs::read_to_string(&flags["--lyrdb"])?, "previous");
        }
        Ok(())
    }

    #[test]
    fn sky130_ota_folded_miller_budget_and_stitch() -> Result<()> {
        // Match the portable SKY130 OTA model parameters in tests/real_circuits.
        check_ota(
            ".model nch nmos level=1 vto=0.48 kp=160u lambda=0.08
.model pch pmos level=1 vto=-0.5 kp=60u lambda=0.09
.subckt nf d g s b
M1 d g s b nch w=2u l=0.15u
.ends
.subckt pf d g s b
M1 d g s b pch w=4u l=0.15u
.ends
",
        )
    }

    #[test]
    fn sky130_ota_tt_bsim4_budget_and_stitch() -> Result<()> {
        let bundle = zams_cli::env_compat::osdi_dir(None)?;
        let pdk = bundle.join("pdk_models/sky130-models");
        if !bundle.join("osdi/bsim4_ecl.osdi").is_file() || !pdk.is_dir() {
            return Ok(());
        }
        let models = include_str!("../../../tests/v0300/sky130.inc.in")
            .replace("@ROOT@", &bundle.to_string_lossy())
            .replace("@PDK@", &pdk.to_string_lossy());
        check_ota(&models)
    }

    // The budget ranks original wires. Cross-check its extracted gain
    // against a second Tian solve after port-preserving TICER reduction.
    fn reduced_gain(flags: &Flags, workers: usize) -> Result<(usize, f64)> {
        use zams_solve::{
            pex_s1::{tian_solve, WireEdges},
            stb_adjoint::LoopGain,
        };
        let path = Path::new(&flags["--netlist"]);
        let mut deck = crate::deck::load_single_deck(path, flags, false, Some("stb"))?;
        let mut rc = deck.parasitics.take().unwrap();
        let (eliminated, _) = std::sync::Arc::get_mut(&mut rc).unwrap().wire_partition(
            &deck.builder()?,
            &[],
            Some(1e6),
            workers,
        )?;
        assert_eq!(eliminated, 100_000);
        let map = rc.wires.as_ref().unwrap();
        assert_eq!(map.records.len(), 200_000);
        assert!(map.reduction.is_some());
        deck.parasitics = Some(rc);
        let point = linearize(&deck, deck.circuit()?, lti::stb_probe(&deck, flags)?)?;
        let reduced = tian_solve(
            &point.g,
            &point.c,
            std::f64::consts::TAU * 1e6,
            point.probe,
            LoopGain::Tian,
            &WireEdges::default(),
        )?;
        Ok((eliminated, reduced.return_ratio.abs()))
    }

    #[test]
    #[ignore = "200k extracted elements, run explicitly in release mode"]
    fn g2_scale_200k_tian_reduction_and_markers() -> Result<()> {
        let dir = Scratch::new()?;
        let mut flags = inputs(&dir, "")?;
        let mut file = BufWriter::new(File::create(&flags["--parasitics"])?);
        writeln!(file, "*|DSPF 1.3\n*|DELIMITER :")?;
        // 250 ladders on each probe terminal, each with 200 distinct
        // physical taps, 200 series resistors and 200 shunt capacitors.
        for (net, offset) in [("p", 0), ("n", 250)] {
            writeln!(file, "*|NET {net} 50p\n*|P ({net} B 0 0 {offset})")?;
            for i in 0..50_000 {
                let x = i % 200 + 1;
                let y = offset + i / 200;
                let prev = if x == 1 {
                    net.to_owned()
                } else {
                    format!("{net}:{i}")
                };
                let node = format!("{net}:{}", i + 1);
                writeln!(file, "*|S ({node} {x} {y})")?;
                writeln!(file, "R_M2_{net}_{i} {prev} {node} 0.25")?;
                writeln!(file, "C_M2_{net}_{i} {node} 0 1f")?;
            }
        }
        file.flush()?;
        drop(file);
        flags.insert("--spef".into(), String::new());
        flags.insert("--spec".into(), "gain >= 1".into());
        let mut run = |workers: usize| -> Result<_> {
            flags.insert("--threads".into(), workers.to_string());
            let (eliminated, gain) = reduced_gain(&flags, workers)?;
            let (mut doc, check) = evaluate(flags.clone())?;
            assert_eq!(check.exit, Exit::Ok);
            assert!((gain / check.value.unwrap() - 1.).abs() < 1e-4);
            assert_eq!(doc.matches(r#""segment_count":100000"#).count(), 2);
            assert_eq!(doc.matches(r#""kind":"R""#).count(), 100_000);
            assert_eq!(doc.matches(r#""kind":"C_gnd""#).count(), 100_000);
            // Hash the standalone CLI record including its line terminator.
            doc.push('\n');
            let json_hash = hex(&sha256_bytes(doc.as_bytes()));
            drop(doc);
            let xml = fs::read_to_string(&flags["--lyrdb"])?;
            assert_eq!(xml.matches("<item>").count(), 200_000);
            assert_eq!(xml.matches("<value>edge:").count(), 100_000);
            assert_eq!(xml.matches("<value>box:").count(), 100_000);
            let xml_hash = hex(&sha256_bytes(xml.as_bytes()));
            println!("{workers}T eliminated={eliminated} json={json_hash} lyrdb={xml_hash}");
            fs::remove_file(&flags["--lyrdb"])?;
            Ok((eliminated, gain.to_bits(), json_hash, xml_hash))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn dspf_and_mapped_spef_stitch_once_and_match_at_one_and_four_threads() -> Result<()> {
        let dir = Scratch::new()?;
        let mut reference = None;
        for text in [DSPF, SPEF] {
            let mut flags = inputs(&dir, text)?;
            let solve = |flags: &Flags| -> Result<_> {
                let (doc, check) = evaluate(flags.clone())?;
                assert_eq!(check.exit, Exit::Ok);
                Ok((doc, fs::read_to_string(&flags["--lyrdb"])?))
            };
            flags.insert("--threads".into(), "1".into());
            let (doc, xml) = solve(&flags)?;
            flags.insert("--threads".into(), "4".into());
            assert_eq!(solve(&flags)?, (doc.clone(), xml.clone()));
            let root = object(&doc)?;
            let payload = object(root["payload"])?;
            for (field, bytes) in [
                ("schematic_sha256", DECK),
                ("parasitics_sha256", text),
                ("budget_sha256", root["payload"]),
            ] {
                assert_eq!(
                    root[field],
                    crate::quoted(&hex(&sha256_bytes(bytes.as_bytes())))
                );
            }
            assert_eq!(array(payload["nets"])?.len(), 2);
            let rows = array(payload["segments"])?;
            assert_eq!(rows.len(), 3);
            assert_eq!(xml.matches("<item>").count(), 3);
            assert!(xml.contains("edge: (12,3.5;15,3)"));
            let value = payload["extracted_gain"].parse::<f64>()?;
            // Rp is behind the 100 ohm wire. Its parallel C adds a complex
            // shunt behind the same series R, with no second stamp at p.
            let w = std::f64::consts::TAU * 1e6;
            let load = zams_solve::Complex64::new(1e-3, w * 2e-12);
            let y = zams_solve::Complex64::new(1e-3, w * 1e-6)
                + load / (zams_solve::Complex64::new(1., 0.) + load * 100.);
            assert!((value - 0.012 / y.abs()).abs() < 1e-14);
            let bits = rows
                .into_iter()
                .map(|row| {
                    object(row).unwrap()["impact"]
                        .parse::<f64>()
                        .unwrap()
                        .to_bits()
                })
                .collect::<Vec<_>>();
            if let Some(first) = reference.replace((value.to_bits(), bits.clone())) {
                assert_eq!(first, (value.to_bits(), bits));
            }
        }
        Ok(())
    }

    #[test]
    fn stitch_errors_are_structured_and_leave_no_markers() -> Result<()> {
        let dir = Scratch::new()?;
        for (text, detail) in [
            ("*|NET p 0\nC1 p 0 2p\n".into(), "missing port"),
            (
                "*|NET ghost 1p\n*|I (p Rp p B 0)\nCghost p 0 1p\n".into(),
                "declares net ghost",
            ),
            (
                format!("{DSPF}Rcross p n 1\n"),
                "share a resistive component",
            ),
            (DSPF.replace("*|P (n B 0)\n", ""), "stitch for net n"),
            (SPEF.replace("*P *3 B\n", ""), "stitch for net n"),
            (
                format!("{DSPF}* Instance Section\nMghost p n 0 0 nch\n"),
                "extracted instance Mghost",
            ),
            (
                DSPF.replace("*|I (Rp:p Rp p B 0 15 3)\n", ""),
                "missing instance",
            ),
            (
                DSPF.replace("Rp:p Rp p", "Rp:p Rmissing p"),
                "unresolved extraction instance",
            ),
            (DSPF.replace("Rp:p Rp p", "Rp:p Rn p"), "deck connects"),
            (
                DSPF.replace("Rp:p Rp p", "Rp:p Rp invalid"),
                "unknown extraction pin",
            ),
            (
                DSPF.replace("*|P (p", "*|P (n")
                    .replace("*|P (n B 0)\n", ""),
                "port n",
            ),
            (
                DSPF.replace("*|NET n", "*|NET alien")
                    .replace("(n B", "(alien B"),
                "unmatched schematic port",
            ),
            (SPEF.replace("*P *1 B", "*P missing B"), "port missing"),
            (SPEF.replace("*2 Rp", "*2 Rn"), "deck connects"),
            (
                SPEF.replace("*2 Rp", "*2 Rx"),
                "unresolved extraction instance",
            ),
            (
                SPEF.replace("1 *3 1000000", "1 floating 1000000"),
                "does not reach owner",
            ),
        ] {
            let flags = inputs(&dir, &text)?;
            let err = evaluate(flags.clone()).unwrap_err();
            let mut report = outcome::Outcome::default();
            report.record_error(err.as_ref());
            assert_eq!(report.exit, Exit::Input, "{err}");
            let diagnostic = object(&report.diagnostics[0])?;
            assert_eq!(diagnostic["code"], r#""STITCH-005""#, "{err}");
            assert_eq!(diagnostic["severity"], r#""error""#);
            assert!(diagnostic["message"].contains(detail), "{detail}: {err}");
            assert!(!Path::new(&flags["--lyrdb"]).exists());
        }
        Ok(())
    }

    #[test]
    fn mirrored_coupling_has_one_owner_and_one_marker() -> Result<()> {
        let dir = Scratch::new()?;
        let spef = "*SPEF \"IEEE 1481-1998\"
*C_UNIT 1 PF
*D_NET p 1
*CONN
*P p B *C 1 2
*CAP
1 p n 1
*END
*D_NET n 1
*CONN
*P n B *C 3 4
*CAP
1 n p 1
*END
";
        let flags = inputs(&dir, spef)?;
        let (doc, _) = evaluate(flags.clone())?;
        let payload = object(object(&doc)?["payload"])?;
        let rows = array(payload["segments"])?;
        assert_eq!(rows.len(), 1);
        let segment = object(rows[0])?;
        assert_eq!(segment["net"], r#""p""#);
        assert_eq!(segment["aggressor_net"], r#""n""#);
        assert_eq!(segment["kind"], r#""C_cc""#);
        assert_eq!(
            object(array(payload["nets"])?[0])?["c_cc_f"].parse::<f64>()?,
            1e-12
        );
        let xml = fs::read_to_string(&flags["--lyrdb"])?;
        assert_eq!(xml.matches("<item>").count(), 1);
        assert!(xml.contains("edge: (1,2;3,4)"));
        Ok(())
    }

    #[test]
    fn log_ratio_never_changes_a_gain_verdict() -> Result<()> {
        let dir = Scratch::new()?;
        let mut flags = inputs(&dir, DSPF)?;
        let mut reference = None;
        for (spec, exit) in [("gain < 1", Exit::Ok), ("gain >= 1", Exit::Fail)] {
            flags.insert("--spec".into(), spec.into());
            let (doc, check) = evaluate(flags.clone())?;
            assert!(check.binding);
            assert_eq!(check.exit.code(), exit.code());
            let root = object(&doc)?;
            assert_eq!(root["status"], crate::quoted(exit.status(true)));
            let payload = object(root["payload"])?;
            assert_eq!(payload["k_log_mode"], r#""report_only""#);
            let k_log = payload["k_log"].parse::<f64>()?;
            assert!(k_log < -8.);
            assert!((k_log - (check.value.unwrap() / 6.).ln()).abs() < 1e-14);
            if let Some(first) = reference.replace(root["payload"].to_owned()) {
                assert_eq!(first, root["payload"]);
            }
        }
        Ok(())
    }

    #[test]
    fn marker_publication_protects_both_inputs() -> Result<()> {
        let dir = Scratch::new()?;
        let mut flags = inputs(&dir, DSPF)?;
        for (key, saved) in [("--netlist", DECK), ("--parasitics", DSPF)] {
            flags.insert("--lyrdb".into(), flags[key].clone());
            let error = evaluate(flags.clone()).unwrap_err();
            assert_eq!(outcome::classify(error.as_ref()), Exit::Output);
            assert_eq!(fs::read_to_string(&flags[key])?, saved);
        }
        Ok(())
    }
}
