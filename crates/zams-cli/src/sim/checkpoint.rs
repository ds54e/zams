use crate::{deck::LoadedDeck, measure, Result, Scratch};
use std::io::Write as _;
use std::{fs, path::Path};
use zams_solve::{Circuit, Node, Simulator, GROUND};

const STARTUP_V4: &[u8] = b"ZAMSSTART4";
const STARTUP_V3: &[u8] = b"ZAMSSTART3";
const STARTUP: &[u8] = b"ZAMSSTART2";
const STARTUP_V1: &[u8] = b"ZAMSSTART1";

fn encode_nodes(bytes: &mut Vec<u8>, nodes: [Node; 2]) {
    for node in nodes {
        let index = if node == GROUND {
            u64::MAX
        } else {
            node.0 as u64
        };
        bytes.extend(index.to_le_bytes());
    }
}

impl LoadedDeck {
    // The circuit fingerprint can merge parallel stamps and does not bind
    // capacitor names to branches. Use the same resolved overrides as Q(0).
    fn startup_identity(&self, circuit: &Circuit) -> Result<Vec<u8>> {
        let overrides = circuit.capacitor_ics();
        let clamp = circuit.negative_cap_clamp();
        // Opened cards bind their original ic= in the clamp digest only.
        if overrides.len() + clamp.map_or(0, |c| c.ignored_ics) != self.capacitor_ic.len() {
            return Err("analog checkpoint has unresolved capacitor ic= bindings".into());
        }
        let junctions = circuit.jfet_ics();
        // A distinct tag prevents a shorter identity from matching a prefix
        // of a checkpoint with extra bindings. Keep older identities otherwise.
        let mut bytes = if clamp.is_some() {
            STARTUP_V4
        } else if junctions.len() != 0 {
            STARTUP_V3
        } else if overrides.is_empty() {
            STARTUP_V1
        } else {
            STARTUP
        }
        .to_vec();
        if let Some(clamp) = clamp {
            bytes.extend(clamp.digest);
        }
        bytes.push(u8::from(self.uic));
        bytes.extend((overrides.len() as u64).to_le_bytes());
        for ic in overrides {
            bytes.extend((ic.name.len() as u64).to_le_bytes());
            bytes.extend(ic.name.as_bytes());
            bytes.extend(ic.volts.to_bits().to_le_bytes());
            bytes.extend((ic.ordinal as u64).to_le_bytes());
            encode_nodes(&mut bytes, [ic.p, ic.n]);
            bytes.extend(ic.charge_law_fingerprint()?.to_le_bytes());
        }
        if clamp.is_some() || junctions.len() != 0 {
            bytes.extend((junctions.len() as u64).to_le_bytes());
            for (device, nodes, volts) in junctions {
                bytes.extend((device as u64).to_le_bytes());
                encode_nodes(&mut bytes, nodes);
                bytes.extend(volts.to_bits().to_le_bytes());
            }
        }
        Ok(bytes)
    }

    pub(crate) fn restore_startup(
        &self,
        circuit: &Circuit,
        mut context: Vec<u8>,
    ) -> Result<Vec<u8>> {
        // A matching model fingerprint cannot establish the CLI startup mode.
        let identity = self.startup_identity(circuit)?;
        if !context.starts_with(&identity) {
            let binding = if identity.starts_with(STARTUP_V4) || context.starts_with(STARTUP_V4) {
                "UIC, negative capacitor clamp or ic= binding"
            } else if identity.starts_with(STARTUP_V3) || context.starts_with(STARTUP_V3) {
                "UIC, capacitor or JFET ic= binding"
            } else {
                "UIC or capacitor ic= binding"
            };
            return Err(format!("analog checkpoint startup mismatch ({binding})").into());
        }
        Ok(context.split_off(identity.len()))
    }
}

pub(super) struct Pending<'a>(Option<(&'a Path, f64, &'a LoadedDeck)>);
impl<'a> Pending<'a> {
    pub(super) fn new(
        deck: &'a LoadedDeck,
        path: Option<&'a Path>,
        when: Option<&str>,
        start: f64,
        stop: f64,
    ) -> Result<Self> {
        let time = when
            .map(crate::numeric::checkpoint_time)
            .transpose()?
            .unwrap_or(stop);
        if time < start || time > stop {
            return Err("--save-at is outside the remaining transient".into());
        }
        Ok(Self(path.map(|p| (p, time, deck))))
    }
    pub(super) fn save(&mut self, sim: &Simulator, readings: &[measure::Reading]) -> Result<()> {
        let Some((path, _, deck)) = self.0.filter(|&(_, time, _)| sim.time >= time) else {
            return Ok(());
        };
        // The solver binds prescribed derivatives to the source wiring and
        // the original device law. Only startup and measurements belong in
        // the CLI context. Validate both before creating any staging files.
        let mut context = deck.startup_identity(&sim.circuit)?;
        context.extend(measure::checkpoint::encode(readings)?);
        publish(path, sim.time, |out| {
            sim.save_analog_with_context(out, &context)
        })?;
        self.0 = None;
        Ok(())
    }
}

// A rejected trial can change counters and controller state even when
// sim.time is unchanged. Keep the matching measurement accumulators too.
pub(crate) struct Accepted {
    time: f64,
    state: std::sync::Arc<zams_solve::SimSnapshot>,
    context: Vec<u8>,
}

impl Accepted {
    pub(crate) fn capture(
        sim: &Simulator,
        deck: &LoadedDeck,
        readings: &[measure::Reading],
    ) -> Result<Self> {
        let mut context = deck.startup_identity(&sim.circuit)?;
        context.extend(measure::checkpoint::encode(readings)?);
        Ok(Self {
            time: sim.time,
            state: sim.snapshot()?,
            context,
        })
    }

    pub(crate) fn save(&self, sim: &Simulator, path: &Path) -> Result<()> {
        publish(path, self.time, |out| {
            sim.save_analog_snapshot(&self.state, out, &self.context)
        })
    }
}

fn publish(
    path: &Path,
    time: f64,
    write: impl FnOnce(fs::File) -> zams_solve::Result<()>,
) -> Result<()> {
    let stage = Scratch::in_dir(path.parent().ok_or("missing checkpoint directory")?)
        .map_err(crate::outcome::output)?;
    let tmp = stage.0.join("state");
    write(fs::File::create_new(&tmp).map_err(crate::outcome::output)?).map_err(
        |err| match &err {
            // Only the writer's I/O failures are publication errors. Image
            // construction and solver validation retain their original class.
            zams_api::AmsError::ProtocolViolation(msg)
                if msg.starts_with("writing analog checkpoint: ") =>
            {
                crate::outcome::output(err)
            }
            _ => err.into(),
        },
    )?;
    zams_cli::publish::replace_regular(&tmp, path).map_err(crate::outcome::output)?;
    crate::outcome::artifact(path, path, true).map_err(crate::outcome::output)?;
    let _ = writeln!(
        std::io::stderr(),
        "saved analog checkpoint at {:.17e} s",
        time
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tline_mid_echo_checkpoint_replays_the_uninterrupted_trajectory() -> Result<()> {
        use zams_solve::Method;
        let fixtures =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/issues/1589");
        for name in ["w.sp", "o.sp"] {
            let deck = crate::deck::load_transient_deck(&fixtures.join(name), &Default::default())?;
            let stop = deck.tran.unwrap().1;
            for method in [
                Method::SpiceTrap,
                Method::Gear2,
                Method::TrBdf2,
                Method::BackwardEuler,
            ] {
                let mut config = deck.transient_config()?;
                config.method = method;
                let mut live = Simulator::new(deck.circuit()?, config.clone(), vec![], true)?;
                // Save at a natural accepted endpoint without forcing a stop at 8 ns.
                while live.time < 8e-9 {
                    live.step(stop)?;
                }
                assert!(live.time < 8.2e-9);
                let portable = live.checkpoint(&[])?;
                let mut disk = Vec::new();
                live.save_analog(&mut disk)?;
                live.advance(stop)?;
                let expected = live.trajectory_digest().unwrap();

                let mut branch = Simulator::new(deck.circuit()?, config.clone(), vec![], true)?;
                branch.resume(&portable)?;
                let (restart, _) =
                    Simulator::from_analog_checkpoint(deck.circuit()?, config, true, &disk[..])?;
                for (path, mut replay) in [("portable", branch), ("disk", restart)] {
                    assert_eq!(replay.time, portable.time());
                    assert_eq!(replay.trajectory_hash, portable.trajectory_hash());
                    replay.advance(stop)?;
                    assert_eq!(
                        replay.trajectory_digest(),
                        Some(expected),
                        "{name} {method:?} {path}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn legacy_restart_preserves_nonlexical_mos_currents() -> Result<()> {
        use crate::solver_options::{resolve_preset, Surface, MODE};

        let dir = Scratch::new()?;
        let path = dir.0.join("pair.sp");
        let state = dir.0.join("legacy.ckp");
        let csv = dir.0.join("samples.csv");
        crate::native_fixture::compile(
            &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_bsim.c"),
            &dir.0.join("pairfet.osdi"),
            &["-DVX_CHARGE", r#"-DMODEL_NAME="pairfet""#],
        );
        for (model, library) in [
            ("nmos level=54 vth0=.45", ""),
            ("pairfet", "pre_osdi ./pairfet.osdi"),
        ] {
            fs::write(
                &path,
                format!(
                    "Nonlexical MOS pair
{library}
.model dut {model}
Vg g 0 .9
Vd2 d2 0 1.2
Vd1 d1 0 .25
M2 d2 g 0 0 dut l=.18u w=3u
M1 d1 g 0 0 dut l=.18u w=1u
.tran 1n 4n
.end"
                ),
            )?;

            // Write a real source-order image with the current policy and
            // startup identity. The CLI will first bind both probes canonically.
            let mut flags = Default::default();
            let solver = resolve_preset(MODE, Surface::Sim, &mut flags)?;
            let mut deck = crate::deck::load_transient_deck(&path, &flags)?;
            solver.configure_deck(&mut deck, &flags)?;
            deck.base = deck.for_legacy_checkpoint();
            let circuit = deck.circuit()?;
            assert_eq!(circuit.traits().osdi, !library.is_empty());
            let mut config = deck.noise_config(&circuit, &flags, deck.tran.unwrap().1)?;
            solver.configure_analysis(&mut config);
            let mut writer = Simulator::new(circuit, config, vec![], true)?;
            let pins = ["@m1[id]", "@m2[id]"].map(|label| {
                crate::analysis::op::transient_terminal(&deck, &writer.circuit, label).unwrap()
            });
            writer.track_terminal_currents(&pins)?;
            writer.advance(2e-9)?;
            Pending::new(&deck, Some(&state), None, 0., writer.time)?.save(&writer, &[])?;

            let run = |restart| -> Result<_> {
                let mut args = vec![
                    "--netlist".into(),
                    path.display().to_string(),
                    "--probe".into(),
                    "@m1[id],@m2[id],i(vd1),i(vd2)".into(),
                    "--threads".into(),
                    "1".into(),
                ];
                if restart {
                    args.extend(["--restart".into(), state.display().to_string()]);
                }
                crate::sim::run_with_output(args, || Ok(Box::new(fs::File::create(&csv)?)))?;
                Ok(fs::read_to_string(&csv)?)
            };
            let full = run(false)?;
            let resumed = run(true)?;
            assert_eq!(full.lines().count(), 5, "{model}: {full}");
            assert_eq!(resumed.lines().count(), 3, "{model}: {resumed}");
            assert_eq!(full.lines().next(), resumed.lines().next());
            assert!(
                resumed.lines().skip(1).eq(full.lines().skip(3)),
                "{model}: {full} vs {resumed}"
            );
            for row in resumed.lines().skip(1) {
                let values: Vec<f64> = row
                    .split(',')
                    .map(str::parse)
                    .collect::<std::result::Result<_, _>>()?;
                let [_, id1, id2, supply1, supply2] = values[..] else {
                    panic!("unexpected columns: {row}");
                };
                assert!(id2 > 2. * id1 && id1 > 1e-6, "{model}: {row}");
                assert!(
                    (id1 + supply1).abs() < 1e-12 && (id2 + supply2).abs() < 1e-12,
                    "{model}: {row}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn restart_binds_jfet_ic_to_the_intrinsic_junctions() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("jfet.sp");
        let load = |ic: &str| -> Result<_> {
            fs::write(
                &path,
                format!(
                    "JFET startup
                     Vd d 0 1
                     Vg g 0 -0.5
                     J1 d g 0 channel {ic}
                     .model channel njf(rd=10 rs=20 cgd=3p cgs=5p)
                     .tran 1n 4n uic"
                ),
            )?;
            crate::deck::load_transient_deck(&path, &Default::default())
        };
        let deck = load("ic=1,-0.5")?;
        let circuit = deck.circuit()?;
        let saved = deck.startup_identity(&circuit)?;
        assert!(deck.restore_startup(&circuit, saved.clone())?.is_empty());
        for ic in ["", "ic=2,-0.5", "ic=1,-0.25"] {
            let other = load(ic)?;
            let changed = other.circuit()?;
            assert!(other.restore_startup(&changed, saved.clone()).is_err());
            assert!(deck
                .restore_startup(&circuit, other.startup_identity(&changed)?)
                .is_err());
        }
        Ok(())
    }

    fn check_untagged_typed_restart(measurement: &str) -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("bench.sp");
        let model = dir.0.join("load.vams");
        fs::write(
            &path,
            format!("Typed restart\nV1 a 0 1\nR1 b 0 1k\n{measurement}\n.tran 1n 4n\n.end"),
        )?;
        fs::write(
            &model,
            "module load(inout electrical a, inout electrical b);
             analog begin I(a,b) <+ 1e-3 * V(a,b); end
             endmodule",
        )?;
        let flags = [("--typed-vams".into(), model.display().to_string())].into();
        let mut deck = crate::deck::load_transient_deck(&path, &flags)?;
        // Write with the historical fingerprint and restart with the same bound law.
        let mut builder = deck.base_builder(&deck.base, None)?;
        deck.stamp_typed(&mut builder, false, true)?;
        let sim = Simulator::new(
            deck.finish_circuit(builder)?,
            Default::default(),
            vec![],
            true,
        )?;
        let mut readings = measure::start(&deck.measures, "tran", &sim.circuit)?;
        for reading in &mut readings {
            reading.sample(sim.time, |node| sim.voltage(node));
        }
        let context = measure::checkpoint::encode(&readings)?;
        assert_eq!(context.is_empty(), measurement.is_empty());
        let state = dir.0.join("state");
        sim.save_analog_with_context(fs::File::create(&state)?, &context)?;
        let Err(err) = deck.restart(deck.circuit()?, sim.config.clone(), &state) else {
            panic!("accepted a checkpoint without startup identity");
        };
        assert!(
            err.to_string().contains("checkpoint startup mismatch"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn matching_typed_fingerprint_rejects_empty_context() -> Result<()> {
        check_untagged_typed_restart("")
    }

    #[test]
    fn matching_typed_fingerprint_rejects_measurements_only() -> Result<()> {
        check_untagged_typed_restart(".meas tran initial find v(b) at=0")
    }
}
