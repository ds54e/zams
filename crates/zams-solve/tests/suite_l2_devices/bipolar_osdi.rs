//! Default-card bipolar models driving a resistively loaded collector.
#[allow(unused_imports)]
use crate::osdi_dir;

use std::{fs, process::Command, time::Instant};
use zams_solve::{parse_spice_str, Simulator};

#[test]
#[ignore = "requires third_party/osdi bipolar models and ngspice-47"]
fn default_bipolar_transients() -> Result<(), Box<dyn std::error::Error>> {
    let root = zams_api::clean_canonicalize(&osdi_dir::osdi_dir())?;
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("bipolar-{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let enforce_timing = std::env::var_os("CI").is_none();
    let timing_marker = if enforce_timing {
        "[TIMING_ENFORCED]"
    } else {
        "[TIMING_CI_REPORT]"
    };
    for (library, descriptor, pins) in [
        ("vbic_1p3", "vbic13_4t", "out b 0 0"),
        ("hicumL2", "hicumL2va", "out b 0 0 0"),
        ("mextram505", "bjt505_va", "out b 0 0"),
    ] {
        let source = |max_step: &str, options: &str| {
            format!(
                "Default {library} common emitter
.model dut {descriptor}
N1 {pins} dut
Vcc vcc 0 1.5
Rload vcc out 1k
Cload out 0 100f
Vbase b 0 PULSE(0.5 0.78 200p 100p 100p 600p 2n)
{options}
.tran 2p 1.6e-9 0 {max_step}
.control
pre_osdi {}/osdi/{library}.osdi
",
                root.display()
            )
        };
        let data_path = dir.join(format!("{library}.dat"));
        fs::write(&data_path, "")?;
        fs::write(
            dir.join("reference.sp"),
            source("0.2p", ".option reltol=1e-6")
                + &format!(
                    "set numdgt=17\nset wr_singlescale\nrun\nwrdata {} v(out)\nquit\n.endc\n.end\n",
                    data_path.display()
                ),
        )?;
        let run = Command::new(root.join("local/bin/ngspice"))
            .args(["-b", "reference.sp"])
            .current_dir(&dir)
            .output()?;
        let log = String::from_utf8_lossy(&run.stdout);
        assert!(
            run.status.success() && log.contains("ngspice-47"),
            "{log}\n{}",
            String::from_utf8_lossy(&run.stderr)
        );
        let data = fs::read_to_string(data_path)?;
        let mut reference = Vec::new();
        for line in data.lines() {
            let (t, v) = line.trim().split_once(char::is_whitespace).unwrap();
            reference.push((t.parse::<f64>()?, v.trim().parse::<f64>()?));
        }

        let deck = parse_spice_str(&(source("2p", "") + ".endc\n.end\n"), None)?;
        let stop = deck.tran.unwrap().1;
        assert_eq!(reference.first().unwrap().0, 0.);
        assert_eq!(reference.last().unwrap().0, stop);
        assert!(reference.windows(2).all(|w| w[0].0 < w[1].0));
        let start = Instant::now();
        let mut sim = Simulator::new(
            unsafe { deck.build_circuit()? },
            deck.transient_config()?,
            vec![],
            true,
        )?;
        let out = sim.circuit.node("out").unwrap();
        let mut samples = reference.iter().peekable();
        let mut worst = 0.0_f64;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            // The nominal 1.6 ns sweep takes 800 steps at 2 ps. Bound retries
            // and step-size collapse even when CI only reports wall time.
            assert!(
                sim.stats.accepted + sim.stats.rejected <= 10_000,
                "{timing_marker} {library} exceeded step budget elapsed={:?} \
                 t={} accepted={} rejected={} [{}]",
                start.elapsed(),
                sim.time,
                sim.stats.accepted,
                sim.stats.rejected,
                sim.stats.rejection_reasons
            );
            while let Some(&&(t, v)) = samples.peek() {
                if t > step.end {
                    break;
                }
                let diff = step.node_at(out, (t - step.start) / (step.end - step.start)) - v;
                assert!(diff.is_finite());
                worst = worst.max(diff.abs());
                samples.next();
            }
            if enforce_timing {
                let elapsed = start.elapsed();
                assert!(
                    elapsed.as_secs_f64() < 2.,
                    "{timing_marker} {library} stalled elapsed={elapsed:?} \
                     t={} accepted={} rejected={} [{}]",
                    sim.time,
                    sim.stats.accepted,
                    sim.stats.rejected,
                    sim.stats.rejection_reasons
                );
            }
        }
        assert!(samples.next().is_none());
        let swing = reference
            .iter()
            .map(|p| reference[0].1 - p.1)
            .fold(0., f64::max);
        eprintln!(
            "{timing_marker} default_bipolar_transients {library} elapsed={:?}, \
             {swing:.6} V swing, {:.6} mV max error, {} steps, retries [{}]",
            start.elapsed(),
            1e3 * worst,
            sim.stats.accepted,
            sim.stats.rejection_reasons
        );
        assert!(swing > 0.05 && worst <= 2e-3);
    }
    Ok(())
}
