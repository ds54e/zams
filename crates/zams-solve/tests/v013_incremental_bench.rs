//! A final conversion decision changes after an already simulated burst.
//! Run with --nocapture to see the measured warm/cold ratios.
use std::{fs, path::PathBuf, time::Instant};
use zams_solve::{
    incremental_cache::{verify_cold_equivalence, PrefixCacheStore, PrefixInputs},
    linear::Backend,
    CircuitBuilder, Config, Method, Mos1, MosType, Simulator, Source, Switch, GROUND,
};

const NS: f64 = 1e-9;
const STOP: f64 = 100. * NS;
const PREFIX: f64 = 0.90 * STOP;
const LATE: f64 = 0.92 * STOP;
const EARLY: f64 = 0.89 * STOP;
const VDD: f64 = 1.2;
const KP: f64 = 1e-4;

struct CacheDir(PathBuf);

impl Drop for CacheDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn conversion(workers: usize, decision: f64, level: f64, kp: f64) -> zams_solve::Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [vdd, bit, inv, gate, hold] = ["vdd", "bit", "inv", "gate", "hold"].map(|s| b.node(s));
    b.voltage(vdd, GROUND, Source::Dc(VDD));

    // The flat segment up to the decision prevents interpolation of the
    // edited level back into the cached prefix.
    let mut bits = vec![(0., 0.)];
    for i in 0..12 {
        let t = (1. + 7. * f64::from(i)) * NS;
        bits.extend([
            (t, 0.),
            (t + 0.3 * NS, VDD),
            (t + 3. * NS, VDD),
            (t + 3.3 * NS, 0.),
        ]);
    }
    bits.extend([(decision, 0.), (decision + 0.3 * NS, level)]);
    b.voltage(bit, GROUND, Source::Pwl(bits));

    // A two-stage CMOS buffer switches a sampling capacitor onto the rail.
    for (input, output) in [(bit, inv), (inv, gate)] {
        let mut n = Mos1::new(MosType::Nmos, output, input, GROUND, GROUND);
        if input == bit {
            n.kp = kp;
        }
        b.mos1(n);
        b.mos1(Mos1::new(MosType::Pmos, output, input, vdd, vdd));
        b.capacitor(output, GROUND, 20e-15);
    }
    b.switch(Switch {
        p: vdd,
        n: hold,
        control: Some((gate, GROUND)),
        ron: 200.,
        roff: 1e12,
        threshold: 0.6,
        hysteresis: 0.02,
        on: false,
    });
    b.capacitor(hold, GROUND, 200e-15);
    b.resistor(hold, GROUND, 5e3);
    // Independent RC loads behind the hold node supply four Schur blocks per worker.
    for i in 0..16 {
        let load = b.node(&format!("load{i}"));
        b.resistor(hold, load, 1000. + 100. * f64::from(i));
        b.capacitor(load, GROUND, 10e-15);
    }
    let config = Config {
        osdi_workers: workers,
        backend: Backend::Schur {
            border: vec![hold.0],
            num_workers: workers,
        },
        method: Method::SpiceTrap,
        rtol: 5e-4,
        max_step: 0.25 * NS,
        ..Config::default()
    };
    Simulator::new(b.build()?, config, vec![], true)
}

#[test]
fn late_conversion_at_zero_ulp_1t_and_4t() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::temp_dir().join(format!("zams-conversion-{}", std::process::id()));
    fs::create_dir(&path)?;
    let dir = CacheDir(path);
    let store = PrefixCacheStore::new(&dir.0, 2)?;
    let inputs = PrefixInputs::default();
    let mut reference = None;
    for workers in [1, 4] {
        let mut original = conversion(workers, LATE, 0., KP)?;
        assert!(!store.resume(&mut original, PREFIX, &inputs)?);
        original.advance(PREFIX)?;
        let prefix_steps = original.stats.accepted;
        store.save(&original, &inputs)?;
        original.advance(STOP)?;

        // Include construction and disk restore in the warm measurement.
        let start = Instant::now();
        let mut warm = conversion(workers, LATE, VDD, KP)?;
        assert!(store.resume(&mut warm, PREFIX, &inputs)?);
        assert_eq!(warm.time, PREFIX);
        assert_eq!(warm.stats.accepted, prefix_steps);
        warm.advance(STOP)?;
        let warm_s = start.elapsed().as_secs_f64();

        let start = Instant::now();
        let mut cold = conversion(workers, LATE, VDD, KP)?;
        cold.advance(PREFIX)?;
        assert_eq!(cold.stats.accepted, prefix_steps);
        cold.advance(STOP)?;
        let cold_s = start.elapsed().as_secs_f64();

        // A restart restores cumulative counters. Gate on new steps only,
        // and report wall time separately so scheduling cannot fail CI.
        let tail = warm.stats.accepted - prefix_steps;
        let total = cold.stats.accepted;
        eprintln!(
            "{workers}T: {tail}/{total} accepted steps ({:.2}%), warm {warm_s:.4}s / cold {cold_s:.4}s ({:.2}%)",
            100. * tail as f64 / total as f64,
            100. * warm_s / cold_s
        );
        assert!(tail > 0 && 100 * tail <= 12 * total);
        verify_cold_equivalence(&cold, &warm)?;
        if let Some(one_thread) = &reference {
            verify_cold_equivalence(one_thread, &warm)?;
        }
        let load = warm.circuit.node("load15").unwrap();
        assert!(warm.voltage(load) - original.voltage(load) > 1.);
        reference = Some(warm);

        for (change, mut invalid) in [
            ("89 ns decision", conversion(workers, EARLY, VDD, KP)?),
            (
                "one ULP in NMOS kp",
                conversion(workers, LATE, 0., KP.next_up())?,
            ),
        ] {
            let cache_hit = store.resume(&mut invalid, PREFIX, &inputs)?;
            assert!(!cache_hit, "{workers}T stale hit after {change}");
            assert_eq!(invalid.time, 0.);
            assert_eq!(invalid.stats.accepted, 0);
        }
    }
    Ok(())
}
