//! Shared observations for the MC and PVT worker tests. Keep all samples
//! before CSV formatting, including branch currents and both AC components.
use super::{Circuit, LoadedDeck, ModelCache, Path, Result};
use crate::{measure, sim, Exit};
use zams_solve::linear::Backend;

pub const ORDERS: [[usize; 4]; 2] = [[0, 1, 2, 0], [0, 2, 1, 0]];
pub const LOAD: &str = "Vg gate 0 DC 0.75 AC 1
R1 dd out 100
I1 out 0 PWL(0 0 1m 1m 3m 0)
.tran 1m 4m
.meas tran vfinal find v(out) at=4m
.end";

pub fn build(dir: &Path, name: &str, flags: &[&str]) -> Result<String> {
    let mocks = Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    let path = dir.join(format!("{name}.osdi"));
    assert!(std::process::Command::new("cc")
        .args(["-shared", "-fPIC"])
        .args(flags)
        .arg(mocks.join(format!("mock_{name}.c")))
        .args(["-lm", "-o"])
        .arg(&path)
        .status()?
        .success());
    Ok(path.display().to_string())
}

pub fn libraries(dir: &Path) -> Result<String> {
    // At delvto=0.003 only the full DC qualification detects the wrong
    // Jacobian. A stale certificate would let the transient witness pass.
    let mos = build(dir, "mos4", &["-DCERTIFICATE_FAULTS"])?;
    // The accept hook produces a real warning outside transient analysis.
    let hooks = build(dir, "compat", &["-DSTRIDE=400", "-DACCEPT_PROBE"])?;
    Ok(format!("{mos},{hooks}"))
}

pub fn counts(cache: &ModelCache) -> (usize, usize) {
    cache.builder.lock().unwrap().entry_counts()
}

#[derive(Debug, PartialEq)]
pub struct Trial {
    pub exit: Exit,
    diagnostic: String,
    warnings: [Vec<String>; 2],
    samples: Option<Samples>,
}

impl Trial {
    pub fn qualification(&self) -> &zams_osdi::PurityReport {
        &self.samples.as_ref().unwrap().qualification
    }
}

#[derive(Debug, PartialEq)]
struct Samples {
    qualification: zams_osdi::PurityReport,
    temperature: u64,
    op: Vec<u64>,
    dc: Vec<u64>,
    ac: Vec<u64>,
    wave: Vec<u64>,
    measurements: Vec<u64>,
}

pub fn observe(
    deck: &LoadedDeck,
    circuit: Result<Circuit>,
    classify: impl FnOnce(&(dyn std::error::Error + 'static)) -> Exit,
) -> Result<Trial> {
    let warnings = [false, true].map(|tran| deck.osdi_warnings(tran).collect::<Vec<_>>());
    assert!(warnings[0].iter().any(|w| w.contains("accept")));
    assert!(warnings[1].is_empty());
    let mut c = match circuit {
        Ok(c) => c,
        Err(e) => {
            return Ok(Trial {
                exit: classify(e.as_ref()),
                diagnostic: e.to_string(),
                warnings,
                samples: None,
            })
        }
    };
    let qualification = c.osdi_qualification(0).unwrap().clone();
    let temperature = c.osdi_temperature_c(0).unwrap().to_bits();
    let op = c.operating_point(None, None, &Backend::Auto)?;
    let mut dc = Vec::new();
    for point in c.dc_sweep_values("vg", &[0.5, 0.7, 0.9], &Backend::Auto)? {
        dc.push(point.value.to_bits());
        dc.extend(point.x.into_iter().map(f64::to_bits));
    }
    let mut ac = Vec::new();
    for point in c.map_ac_frequencies(&[1., 10., 100.], None, 1, &Backend::Auto, |p| p)? {
        ac.push(point.frequency_hz.to_bits());
        for v in point.x {
            ac.extend([v.re.to_bits(), v.im.to_bits()]);
        }
    }
    let stop = deck.tran.unwrap().1;
    let (mut config, _) = sim::measurement_config(deck, &c, &Default::default(), stop)?;
    config.osdi_workers = 1;
    let r = deck.resistances(&c)?;
    let mut sim = sim::start_transient(deck, c, config, &r)?;
    let mut readings = measure::start_deck(deck, "tran", &sim.circuit)?;
    measure::sample_at(&mut readings, &sim.circuit, sim.time, &sim.x)?;
    let mut wave = Vec::new();
    let mut record = |sim: &zams_solve::Simulator| {
        wave.push(sim.time.to_bits());
        wave.extend(sim.x.iter().map(|x| x.to_bits()));
    };
    record(&sim);
    let jumps = sim::prepare_transient(&mut sim, deck, &r)?;
    sim::advance(
        &mut sim,
        deck,
        stop,
        &jumps,
        &r,
        &mut readings,
        |sim, _, _, _| {
            record(sim);
            Ok(())
        },
    )?;
    assert_eq!(readings.len(), 1);
    Ok(Trial {
        exit: Exit::Ok,
        diagnostic: String::new(),
        warnings,
        samples: Some(Samples {
            qualification,
            temperature,
            op: op.into_iter().map(f64::to_bits).collect(),
            dc,
            ac,
            wave,
            measurements: readings
                .iter()
                .map(|r| r.value().unwrap().to_bits())
                .collect(),
        }),
    })
}

pub fn check_references(cold: &[Trial], failure: Exit) {
    let x = cold[0].samples.as_ref().unwrap();
    let y = cold[1].samples.as_ref().unwrap();
    assert_ne!(x.op, y.op);
    assert_ne!(x.dc, y.dc);
    assert_ne!(x.ac, y.ac);
    assert_ne!(x.wave, y.wave);
    assert_ne!(x.measurements, y.measurements);
    assert_eq!(cold[2].exit, failure, "{:?}", cold[2]);
    assert!(cold[2].diagnostic.contains("dF/dV"), "{:?}", cold[2]);
}
