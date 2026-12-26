//! Exercise the real integrator (including the passive LTRA channel) and
//! replay its accepted launch grid through both versions of the history log.
//! Run the paired timings with
//! `flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve --test v0490_tline_turbo -- --ignored --nocapture`.
use std::{
    hint::black_box,
    ops::Range,
    sync::{Arc, Mutex},
    time::{Duration, Instant},
};
use zams_solve::{hash_state, parse_netlist, Config, DenseStep, Result, Simulator, FNV_OFFSET};

const STEPS: usize = 10_240;
const STOP: f64 = 100e-9;

const DECK: &str = "V1 s 0 PULSE(0 1 0 100p 100p 300p 1n)
Rs s a 38
T1 a 0 b 0 z0=50 td=513p
Rt b 0 88
Ct b 0 45f
R1 s p 42
R2 q 0 50
O1 (p 0 q 0 u 0 v 0) pair
R3 u 0 75
R4 v 0 48
R5 b x 42
R6 y 0 60
O2 (x 0 y 0 n 0 m 0) pair
R7 n 0 75
R8 m 0 46
.model pair MTL(len=0.1 l11=250n l12=50n l22=300n c11=100p c22=100p)
R9 u d 55
O3 d 0 z 0 wire
R10 z 0 77
.model wire LTRA(len=0.02 r=10 l=250n c=100p)";

fn simulator(workers: usize) -> Result<Simulator> {
    let circuit = parse_netlist(DECK)?;
    let config = Config {
        osdi_workers: workers,
        initial_step: 2e-12,
        max_step: 2e-12,
        ..Default::default()
    };
    Simulator::new(circuit, config, vec![], true)
}

// Noncommuting loss matrices force 33 internal flights per mode.
fn cascade(workers: usize) -> Result<Simulator> {
    let circuit = parse_netlist(
        "V1 s 0 PULSE(0 1 0 128p 128p 384p 1n)
Rs s a 50
O1 (a 0 b 0 x 0 y 0) feed
R1 b 0 50
R2 x 0 50
R3 y 0 50
.model feed MTL(len=0.1 r11=10 r12=2 r22=14 l11=250n l12=40n l22=310n c11=110p c12=-8p c22=90p g11=1m g22=2m)",
    )?;
    let config = Config {
        osdi_workers: workers,
        initial_step: 1e-12,
        max_step: 1e-12,
        adaptive: false,
        ..Default::default()
    };
    Simulator::new(circuit, config, vec![], true)
}

fn step(sim: &mut Simulator) -> Result<DenseStep> {
    let (step, events) = sim.step(STOP)?;
    assert!(events.is_empty());
    Ok(step)
}

fn checkpoint(sim: &Simulator) -> Result<Vec<u8>> {
    let mut image = Vec::new();
    sim.save_analog(&mut image)?;
    Ok(image)
}

fn word(data: &mut &[u8]) -> u64 {
    u64::from_le_bytes(data.split_off(..8).unwrap().try_into().unwrap())
}

fn line_section(image: &[u8]) -> &[u8] {
    // The full disk header also includes the worker count.
    let tag = image.windows(8).position(|s| s == b"TLINHST1").unwrap();
    let mut data = &image[tag + 8..];
    let bytes = word(&mut data) as usize;
    &data[..bytes]
}

fn same_step(reference: &Simulator, a: &DenseStep, other: &Simulator, b: &DenseStep) {
    assert_eq!(
        [a.start, a.middle, a.end].map(f64::to_bits),
        [b.start, b.middle, b.end].map(f64::to_bits)
    );
    for (x, y) in [
        (&*a.first, &*b.first),
        (a.stage.as_slice(), b.stage.as_slice()),
        (&*a.last, &*b.last),
        (&*reference.x, &*other.x),
        (reference.accepted_charge(), other.accepted_charge()),
        (reference.accepted_qdot(), other.accepted_qdot()),
    ] {
        assert!(
            x.iter()
                .map(|v| v.to_bits())
                .eq(y.iter().map(|v| v.to_bits())),
            "{}T mismatch at {:.17e}",
            other.config.osdi_workers,
            a.end
        );
    }
    assert_eq!(
        reference.stats.rejection_reasons,
        other.stats.rejection_reasons
    );
    assert_eq!(reference.trajectory_digest(), other.trajectory_digest());
}

fn compare_runs(
    make: fn(usize) -> Result<Simulator>,
    probes: [&str; 2],
    mut observe: impl FnMut(&Simulator, &DenseStep) -> Result<()>,
) -> Result<Simulator> {
    let mut one = make(1)?;
    let mut others = [make(4)?, make(8)?];
    let nodes = probes.map(|name| one.circuit.node(name).unwrap());
    let mut peaks = [0_f64; 2];
    for i in 0..STEPS {
        if i == 3317 {
            // Extend both shared logs, then discard the speculative suffix.
            let sim = &mut others[0];
            let mark = sim.snapshot()?;
            for _ in 0..43 {
                let s = step(sim)?;
                sim.recycle_step(s);
            }
            sim.restore(&mark)?;
        }
        if i == STEPS / 2 {
            let disk = checkpoint(&others[1])?;
            others[1] = make(8)?;
            others[1].restart_analog(disk.as_slice())?;
            assert!(disk == checkpoint(&others[1])?, "checkpoint roundtrip");
        }
        let a = step(&mut one)?;
        observe(&one, &a)?;
        for sim in &mut others {
            let b = step(sim)?;
            same_step(&one, &a, sim, &b);
            sim.recycle_step(b);
        }
        for (peak, node) in peaks.iter_mut().zip(nodes) {
            *peak = peak.max(one.voltage(node).abs());
        }
        one.recycle_step(a);
    }
    assert!(peaks.iter().all(|&v| v > 1e-3));
    assert_eq!(one.stats.accepted, STEPS as u64);
    let disk = checkpoint(&one)?;
    for sim in &others {
        assert!(line_section(&disk) == line_section(&checkpoint(sim)?));
    }
    Ok(one)
}

#[test]
fn long_transient_zero_ulp_reject_retry_and_restart() -> Result<()> {
    // The v0.40.0 release (8f8bfa2fa9c6) hashes every accepted time and
    // unknown by its little-endian binary64 bits, including jump states.
    let mut grid = Grid::default();
    let mixed = compare_runs(simulator, ["m", "z"], |sim, step| grid.record(sim, step))?;
    check_history(&grid);

    let mut dense = FNV_OFFSET;
    let coupled = compare_runs(cascade, ["x", "y"], |_, step| {
        dense = hash_state(dense, step.middle, &step.stage);
        dense = hash_state(dense, step.end, &step.last);
        Ok(())
    })?;
    assert_eq!(word(&mut line_section(&checkpoint(&coupled)?)), 66);
    // Platform differences in hypot and exp rounding can change these goldens.
    if cfg!(all(
        target_os = "linux",
        target_arch = "x86_64",
        target_env = "gnu"
    )) {
        assert_eq!(mixed.stats.lte_rejected, 131);
        assert_eq!(mixed.trajectory_digest(), Some(0xbac9_47fe_9a91_4b88));
        assert_eq!(coupled.trajectory_digest(), Some(0xac0c_4187_ca9a_4330));
        assert_eq!(dense, 0x08fa_e481_c899_7774);
    }
    Ok(())
}

// Capture the actual waves, including the two left and right limits of
// each modal flight. Checkpoints overlap by at least one endpoint so the
// samples that leave the active window are also available for replay.
#[derive(Clone, Copy, Default)]
struct Point {
    time: f64,
    left: [f64; 2],
    right: [f64; 2],
}

#[derive(Default)]
struct Flight {
    td: f64,
    samples: Vec<Point>,
}

#[derive(Default)]
struct Grid {
    flights: [Flight; 5], // T1 and two modes of each MTL
    midpoints: Vec<f64>,
    saved_at: f64,
}

impl Grid {
    fn record(&mut self, sim: &Simulator, step: &DenseStep) -> Result<()> {
        self.midpoints.push(step.time_at(step.middle));
        if sim.time - self.saved_at < 300e-12 && self.midpoints.len() < STEPS {
            return Ok(());
        }
        let image = checkpoint(sim)?;
        let section = &mut line_section(&image);
        assert_eq!(word(section), self.flights.len() as u64);
        for flight in &mut self.flights {
            let td = f64::from_bits(word(section));
            flight.td = td;
            let count = word(section) as usize;
            let offset = self.midpoints.len() + 1 - count;
            assert!(offset <= flight.samples.len(), "gap in captured launches");
            for i in 0..count {
                let [time, a, b, c, d] = std::array::from_fn(|_| f64::from_bits(word(section)));
                if offset + i == flight.samples.len() {
                    flight.samples.push(Point {
                        time,
                        left: [a, b],
                        right: [c, d],
                    });
                } else {
                    assert_eq!(time.to_bits(), flight.samples[offset + i].time.to_bits());
                }
            }
            // Compare the entire retained range against unpruned launches.
            let expired = flight.samples.partition_point(|p| p.time + td < sim.time);
            assert_eq!(offset, expired.saturating_sub(1));
            let breaks = word(section) as usize;
            assert!(breaks <= count);
            section.split_off(..8 * breaks).unwrap();
        }
        assert!(section.is_empty());
        self.saved_at = sim.time;
        Ok(())
    }
}

// Use the solver's private window directly. No benchmark switch in the solver.
#[path = "../src/tline/window.rs"]
mod window;
use window::Window;

trait Log: Default + Clone {
    fn bracket(&self, before: impl Fn(&Point) -> bool) -> (Option<Point>, Option<Point>);
    fn commit(&mut self, last: Point, td: f64, end: f64) -> Option<Point>;
    fn sizes(&self) -> [usize; 3];
}

// Window and history_partition from 8f8bfa2fa9c6. The solver holds the
// preceding step while it appends, so the compaction path is shared.
#[derive(Clone, Default)]
struct Release {
    log: Arc<Mutex<Vec<Point>>>,
    range: Range<usize>,
}

impl Release {
    fn read<R>(&self, f: impl FnOnce(&[Point]) -> R) -> R {
        f(&self.log.lock().unwrap()[self.range.clone()])
    }
}

impl Log for Release {
    fn bracket(&self, before: impl Fn(&Point) -> bool) -> (Option<Point>, Option<Point>) {
        self.read(|s| {
            let (head, tail) = s.split_at(s.len().min(3));
            let i = head
                .iter()
                .position(|v| !before(v))
                .unwrap_or_else(|| head.len() + tail.partition_point(before));
            (s[..i].last().copied(), s.get(i).copied())
        })
    }

    fn commit(&mut self, last: Point, td: f64, end: f64) -> Option<Point> {
        let prev = self.read(|s| s.last().copied());
        let compact = self.range.start > self.range.len();
        if compact {
            assert!(Arc::get_mut(&mut self.log).is_none());
        }
        let mut log = self.log.lock().unwrap();
        if self.range.end != log.len() || compact {
            let mut live = log[self.range.clone()].to_vec();
            drop(log);
            live.push(last);
            self.range = 0..live.len();
            self.log = Arc::new(Mutex::new(live));
        } else {
            log.push(last);
            self.range.end += 1;
            drop(log);
        }
        self.range.start +=
            self.read(|s| s.iter().skip(1).take_while(|p| p.time + td < end).count());
        prev
    }

    fn sizes(&self) -> [usize; 3] {
        let log = self.log.lock().unwrap();
        [self.range.len(), log.len(), log.capacity()]
    }
}

impl Log for Window<Point> {
    fn bracket(&self, before: impl Fn(&Point) -> bool) -> (Option<Point>, Option<Point>) {
        self.bracket(before)
    }
    fn commit(&mut self, last: Point, td: f64, end: f64) -> Option<Point> {
        self.append(last, |p| p.time + td < end, |s| s.last().copied())
    }
    fn sizes(&self) -> [usize; 3] {
        let log = self.log.lock().unwrap();
        // Include inline copies, even during startup.
        let inline = (size_of::<Self>() - size_of::<Release>()) / size_of::<Point>();
        [
            self.range.len(),
            log.len() + inline,
            log.capacity() + inline,
        ]
    }
}

// Same left- and right-limit rule for both logs, including a retry at an
// earlier stage time. The multiplication order is the solver's.
fn delayed(log: &impl Log, last: Point, q: f64, td: f64) -> [f64; 2] {
    if last.time + td <= q {
        return if q == last.time + td && last.time < q {
            last.left
        } else {
            last.right
        };
    }
    let (lo, hi) = log.bracket(|p| p.time + td <= q);
    let hi = hi.unwrap_or(last);
    let Some(lo) = lo else { return hi.left };
    if q == lo.time + td && last.time < q {
        return lo.left;
    }
    let u = ((q - (lo.time + td)) / (hi.time - lo.time)).clamp(0., 1.);
    std::array::from_fn(|k| lo.right[k] + u * (hi.left[k] - lo.right[k]))
}

// Track simultaneous high-water marks outside the timed replay. Each
// history also has one current endpoint outside its append-only log.
fn replay<L: Log, const COUNT: bool>(grid: &Grid, mut record: impl FnMut([u64; 2])) -> [usize; 3] {
    let mut logs = grid.flights.each_ref().map(|_| L::default());
    let mut peak = [0; 3];
    for (i, &mid) in grid.midpoints.iter().enumerate() {
        let mut total = [0; 3];
        let previous = logs.clone();
        for (flight, log) in grid.flights.iter().zip(&mut logs) {
            let last = flight.samples[i];
            let end = flight.samples[i + 1].time;
            let td = flight.td;
            for q in [last.time, mid, end, mid, end, end] {
                record(delayed(log, last, black_box(q), td).map(f64::to_bits));
            }
            let prev = log.commit(last, td, end);
            record(prev.map_or([0; 2], |p| p.right.map(f64::to_bits)));
            if COUNT {
                for (sum, n) in total.iter_mut().zip(log.sizes()) {
                    *sum += n + 1;
                }
            }
        }
        drop(previous);
        for (max, n) in peak.iter_mut().zip(total) {
            *max = (*max).max(n);
        }
    }
    peak
}

fn check_history(grid: &Grid) -> ([usize; 3], [usize; 3]) {
    let mut expected = Vec::new();
    let base = replay::<Release, true>(grid, |v| expected.push(v));
    let mut words = expected.into_iter();
    let fast = replay::<Window<Point>, true>(grid, |v| assert_eq!(Some(v), words.next()));
    assert_eq!(words.next(), None);
    assert_eq!(fast[0], base[0]);
    // At most a quarter of the preceding window can be stale on
    // append, plus four inline copies and one new point per flight.
    assert!(fast[1] <= fast[0] * 5 / 4 + 5 * grid.flights.len());
    assert!(
        fast[1] < base[1] && fast[2] < base[2],
        "{base:?} vs {fast:?}"
    );
    // Treat every endpoint as an arrival, including rounded coincidences.
    // The first outstanding break must survive exactly through its landing.
    for f in &grid.flights {
        let mut breaks = Window::default();
        for p in &f.samples {
            breaks.prune(|&t| t < p.time);
            breaks.push(p.time + f.td);
            let k = f.samples.partition_point(|s| s.time + f.td < p.time);
            assert_eq!(breaks.bracket(|_| false).1, Some(f.samples[k].time + f.td));
        }
    }
    (base, fast)
}

#[test]
#[ignore = "paired release timings, run under flock -x /tmp/zams-bench.lock"]
fn paired_delay_history_benchmark() -> Result<()> {
    const REPLAYS: usize = 32;
    let mut sim = simulator(1)?;
    let mut grid = Grid::default();
    for _ in 0..STEPS {
        let s = step(&mut sim)?;
        grid.record(&sim, &s)?;
        sim.recycle_step(s);
    }
    let (base, fast) = check_history(&grid);
    fn timed<L: Log>(grid: &Grid) -> Duration {
        let t = Instant::now();
        for _ in 0..REPLAYS {
            replay::<L, false>(grid, |v| {
                black_box(v);
            });
        }
        t.elapsed()
    }
    let mut pairs = Vec::new();
    for i in 0..7 {
        let pair = if i % 2 == 0 {
            (timed::<Release>(&grid), timed::<Window<Point>>(&grid))
        } else {
            let opt = timed::<Window<Point>>(&grid);
            (timed::<Release>(&grid), opt)
        };
        pairs.push(pair);
    }
    pairs.sort_by(|(a, b), (c, d)| a.div_duration_f64(*b).total_cmp(&c.div_duration_f64(*d)));
    let (old, new) = pairs[3];
    eprintln!(
        "5 flights × {STEPS} steps × {REPLAYS} replays, median of 7 pairs\n\
         8f8bfa2fa9c6 {old:?}, optimized {new:?}, {:.3}× speedup\n\
         peak history entries [live, stored, reserved] {base:?} -> {fast:?}",
        old.div_duration_f64(new)
    );
    Ok(())
}
