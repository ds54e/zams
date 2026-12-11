//! Standalone C-ABI bridge exposing `zams-solve`'s exact `AnalogSolverBridge` +
//! `VpiSolverAdapter` state machine
//! for live closed-loop execution under Icarus Verilog (`iverilog` / `vvp`).
use std::ffi::{CStr, c_char, c_int};
use zams_api::{
    AmsDriverHandle, AmsError, AmsSignalId, AmsValue, BoundaryChange, Coupling, PhysTime, SvTick,
};
use zams_solve::{
    AnalogSolverBridge, CircuitBuilder, Config, GROUND, Logic, Simulator as Analog, Source, SsL2e,
    Threshold, benchmarks::*, cross,
};

type EmitFn = extern "C" fn(c_int);

fn tick(k: u64) -> PhysTime {
    PhysTime::at(SvTick(k))
}

#[derive(Default)]
struct LockWindow {
    edges: u64,
    first: PhysTime,
    last: PhysTime,
    end: u64,
    tick_sec: f64,
}

impl LockWindow {
    fn new(end: u64, tick_sec: f64) -> Self {
        Self {
            edges: 0,
            first: tick(0),
            last: tick(0),
            end,
            tick_sec,
        }
    }

    fn observe(&mut self, at: PhysTime) {
        if self.end >= 2_000_000 && at >= tick(self.end - 2_000_000) {
            if self.edges == 0 {
                self.first = at;
            }
            self.edges += 1;
            self.last = at;
        }
    }

    fn hz(&self) -> f64 {
        if self.edges < 2 {
            return 0.0;
        }
        (self.edges - 1) as f64 / self.last.diff_sec(self.first, self.tick_sec)
    }
}

pub struct BridgeCtx {
    lock: Option<LockWindow>,
    adapter: VpiSolverAdapter,
    end: u64,
    search_ticks: u64,
    bits: u32,
    prior: Option<u32>,
    wake: PhysTime,
    phi: PhysTime,
    error: Option<String>,
}

impl BridgeCtx {
    fn run(&mut self, now: u64, settle: bool, value: u32, emit: EmitFn) -> Result<u64, AmsError> {
        let center = tick(now);
        let at = if settle {
            self.phi.max(center)
        } else if self.phi < center {
            center
        } else {
            self.wake.max(center)
        };
        let events = if settle && self.prior != Some(value) {
            let mask = self.prior.map_or((1u32 << self.bits) - 1, |v| v ^ value);
            let changes = (0..self.bits)
                .filter(|j| mask & (1u32 << j) != 0)
                .map(|j| BoundaryChange {
                    slot: j,
                    value: AmsValue::from_u64(1, u64::from((value >> j) & 1)),
                    strength: vec![if (value >> j) & 1 == 0 {
                        (-6, -6)
                    } else {
                        (6, 6)
                    }],
                    forced_bits: vec![0],
                })
                .collect::<Vec<_>>();
            self.prior = Some(value);
            self.adapter.put_digital(at, &changes)?
        } else {
            self.adapter.step_to(at)?
        };
        self.phi = at;
        for e in events {
            let high = e.drive.value == AmsValue::scalar_1();
            if high {
                if let Some(lock) = &mut self.lock {
                    lock.observe(e.at);
                }
            }
            emit(c_int::from(high));
        }
        self.adapter.seal_at(SvTick(now), at)?;
        if at >= tick(self.end) {
            return Ok(u64::MAX);
        }
        let limit = tick(now.saturating_add(self.search_ticks).min(self.end));
        self.wake = self.adapter.next_event_time(limit)?.unwrap_or(limit);
        if !settle && at == center && self.wake.tick_rn()?.0 == now {
            return Ok(u64::MAX - 1);
        }
        Ok(self.wake.tick_rn()?.0)
    }
}

fn build_sync(depth: usize, end_ticks: u64, driver: AmsDriverHandle) -> AnalogSolverBridge {
    let mut c = CircuitBuilder::new();
    let supply = c.node("vdd");
    let pad = c.node("pad");
    c.voltage(supply, GROUND, Source::Dc(1.0));
    c.resistor(pad, GROUND, 1e4);
    let mut d = SsL2e::new(supply, pad, GROUND, 50.0, Coupling::Pin4);
    d.drive(0.0, Logic::Low, 6, 6);
    let id = c.l2e(d);
    let cmp = cross(
        pad,
        Threshold::Absolute {
            low: 0.5,
            high: 0.5,
        },
        0,
        1,
        driver,
    );
    let sim = Analog::new(
        c.build().unwrap(),
        Config {
            initial_step: 1e-9,
            max_step: 1e-9,
            adaptive: false,
            ..Default::default()
        },
        vec![cmp],
        false,
    )
    .unwrap();
    let mut b = AnalogSolverBridge::new(sim, 1e-9, 128).unwrap();
    b.set_speculation_depth(depth);
    b.bind_input(0, id).unwrap();
    b.stop_at(tick(end_ticks)).unwrap();
    b
}

#[no_mangle]
pub unsafe extern "C" fn kt5b_solver_create(
    case_name: *const c_char,
    depth: u32,
    end_ticks: u64,
    sar_samples: u32,
    driver_net_id: usize,
) -> *mut BridgeCtx {
    let name = unsafe { CStr::from_ptr(case_name) }.to_str().unwrap_or("");
    let depth = (depth as usize).max(1);
    let driver = AmsDriverHandle {
        net: AmsSignalId(driver_net_id),
        ordinal: 0,
    };

    let (bridge, tick_sec, end, bits, lock) = match name {
        "sync" => {
            let end = if end_ticks == 0 { 20_000 } else { end_ticks };
            (build_sync(depth, end, driver), 1e-9, end, 1, None)
        }
        "sar" => {
            let samples = if sar_samples == 0 { 1024 } else { sar_samples as usize };
            let period = SarBenchConfig::default().bit_period_ticks;
            let end = if end_ticks == 0 {
                samples as u64 * 11 * period
            } else {
                end_ticks
            };
            let cfg = SarBenchConfig {
                num_samples: samples,
                cmp_driver: driver,
                speculation_depth: depth,
                ..Default::default()
            };
            let (mut b, _) = build_sar_sweep(&cfg, &sar_sine_inputs_lsb(samples)).unwrap();
            b.stop_at(tick(end)).unwrap();
            (b, 1e-9, end, 10, None)
        }
        "pll" => {
            let end = if end_ticks == 0 { 10_000_000 } else { end_ticks };
            let tick_sec = PllConfig::default().tick_sec;
            let cfg = PllConfig {
                duration_sec: end as f64 * tick_sec,
                speculation_depth: depth,
                vco_driver: driver,
                ..Default::default()
            };
            let (mut b, _) = build_cp_pll(&cfg).unwrap();
            b.stop_at(tick(end)).unwrap();
            (b, tick_sec, end, 2, Some(LockWindow::new(end, tick_sec)))
        }
        other => panic!("unknown kt5b bridge case: {other}"),
    };

    let search_ticks = ((bridge.simulator().config.max_step / tick_sec).ceil() as u64).max(1);
    let ctx = Box::new(BridgeCtx {
        lock,
        adapter: VpiSolverAdapter::new(bridge, [0]),
        end,
        search_ticks,
        bits,
        prior: None,
        wake: tick(0),
        phi: tick(0),
        error: None,
    });
    Box::into_raw(ctx)
}

#[no_mangle]
pub unsafe extern "C" fn kt5b_solver_advance(
    ctx: *mut BridgeCtx,
    now: u64,
    settle: c_int,
    value: u32,
    emit: EmitFn,
) -> u64 {
    let ctx = unsafe { &mut *ctx };
    if ctx.error.is_some() {
        return u64::MAX;
    }
    match ctx.run(now, settle != 0, value, emit) {
        Ok(next) => next,
        Err(e) => {
            eprintln!("KT5B_BRIDGE_ERR at tick {now}: {e}");
            ctx.error = Some(format!("at tick {now}: {e}"));
            u64::MAX
        }
    }
}

#[no_mangle]
pub unsafe extern "C" fn kt5b_solver_finish(
    ctx: *mut BridgeCtx,
    traj_hash: *mut u64,
    event_hash: *mut u64,
    boundary_events: *mut u64,
    f_locked_hz: *mut f64,
    had_error: *mut c_int,
) {
    let ctx = unsafe { Box::from_raw(ctx) };
    let b = ctx.adapter.bridge();
    unsafe {
        *traj_hash = b.committed_trajectory_hash();
        *event_hash = b.event_hash();
        *boundary_events = b.metrics().boundary_events;
        *f_locked_hz = ctx.lock.as_ref().map_or(0.0, LockWindow::hz);
        *had_error = c_int::from(ctx.error.is_some() || ctx.phi != tick(ctx.end));
    }
}
