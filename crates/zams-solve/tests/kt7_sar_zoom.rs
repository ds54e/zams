#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use std::time::{Duration, Instant};
use zams_solve::{sar_zoom::*, *};

fn analytic(b: SarZoomBoundary) -> Result<bool> {
    Ok(b.j_pos_a >= b.j_neg_a)
}

fn midpoint(code: u16, config: SarZoomConfig) -> f64 {
    (f64::from(code) + 0.5) * config.vref_v / f64::from(1u32 << config.n_bits)
}

#[test]
fn analytic_full_range_and_rollback() -> Result<()> {
    let cfg = SarZoomConfig::default();
    let mut fast = 0;
    let mut zoom = 0;
    for code in 0..1024 {
        let mut controller = SarZoomController::new(cfg, midpoint(code, cfg))?;
        // Move the rollback point across the entire conversion, including the
        // transition into the hysteresis band and the unconditional LSB tail.
        for _ in 0..code % 10 {
            controller.step(analytic)?.unwrap();
        }
        let point = controller.snapshot();
        let result = controller.convert(analytic)?;
        assert_eq!(result.0, code);
        assert_eq!(result.1.total_decisions, 10);
        assert_eq!(
            result.1.fast_rnm_decisions + result.1.spice_zoom_decisions,
            10
        );
        fast += result.1.fast_rnm_decisions;
        zoom += result.1.spice_zoom_decisions;
        controller.restore(point);
        // Deliberately disagree at the last (forced SPICE) bit. The external
        // verdict must change the code and digest, and both must roll back.
        for _ in code % 10..9 {
            controller.step(analytic)?.unwrap();
        }
        let alternate = controller.convert(|b| Ok(!analytic(b)?))?;
        assert_eq!(alternate.0, code ^ 1);
        assert_ne!(alternate.2, result.2);
        controller.restore(point);
        assert_eq!(controller.snapshot(), point);
        assert_eq!(controller.convert(analytic)?, result, "replay code {code}");
    }
    println!("analytic 1024/1024 exact and replayed; fast={fast} zoom={zoom}");
    assert!(fast >= zoom);
    Ok(())
}

#[test]
fn hysteresis_holds_zoom_until_exit_threshold() -> Result<()> {
    let cfg = SarZoomConfig {
        zoom_window_v: 0.012,
        ..Default::default()
    };
    // At bit 5 this input is within 12 mV. At bit 4 it lies between
    // 12 and 14 mV. Without hysteresis the controller would switch twice.
    let run = |config| -> Result<_> {
        let mut sar = SarZoomController::new(config, midpoint(26, cfg))?;
        let mut decisions = vec![];
        while let Some(d) = sar.step(analytic)? {
            decisions.push(d);
        }
        Ok(decisions)
    };
    let held = run(cfg)?;
    let chatter = run(SarZoomConfig {
        hysteresis_v: 0.,
        ..cfg
    })?;
    assert_eq!(held[4].mode, ZoomMode::SpiceZoom);
    assert!(
        (cfg.zoom_window_v..cfg.zoom_window_v + cfg.hysteresis_v).contains(&held[5].v_diff.abs())
    );
    assert_eq!(held[5].mode, ZoomMode::SpiceZoom);
    assert_eq!(chatter[5].mode, ZoomMode::FastRnm);
    assert_eq!(chatter[6].mode, ZoomMode::SpiceZoom);
    // A near-MSB decision can leave zoom once the next trial moves far away.
    let mut exit = SarZoomController::new(cfg, midpoint(512, cfg))?;
    assert!(exit.step(analytic)?.unwrap().zoomed_spice);
    assert!(
        !exit
            .step(|_| panic!("unexpected oracle call"))?
            .unwrap()
            .zoomed_spice
    );
    Ok(())
}

#[test]
fn one_and_sixteen_bit_conversions_include_endpoints() -> Result<()> {
    for n_bits in [1, 16] {
        let cfg = SarZoomConfig {
            n_bits,
            ..Default::default()
        };
        let max = ((1u32 << n_bits) - 1) as u16;
        for (vin, expected) in [
            (0., 0),
            (cfg.vref_v / 2., 1 << (n_bits - 1)),
            (cfg.vref_v, max),
        ] {
            let (code, stats, _) = SarZoomController::new(cfg, vin)?.convert(analytic)?;
            assert_eq!(code, expected);
            assert_eq!(stats.total_decisions, u64::from(n_bits));
        }
    }
    Ok(())
}

#[test]
fn rejects_invalid_config() {
    let c = SarZoomConfig::default();
    for cfg in [
        SarZoomConfig { vref_v: 0., ..c },
        SarZoomConfig { vref_v: -1., ..c },
        SarZoomConfig {
            vref_v: f64::NAN,
            ..c
        },
        SarZoomConfig { n_bits: 0, ..c },
        SarZoomConfig { n_bits: 17, ..c },
        SarZoomConfig {
            zoom_window_v: -0.01,
            ..c
        },
        SarZoomConfig {
            hysteresis_v: -0.01,
            ..c
        },
        SarZoomConfig {
            pre_roll_s: -1.,
            ..c
        },
    ] {
        assert!(SarZoomController::new(cfg, 0.6).is_err());
    }
}

#[test]
fn norton_handoff_matches_coarse_decision() -> Result<()> {
    let cfg = SarZoomConfig {
        always_zoom_lsb_bits: 0,
        ..Default::default()
    };
    for input in [0.25, 0.75] {
        let fast = SarZoomController::new(cfg, input)?
            .step(|_| panic!("unexpected oracle"))?
            .unwrap();
        let full = SarZoomConfig {
            always_zoom_lsb_bits: cfg.n_bits,
            ..cfg
        };
        let mut zoom = SarZoomController::new(full, input)?;
        let point = zoom.snapshot();
        assert!(zoom
            .step(|_| Err(api::AmsError::ProtocolViolation("oracle failed".into())))
            .is_err());
        assert_eq!(zoom.snapshot(), point);
        let decision = zoom
            .step(|b| {
                assert_eq!(b.pre_roll_s, cfg.pre_roll_s);
                let mut circuit = CircuitBuilder::new();
                let pos = circuit.node("pos");
                let neg = circuit.node("neg");
                b.stamp(&mut circuit, pos, neg);
                let sim = Simulator::new(circuit.build()?, Config::default(), vec![], true)?;
                let measured = sim.voltage(pos) - sim.voltage(neg);
                assert!((measured - fast.v_diff).abs() < 1e-8);
                Ok(measured >= 0.)
            })?
            .unwrap();
        assert!(decision.zoomed_spice && !fast.zoomed_spice);
        assert_eq!(fast.bit, decision.bit);
    }
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn strongarm_psp103_parity_and_speedup() -> Result<()> {
    let adaptive = SarZoomConfig::default();
    let full = SarZoomConfig {
        always_zoom_lsb_bits: adaptive.n_bits,
        ..adaptive
    };
    let dir = osdi_dir::osdi_dir().join("oracle/kt5");
    let src = std::fs::read_to_string(dir.join("kt5_comp_sensitivity.sp")).unwrap();
    // Replace the fixture's two ideal input sources with the controller's
    // matched Norton drives and use its reset duration for the clock delay.
    let src = src
        .lines()
        .filter(|line| !(line.starts_with("Vvip ") || line.starts_with("Vvin ")))
        .map(|line| {
            if line.starts_with("Vclk ") {
                line.replace("200p", &adaptive.pre_roll_s.to_string())
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let d = parse_spice_str(&src, Some(&dir))?;
    let cfg = d.transient_config()?;
    let strongarm = |boundary: SarZoomBoundary| -> Result<bool> {
        assert_eq!(boundary.pre_roll_s, adaptive.pre_roll_s);
        let mut circuit = unsafe { d.circuit_builder() }?;
        let pos = circuit.node("vip");
        let neg = circuit.node("vin");
        boundary.stamp(&mut circuit, pos, neg);
        let outp = circuit.node("outp");
        let outn = circuit.node("outn");
        let mut sim = Simulator::new(circuit.build()?, cfg.clone(), vec![], true)?;
        sim.advance(boundary.pre_roll_s + 1.3e-9)?;
        let differential = sim.voltage(outp) - sim.voltage(outn);
        assert!(
            differential.abs() > 1.,
            "unresolved StrongARM outputs: {differential} V"
        );
        Ok(differential > 0.)
    };

    // Stratify across 64 bins, varying the low bits and including the carry boundaries.
    let mut elapsed = [Duration::ZERO; 2];
    let mut fast = 0;
    let mut zoom = 0;
    for bin in 0u16..64 {
        let code = match bin {
            0 | 16 | 32 | 48 => bin * 16,
            15 | 31 | 47 | 63 => bin * 16 + 15,
            _ => bin * 16 + ((bin * 11 + 5) % 16),
        };
        let first = usize::from(bin % 2);
        let mut codes = [0; 2];
        for k in [first, 1 - first] {
            let config = [adaptive, full][k];
            let start = Instant::now();
            let (actual, stats, _) =
                SarZoomController::new(config, midpoint(code, config))?.convert(strongarm)?;
            elapsed[k] += start.elapsed();
            if k == 0 {
                fast += stats.fast_rnm_decisions;
                zoom += stats.spice_zoom_decisions;
            } else {
                assert_eq!(stats.spice_zoom_decisions, 10);
            }
            codes[k] = actual;
        }
        assert_eq!(codes, [code; 2], "input code {code}");
    }
    let speedup = elapsed[1].div_duration_f64(elapsed[0]);
    println!("StrongARM 64/64 exact: adaptive={:.9}s full={:.9}s speedup={speedup:.9}x fast={fast}/640 ({:.5}%) zoom={zoom}/640 ({:.5}%)",
        elapsed[0].as_secs_f64(), elapsed[1].as_secs_f64(), fast as f64 / 6.4, zoom as f64 / 6.4);
    assert!(speedup > 1.);
    Ok(())
}
