//! Optional live qualification using the same TT cards and adapter as the
//! solver's existing chain tests. Never replace a missing kit with a mock.
use super::{parse_spice_str, trajectory, Circuit, Config, Origin, Result, Verdict};
use std::fmt::Write;

const CHAIN: &str = include_str!("../../tests/support/v0161/sky_chain.sp");

fn sky130(text: &str) -> Result<Option<Circuit>> {
    let dir = crate::osdi_dir::osdi_dir();
    for line in CHAIN.lines() {
        let mut words = line.split_whitespace();
        if matches!(words.next(), Some("pre_osdi" | ".include")) {
            let path = dir.join(words.next().unwrap());
            if !path.is_file() {
                eprintln!("SKY130 INCOMPLETE, missing {}", path.display());
                return Ok(None);
            }
        }
    }
    let c = parse_spice_str(text, Some(&dir))?.build_bsim4_fixture()?;
    assert!(c.traits().osdi && c.stateful());
    Ok(Some(c))
}

fn history(saved: &super::NativeImage) -> Vec<u64> {
    let mut bits = vec![];
    for (device, image) in saved.iter() {
        bits.extend([*device as u64, image.epoch()]);
        bits.extend(
            image
                .state_values()
                .iter()
                .chain(image.prev_solve())
                .map(|x| x.to_bits()),
        );
    }
    bits
}

#[test]
fn chain_replays_device_history_on_both_sides_of_each_probe() -> Result<()> {
    let Some(c) = sky130(CHAIN)? else {
        return Ok(());
    };
    let trace = trajectory(
        c,
        Config {
            initial_step: 2e-12,
            max_step: 2e-12,
            ..Default::default()
        },
        55e-12,
    )?;
    let mut passed = [0; 2];
    let last = trace.last().unwrap();
    assert_eq!(last.origin, Origin::Accepted);
    assert!(trace.iter().any(|s| s.origin == Origin::Rejected));
    for state in &trace {
        let v = state.direction(&[("in", 1.)]);
        let before = history(&state.circuit.native_snapshot().unwrap());
        assert!(!before.is_empty());
        // Restoring an old point must install that point's history, then
        // leave the live worker at the end of the trajectory.
        let restored = state.sample(|c| Ok(history(&c.native_snapshot().unwrap())))?;
        assert_eq!(restored, history(state.image.as_ref().unwrap()));
        let reports = state.probe(&v);
        assert_eq!(before, history(&state.circuit.native_snapshot().unwrap()));
        for (k, report) in reports.iter().enumerate() {
            // In cutoff the gate direction can have unresolved leakage.
            // At mid-slew require positive evidence on both laws.
            if state.origin == Origin::Accepted && state.t == last.t {
                assert_eq!(report.verdict, Verdict::Pass, "{report:?}");
            }
            assert!(
                matches!(report.verdict, Verdict::Pass | Verdict::Unknown),
                "{:?} {} {report:?}",
                state.origin,
                state.t
            );
            passed[k] += usize::from(report.verdict == Verdict::Pass);
        }
    }
    // At mid-slew perturb the strongest device response to Vin. Exclude
    // the ideal voltage constraint, whose unit coefficient dominates Jv.
    let col = last.circuit.node("in").unwrap().0;
    let v = last.direction(&[("in", 1.)]);
    let (mut j, q) = last.jacobians()?;
    let [clean, _] = last.compare(&v, [&j, &q])?;
    assert_eq!(clean.verdict, Verdict::Pass, "{clean:?}");
    let row = (0..v.len())
        .filter(|&r| !last.circuit.source_branch(r) && !last.circuit.is_osdi_flow_unknown(r))
        .max_by(|&a, &b| j.get(a, col).abs().total_cmp(&j.get(b, col).abs()))
        .unwrap();
    let entry = j.get(row, col);
    assert_ne!(entry, 0.);
    j.add(row, col, 0.01 * entry);
    let [bad, _] = last.compare(&v, [&j, &q])?;
    assert_eq!(bad.verdict, Verdict::Fail, "{bad:?}");
    eprintln!("SKY130 mid-slew J +1% {bad:?}");
    eprintln!(
        "SKY130 {} points J pass={} Q pass={}",
        trace.len(),
        passed[0],
        passed[1]
    );
    Ok(())
}

#[test]
fn nominal_nfet_m_equals_parallel_tt_devices() -> Result<()> {
    // Use the unedited foundry wrapper and its nominal (zero mismatch)
    // parameters. Equal voltage clamps remove load-line movement.
    let header = CHAIN.split_once("Vdd ").unwrap().0;
    let mut text = format!("{header}Vg g 0 1.2\n");
    // Keep each multiplier adjacent to its copies in canonical assembly order.
    for k in [2, 3, 7] {
        let cell = "g 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15";
        writeln!(
            text,
            "Vm{k} d{k} 0 1\nVp{k} p{k} 0 1\nX{k}m d{k} {cell} m={k}"
        )
        .unwrap();
        for i in 0..k {
            writeln!(text, "X{k}p{i} p{k} {cell}").unwrap();
        }
    }
    let Some(c) = sky130(&text)? else {
        return Ok(());
    };
    let state = super::State::dc(c)?;
    // Begin at 8 mV so the quadratic region spans two decades before
    // cancellation dominates the centered difference.
    for report in state.probe(&state.direction(&[("g", 8.)])) {
        assert_eq!(report.verdict, Verdict::Pass, "{report:?}");
    }
    let (c, x) = (&state.circuit, &state.x);
    let mut device = 0;
    for k in [2, 3, 7] {
        // Freeze the full solved bias, including internal body voltages.
        // Compare intrinsic Id, gm and gds before MNA summation. Identical
        // copies have a correctly rounded sum of k times one copy.
        let bias: Vec<_> = c
            .osdi_probe_arena(device)?
            .scatter()
            .local_to_external
            .iter()
            .map(|&row| x[row as usize])
            .collect();
        let intrinsic = |i| -> Result<_> {
            Ok(c.osdi_probe_arena(i)?
                .dc_opvars(&bias, ["ng_id", "gm", "gds"])
                .map_err(crate::circuit::native_error)?
                .map(Option::unwrap))
        };
        let unit = intrinsic(device + 1)?;
        assert!(unit[0] > 1e-6 && unit[1] > 0. && unit[2] > 0.);
        assert_eq!(c.osdi_width_multiplier(device)?, k as f64);
        assert_eq!(intrinsic(device)?, unit.map(|y| y * k as f64), "m={k}");
        for i in 1..=k {
            assert_eq!(c.osdi_width_multiplier(device + i)?, 1.);
            assert_eq!(intrinsic(device + i)?, unit);
        }
        device += k + 1;
        let current = |name| -x[c.branch(&format!("v{name}{k}")).unwrap().0];
        let (one, many) = (current('m'), current('p'));
        assert!(many > 1e-6);
        eprintln!("SKY130 m={k} {one:e} {many:e}");
        // Each separate body network contributes its own rounding.
        assert!(
            one.to_bits().abs_diff(many.to_bits()) <= 16,
            "m={k} {one:e} {many:e}"
        );
    }
    Ok(())
}

#[test]
fn tt_model_tnom_and_scalar_temperature_override() -> Result<()> {
    let header = CHAIN.split_once("Vdd ").unwrap().0;
    let card = |options| {
        format!("{header}{options}\nVd d 0 1\nVg g 0 1.2\nXn d g 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15")
    };
    let Some(c) = sky130(&card(".option temp=27"))? else {
        return Ok(());
    };
    let current = |c: Circuit| -> Result<_> {
        Ok(-c.dc(0., &super::Backend::Auto)?[c.branch("vd").unwrap().0])
    };
    let cold = current(c)?;
    let hot = current(sky130(&card(".option temp=77"))?.unwrap())?;
    // The TT card already has an explicit TNOM. The outer default cannot
    // change it, and scalar .temp takes precedence over .option temp.
    let same = current(sky130(&card(".temp 77\n.option temp=27 tnom=55"))?.unwrap())?;
    assert_eq!(
        super::s0::temperature(cold, hot, &[same]),
        Verdict::Pass,
        "{cold} {hot} {same}"
    );
    Ok(())
}
