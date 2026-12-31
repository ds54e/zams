//! Historical witnesses for 01918375. Keep these tests runnable on its parent.
use super::Verdict;
use crate::{linear::Backend, parse_netlist, Result};

fn current(cards: &str) -> Result<f64> {
    let c = parse_netlist(&format!("* unit bias\nVbias a 0 1\n{cards}"))?;
    Ok(-c.dc(0., &Backend::Auto)?[c.branch("vbias").unwrap().0])
}

#[test]
fn parallel_copies_and_last_local_m_are_exact() -> Result<()> {
    // Dyadic conductance makes both assembly orders exactly representable.
    for k in [2, 3, 7] {
        let copies: String = (0..k).map(|i| format!("R{i} a 0 1024\n")).collect();
        let parallel = current(&copies)?;
        assert_eq!(parallel, f64::from(k) / 1024.);
        for prefix in ["", "m=11 "] {
            let single = current(&format!("R1 a 0 1024 {prefix}M={k}"))?;
            assert_eq!(single.to_bits(), parallel.to_bits(), "{prefix}M={k}");
        }
    }
    Ok(())
}

pub(super) fn temperature(cold: f64, hot: f64, equivalent: &[f64]) -> Verdict {
    if equivalent.is_empty() || ![cold, hot].iter().chain(equivalent).all(|x| x.is_finite()) {
        Verdict::Incomplete
    } else if (hot - cold).abs() <= 1e-10 * hot.abs().max(cold.abs()) {
        Verdict::Vacuous
    } else if equivalent
        .iter()
        .all(|i| (i - hot).abs() <= 1e-12 * hot.abs())
    {
        Verdict::Pass
    } else {
        Verdict::Fail
    }
}

#[test]
fn local_tnom_and_temperature_activation() -> Result<()> {
    // The resistor uses its declaring scope's TNOM, even inside a cell
    // called from a deck with a different default.
    let cell = |ambient, local, tc| {
        current(&format!(
            ".option tnom=25 temp={ambient}\n.subckt sensor p\n.option tnom=60\n\
         R1 p 0 1k tc1={tc} {local}\n.ends\nX1 a sensor"
        ))
    };
    for (tc, expected) in [(0.005, Verdict::Pass), (0., Verdict::Vacuous)] {
        let cold = cell(35, "", tc)?;
        let hot = cell(75, "", tc)?;
        let equivalent = [
            cell(35, "dtemp=40", tc)?,
            cell(35, "temp=75", tc)?,
            1. / (1000. * (1. + tc * (75. - 60.))),
        ];
        assert_eq!(
            temperature(cold, hot, &equivalent),
            expected,
            "{cold} {hot} {equivalent:?}"
        );
    }
    Ok(())
}

#[test]
fn bjt_absolute_temperature_wins_over_dtemp_and_model_tnom_wins_over_default() -> Result<()> {
    let current = |ambient, global_nominal, model: &str, instance: &str| -> Result<_> {
        let c = parse_netlist(&format!(
            ".option temp={ambient} tnom={global_nominal}\nVcc c 0 2\nVb b 0 0.65\n\
             .model gain npn(is=1e-15 bf=100 {model})\nQ1 c b 0 gain {instance}"
        ))?;
        Ok(-c.dc(0., &Backend::Auto)?[c.branch("vcc").unwrap().0])
    };
    let cold = current(27, 25, "", "")?;
    let hot = current(77, 25, "", "")?;
    let equivalent = [
        current(27, 25, "", "dtemp=50")?,
        current(27, 25, "", "temp=77 dtemp=10")?,
        current(37, 45, "tnom=25", "dtemp=10 temp=77")?,
    ];
    assert_eq!(
        temperature(cold, hot, &equivalent),
        Verdict::Pass,
        "{cold} {hot} {equivalent:?}"
    );
    assert_eq!(
        temperature(cold, hot, &[current(77, 45, "", "")?]),
        Verdict::Fail
    );
    Ok(())
}
