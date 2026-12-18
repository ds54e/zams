#[allow(dead_code, clippy::duplicate_mod)] // Other test reports use the numeric and array accessors.
#[path = "../json.rs"]
pub(super) mod json;

pub fn passes(fast: f64, gain: f64) -> bool {
    (0.0..=0.20).contains(&fast) && gain.is_finite() && gain >= 5.
}

pub fn gate(decks: &[bool; 3]) -> bool {
    decks[0] && (decks[1] || decks[2])
}

/// Require a consistent report covering the three distinct calibration decks.
pub fn permits_g1(contents: &str) -> bool {
    use json::Json::*;
    let Object(report) = json::parse(contents) else {
        return false;
    };
    if !matches!(report.get("gate"), Some(String(g)) if g == "G1-S0")
        || !matches!(report.get("passed"), Some(True))
    {
        return false;
    }
    let Some(Array(decks)) = report.get("decks") else {
        return false;
    };
    let mut measured = [None; 3];
    for deck in decks {
        let Object(fields) = deck else { return false };
        let (Some(String(name)), Some(Number(fast)), Some(Number(gain))) = (
            fields.get("deck"),
            fields.get("fast_row_ratio"),
            fields.get("G_pred"),
        ) else {
            return false;
        };
        let Some(i) = ["PLL", "DC-DC", "SC integrator"]
            .iter()
            .position(|&n| n == name)
        else {
            return false;
        };
        let pass = passes(*fast, *gain);
        if measured[i].replace(pass).is_some()
            || !matches!(
                (fields.get("passed"), pass),
                (Some(True), true) | (Some(False), false)
            )
        {
            return false;
        }
    }
    let [Some(pll), Some(dc), Some(sc)] = measured else {
        return false;
    };
    let results = [pll, dc, sc];
    gate(&results)
        && matches!(report.get("passing_decks"), Some(Number(count)) if *count == results.into_iter().filter(|&p| p).count() as f64)
}
