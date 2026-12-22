// Numerical checks for the single-pole OTA reference deck.
pub fn gain_ok(db: f64) -> bool {
    (db - 60.0).abs() < 0.01
}

pub fn gbw_ok(hz: f64) -> bool {
    let nominal = 1e-3 / (std::f64::consts::TAU * 10e-12);
    (hz / nominal - 1.0).abs() < 0.002
}

pub fn settled_ok(volts: f64) -> bool {
    (volts - 0.1).abs() < 0.001
}
