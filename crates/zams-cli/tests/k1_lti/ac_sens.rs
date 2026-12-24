use super::{compare, ngspice, phasor, real, success, Bench, TAU, Z};

fn check_bias_derivative(
    bench: &Bench,
    deck: impl Fn(f64) -> String,
    bias: f64,
    parameter: &str,
    probe: &str,
    hz: f64,
    expected: Z,
) {
    let body = format!("{}\n.sens {probe} AC LIN 1 {hz} {hz}", deck(bias));
    let csv = success(bench.output(&body, "sens", &[]));
    let key = format!(r#""{parameter}""#);
    let row = csv
        .lines()
        .map(|line| line.split(',').collect::<Vec<_>>())
        .find(|row| row[1] == key)
        .unwrap_or_else(|| panic!("{csv}"));
    assert_eq!(row[0].parse::<f64>().unwrap(), hz);
    let actual = Z::new(row[3].parse().unwrap(), row[4].parse().unwrap());
    compare(actual, expected);

    // Rebuild the operating point and solve the forward AC problem on each side.
    let step = 1e-4;
    for oracle in [false, true] {
        if oracle && !ngspice().is_file() {
            continue;
        }
        let current = |v| {
            let body = format!("{}\n.ac lin 1 {hz} {hz}", deck(v));
            let rows = if oracle {
                bench.oracle(&body, "", "run", probe)
            } else {
                bench.cli(&body, "ac", &["--probe", probe])
            };
            phasor(&rows[0])
        };
        let fd = (current(bias + step) - current(bias - step)) * (0.5 / step);
        compare(actual, fd);
    }
}

#[test]
fn zero_dc_output_current_preserves_voltage_control_sensitivity() {
    // #416. Measure load current in the positive direction through Vsense.
    check_bias_derivative(
        &Bench::new("sens-value"),
        |ctl| {
            format!(
                "Behavioral gain
Vin in 0 DC 1 AC 1
Vctl ctl 0 {ctl}
Eamp out 0 VALUE={{(v(in)-1)*v(ctl)}}
Vsense out load 0
RL load 0 50"
            )
        },
        1.,
        "vctl.dc",
        "i(vsense)",
        1e3,
        real(0.02),
    );
}

#[test]
fn common_mode_drive_preserves_diode_capacitance_sensitivity() {
    // #519. At zero bias dC/dV = CJO * M / VJ, with M = 0.5 and VJ = 1.
    check_bias_derivative(
        &Bench::new("sens-diode"),
        |v| {
            format!(
                "Differential diode drive
V1 a 0 DC {v} AC 1
V2 b 0 DC 0 AC 0.99998
D1 a b dm
.model dm D(CJO=100p)"
            )
        },
        0.,
        "v1.dc",
        "i(v1)",
        1e7,
        Z::new(0., -TAU * 1e7 * 50e-12 * 2e-5),
    );
}
