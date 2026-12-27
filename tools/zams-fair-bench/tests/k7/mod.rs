use super::*;
use std::fmt::Write;

#[test]
fn rf_benchmark_checks_even_the_last_noise_bit_and_compares_baselines() {
    let f = Fixture::new();
    let mut csv = String::from("frequency_hz,s11_re,s11_im,s12_re,s12_im,s21_re,s21_im,s22_re,s22_im,nf_db,nfmin_db,rn_ohm,gamma_opt_re,gamma_opt_im,k,delta_mag,mu,mu_prime\n");
    for i in 0..200 {
        // Attenuation at 10 MHz is acceptable. Put the peak at the last
        // point and carry the mid-band gain entirely in the imaginary part.
        let s21 = match i {
            0 => "0.5,0",
            100 => "0,2",
            199 => "3,4",
            _ => "1,0",
        };
        writeln!(
            csv,
            "{},0,0,0,0,{s21},0,0,3,2,10,0.5,0,2,0,1,1",
            1e7 * 2000_f64.powf(f64::from(i) / 199.)
        )
        .unwrap();
    }
    f.write("1.csv", &csv);
    f.write("4.csv", &csv);
    f.program("zams", r#"
if [ "$1" = --version ]; then echo "zams test"; exit; fi
[ "$1" = sp ] && [ "$2" = --netlist ]
grep -Fx '.sp dec 60 10meg 21g 1' "$3" >/dev/null
shift 3
[ "$*" = "--threads $OMP_NUM_THREADS --format csv --start 10000000 --stop 20000000000 --points 200 --scale log" ] || exit 77
cat "$OMP_NUM_THREADS.csv"
"#);
    let mut cmd = f.cli();
    cmd.args([
        "--suite",
        "k7b",
        "--zams",
        "./zams",
        "--threads",
        "1,4",
        "--runs",
        "1",
    ]);
    let (json, md) = success(&mut cmd);
    assert!(json.contains(r#""frequencies":200,"columns":18"#));
    assert_eq!(number(&json, "s21_midband"), 2.);
    assert_eq!(number(&json, "s21_peak"), 5.);
    assert_eq!(number(&json, "s21_peak_hz"), 20e9);
    assert!(md.contains("peak |S21| 5.000000000 at 20000.000000 MHz"));
    assert_eq!(json.matches("1/4T match").count(), 2);
    assert!(md.contains("RF comparison") && !md.contains("Max mV"));
    f.write("base.json", json);
    assert!(success(cmd.args(["--baseline-json", "base.json"]))
        .0
        .contains("delta_summary"));
    f.write("4.csv", csv.replacen(",0.5,0,2,", ",0.5,-0,2,", 1));
    failure(&mut cmd, "bit parity failed");
    for (bad, message) in [
        (
            csv.replace(",0,2,0,0,3,", ",0,1,0,0,3,"),
            "mid-band and peak",
        ),
        (csv.replace("nfmin_db", "other"), "SP columns"),
        (csv.replacen(",3,2,", ",1,2,", 1), "invalid noise"),
        (csv.replacen(",3,2,", ",NaN,2,", 1), "non-finite"),
    ] {
        f.write("1.csv", bad);
        failure(&mut cmd, message);
    }
}

fn k7c_fixture(modes: &str) -> (Fixture, Command) {
    let f = Fixture::new();
    f.write("scenario", "normal");
    f.program("solver", r#"
[ "$3" = "$OMP_NUM_THREADS" ]
scenario=$(cat scenario)
deck=$1
wave=$2
shift 3
case "$*" in
  "") v=1.2 ;;
  "--noise-seed 44") v=1.2001 ;;
  "--noise-seed 44 --noise-fmax 5e10")
    [ "$(grep -c 'kf=0 af=1' "$deck")" = 2 ]
    echo solve_only_s=2 >&2
    echo serial_resistor_draw_s=0.25 >&2
    v=1.20015 ;;
  "--noise-seed 44 --noise-fmax 5e10 --noise-flicker")
    [ "$(grep -c 'kf=1e-25 af=1' "$deck")" = 2 ]
    hash=0123456789abcdef
    if [ "$scenario" = hash ] && [ "$OMP_NUM_THREADS" = 4 ]; then hash=0123456789abcdee; fi
    echo trajectory_hash=$hash >&2
    v=1.2002
    echo solve_only_s=2 >&2
    draw=0.2
    case "$scenario" in
      repeat) echo serial_resistor_draw_s=0.3 >&2 ;;
      low) draw=0.199 ;;
      over) draw=3 ;;
      ignore) v=1.2001 ;;
      no_flicker|grid) v=1.20015 ;;
      tiny) v=1.2001501 ;;
      flip) if [ "$OMP_NUM_THREADS" = 4 ]; then v=1.2003; fi ;;
    esac
    echo serial_resistor_draw_s=$draw >&2 ;;
  *) exit 99 ;;
esac
echo 'time,v(out)' > "$wave"
echo '0,1.2' >> "$wave"
echo "5e-11,$v" >> "$wave"
if [ "$scenario" = grid ] && [ "$#" = 5 ]; then echo "7.5e-11,0.600075" >> "$wave"; fi
for i in 10 15 20 25 30 35 40 45 50 55 60 65 70 75 80 85 90 95 100; do echo "${i}e-11,0"; done >> "$wave"
"#);
    let mut cmd = f.cli();
    cmd.args([
        "--suite",
        "k7c",
        "--k7c-modes",
        modes,
        "--command",
        "ref",
        "1",
        "./solver",
        "--command",
        "peer",
        "4",
        "./solver",
        "--reference",
        "ref",
        "--runs",
        "1",
    ]);
    (f, cmd)
}

#[test]
fn clocked_flicker_requires_a_material_voltage_change_at_the_same_clock() {
    let (f, mut cmd) = k7c_fixture("clocked,clocked-white");
    let (json, md) = success(&mut cmd);
    assert_eq!(json.matches("1/4T match").count(), 4);
    assert_eq!(json.matches(r#""flicker_peak_uv":"#).count(), 4);
    assert!((number(&json, "flicker_peak_uv") - 50.).abs() < 1e-8);
    assert!(md.contains("peak clocked KF difference 50.000 µV"));
    assert_eq!(json.matches(r#""v13_2_gate":true"#).count(), 4);
    for (scenario, reason) in [
        ("no_flicker", "identical output across noise modes"),
        ("tiny", "clocked KF change"),
        ("grid", "clocked KF change"),
    ] {
        f.write("scenario", scenario);
        failure(&mut cmd, reason);
    }
}

#[test]
fn k7c_preserves_modes_thread_parity_and_attributed_draw_times() {
    let (f, mut cmd) = k7c_fixture("noiseless,wiener,clocked");
    let (json, md) = success(&mut cmd);
    assert_eq!(json.matches("1/4T match").count(), 6);
    assert!(!json.contains("flicker_peak_uv"));
    assert_eq!(json.matches(r#""v13_2_gate":true"#).count(), 2);
    assert_eq!(json.matches(r#""v13_2_gate":null"#).count(), 4);
    assert!(md.contains("10.000% (met)"));
    assert_eq!(
        json.matches(r#""trajectory_hash":"0123456789abcdef""#)
            .count(),
        2
    );
    f.write("scenario", "low");
    assert_eq!(
        success(&mut cmd).0.matches(r#""v13_2_gate":false"#).count(),
        2
    );
    for (scenario, reason) in [
        ("ignore", "identical output across noise modes"),
        ("hash", "bit parity failed"),
        ("flip", "bit parity failed"),
        ("repeat", "ambiguous serial_resistor_draw_s"),
        ("over", "covering solve time"),
    ] {
        f.write("scenario", scenario);
        failure(&mut cmd, reason);
    }
}
