//! Exercise the real study command and check the trace against circuit laws.
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};
use zams_cli::cosim_config::reader::Json;

struct Case(PathBuf);
impl Case {
    fn new() -> Self {
        let path = test_dir::create("center-deck");
        fs::create_dir_all(path.join("design/bench")).unwrap();
        let case = Self(path);
        case.plan(2200., 500., 2500.);
        case.write("divider.sp", DIVIDER);
        case
    }
    fn plan(&self, x: f64, lo: f64, hi: f64) {
        fs::write(self.0.join("design/plan.json"), format!(r#"{{
            "schema":"zams.center/1","design_axes":["rt"],"initial":[{x}],
            "bounds":[[{lo},{hi}]],"grid_step":[0],"radius":0.25,"radius_min":0.00001,
            "max_steps":64,"max_evals":512,
            "surfaces":[{{"spec_name":"deck:bench/targets.json","surface_id":0,"beta":0,"gradient":[0]}}]
        }}"#)).unwrap();
    }
    fn write(&self, file: &str, text: &str) {
        fs::write(self.0.join("design/bench").join(file), text).unwrap();
    }
    fn targets(&self, analysis: &str, specs: &str) {
        self.write(
            "targets.json",
            &format!(r#"{{"deck":"divider.sp","analysis":"{analysis}","specs":[{specs}]}}"#),
        );
    }
    fn run(&self, code: i32, extra: &[&str]) -> String {
        self.run_with_threads(code, extra, None)
    }
    fn run_with_threads(&self, code: i32, extra: &[&str], threads: Option<usize>) -> String {
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        if let Some(n) = threads {
            command.env("RAYON_NUM_THREADS", n.to_string());
        }
        let out = command
            .current_dir(&self.0)
            .args(["study", "center", "design/plan.json", "--json"])
            .args(extra)
            .output()
            .unwrap();
        let text = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            out.status.code(),
            Some(code),
            "{text}\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(text.lines().count(), 1);
        assert_eq!(field(&text, "schema"), r#""zams.result/3""#);
        assert_eq!(number(&text, "exit_code"), code as f64);
        text
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn token<'a>(j: &mut Json<'a>) -> Result<&'a str, Box<dyn std::error::Error>> {
    let start = j.rest();
    j.skip_value(32)?;
    Ok(start[..start.len() - j.rest().len()].trim())
}
fn field<'a>(text: &'a str, key: &str) -> &'a str {
    let mut value = None;
    let mut j = Json::new(text, "object");
    j.object(|k, j| {
        let item = token(j)?;
        if k == key {
            value = Some(item);
        }
        Ok(())
    })
    .unwrap();
    assert!(j.rest().is_empty());
    value.unwrap_or_else(|| panic!("no {key} in {text}"))
}
fn report(text: &str) -> &str {
    field(field(field(text, "summary"), "center"), "center")
}
fn list<'a>(text: &'a str, key: &str) -> Vec<&'a str> {
    Json::new(field(text, key), "list").array(token).unwrap()
}
fn vector(text: &str, key: &str) -> Vec<f64> {
    Json::new(field(text, key), "vector")
        .array(|j| j.finite())
        .unwrap()
}
fn number(text: &str, key: &str) -> f64 {
    field(text, key).parse().unwrap()
}
fn close(x: f64, expected: f64, tol: f64) {
    assert!(
        (x - expected).abs() <= tol,
        "{x:?} vs {expected:?} (tol {tol})"
    );
}

const DIVIDER: &str = "* divider
.param rt=1000 vb=1.0
Vdd in 0 {vb+1m*(temper-27)} ac 1
Vtest vtest 0 0
Rhigh in y {rt}
Rlow y 0 1k
C1 y 0 1n
.dc Vtest 0 1 0.1
.meas dc read find v(y) at=0.5
.ac dec 3 1k 100k
.meas ac ampl find vm(y) at=10k
.tran 1n 5n
.meas tran vfinal find v(y) at=4n
.end
";

#[test]
fn measured_pvt_center_has_verified_monotone_trace_and_identical_parallel_bytes() {
    let case = Case::new();
    let run = |threads| {
        case.write(
            "targets.json",
            &format!(
                r#"{{
            "deck":"divider.sp","analysis":"dc","threads":{threads},
            "corners":[
                {{"name":"cold","temp_c":-40,"params":{{"vb":0.967}}}},
                {{"name":"tt","temp_c":27}},
                {{"name":"warm","temp_c":75,"params":{{"vb":1.002}}}},
                {{"name":"hot","temp_c":125,"params":{{"vb":1.002}}}}
            ],
            "specs":[{{"metric":"read","min":0.42,"max":0.58}},{{"metric":"v(y)","min":0.4}}]
        }}"#
            ),
        );
        case.run(0, &["--out", "result.json"])
    };
    let one = run(1);
    let four = run(4);
    assert_eq!(one, four);
    assert_eq!(one, run(8));
    assert_eq!(field(&one, "status"), r#""PASS""#);
    assert_eq!(
        fs::read_to_string(case.0.join("result.json")).unwrap(),
        field(field(&one, "summary"), "center")
    );
    let r = report(&one);
    assert_eq!(field(r, "mode"), r#""deck""#);
    assert_eq!(field(r, "improved"), "true");
    assert_eq!(field(r, "convergence_reason"), r#""STATIONARY""#);
    // Opposite rails are active at 0.9*ratio-0.42 = 0.58-1.1*ratio.
    close(vector(r, "final")[0], 1000., 1e-5);
    close(number(r, "initial_worst_margin"), 0.9 / 3.2 - 0.42, 1e-12);
    close(number(r, "final_worst_margin"), 0.03, 1e-9);
    close(number(r, "improvement"), 0.03 - (0.9 / 3.2 - 0.42), 1e-9);
    let trace = list(r, "trace");
    assert!(trace.len() > 2);
    assert_eq!(number(r, "steps_used") as usize, trace.len() - 1);
    // At the cold corner dy/dr = -900/(1000+r)^2. The first step
    // decreases rt by 500 ohms. Check the actual finite-difference model.
    close(
        number(trace[1], "predicted_gain"),
        450000. / 3200_f64.powi(2),
        3e-10,
    );
    // The next linearization overshoots. It improves the global minimum
    // but breaks the hot upper limit. The next step must start from 1700.
    assert!(number(trace[2], "verified_gain") > 0.);
    assert_eq!(field(trace[2], "accepted"), "false");
    close(vector(trace[3], "parameters")[0], 1200., 1e-10);
    let mut best = number(r, "initial_worst_margin");
    let mut old = vec![];
    for (i, step) in trace.iter().enumerate() {
        let rt = vector(step, "parameters")[0];
        assert!((500.0..=2500.).contains(&rt));
        let corners = list(step, "corners");
        assert_eq!(corners.len(), 4);
        let mut worst = f64::INFINITY;
        for (k, (&corner, vdd)) in corners.iter().zip([0.9, 1., 1.05, 1.1]).enumerate() {
            let y = vdd * 1000. / (1000. + rt);
            let values = vector(corner, "values");
            assert_eq!(values.len(), 2);
            for v in values {
                close(v, y, 1e-12);
            }
            let margins = vector(corner, "margins");
            assert_eq!(margins.len(), 3);
            for (&actual, expected) in margins.iter().zip([y - 0.42, 0.58 - y, y - 0.4]) {
                close(actual, expected, 1e-12);
            }
            let m = (y - 0.42).min(0.58 - y);
            close(number(corner, "worst_margin"), m, 1e-12);
            if i == 0 {
                old.push(m);
            }
            if i == trace.len() - 1 {
                assert!(m > old[k]);
            }
            worst = worst.min(m);
        }
        close(number(step, "worst_margin"), worst, 1e-12);
        close(number(step, "verified_gain"), worst - best, 1e-12);
        if field(step, "accepted") == "true" {
            if i > 0 {
                assert!(number(step, "worst_margin") > best);
            }
            best = number(step, "worst_margin");
        }
    }
    assert_eq!(best, number(r, "final_worst_margin"));
    assert!(number(r, "evals_used") >= 4. * (trace.len() + 2) as f64);
}

#[test]
fn two_tap_divider_repairs_one_window_without_breaking_the_other() {
    let case = Case::new();
    case.write(
        "divider.sp",
        "two taps
.param rt=1k rm=1k
Vref in 0 1
Rt in a {rt}
Rm a b {rm}
Rb b 0 1k
.end",
    );
    for (initial, extra) in [("2000,4000", &[][..]), ("2323,4337", &["--adjoint"][..])] {
        fs::write(case.0.join("design/plan.json"), format!(r#"{{
            "schema":"zams.center/1","design_axes":["rt","rm"],"initial":[{initial}],
            "bounds":[[200,10000],[200,10000]],"grid_step":[0,0],"radius":0.25,
            "radius_min":0.00001,"max_steps":64,"max_evals":4000,
            "surfaces":[{{"spec_name":"deck:bench/targets.json","surface_id":0,"beta":0,"gradient":[0,0]}}]
        }}"#)).unwrap();
        let run = |threads| {
            case.write("targets.json", &format!(r#"{{
                "deck":"divider.sp","analysis":"op","threads":{threads},
                "specs":[{{"metric":"v(a)","min":0.72,"max":0.78}},{{"metric":"v(b)","min":0.22,"max":0.28}}]
            }}"#));
            case.run_with_threads(0, extra, Some(threads))
        };
        let one = run(1);
        assert_eq!(one, run(4));
        let r = report(&one);
        let design = vector(r, "final");
        close(design[0], 1000., 1e-5);
        close(design[1], 2000., 1e-5);
        close(number(r, "final_worst_margin"), 0.03, 1e-9);
        let mut previous = vec![];
        for step in list(r, "trace") {
            if field(step, "accepted") == "true" {
                let margins = vector(list(step, "corners")[0], "margins");
                for (&new, old) in margins.iter().zip(previous) {
                    assert!(new >= f64::min(old, 0.));
                }
                previous = margins;
            }
        }
    }
}

#[test]
fn box_limits_use_inward_differences_and_stop_on_both_rails() {
    let case = Case::new();
    for (start, spec, end) in [
        (2500., r#"{"metric":"read","min":0.3}"#, 500.),
        (500., r#"{"metric":"read","max":0.6}"#, 2500.),
    ] {
        case.plan(start, 500., 2500.);
        case.targets("dc", spec);
        let text = case.run(0, &[]);
        let r = report(&text);
        assert_eq!(vector(r, "final"), [end]);
        for step in list(r, "trace") {
            assert!((500.0..=2500.).contains(&vector(step, "parameters")[0]));
        }
        // Three accepted steps, two one-sided and two central stencils,
        // plus the initial measurement.
        assert_eq!(number(r, "evals_used"), 10.);
    }
}

#[test]
fn ac_magnitude_and_transient_measurements_are_separately_solved() {
    let case = Case::new();
    for (analysis, metric) in [("ac", "ampl"), ("tran", "vfinal")] {
        case.targets(
            analysis,
            &format!(r#"{{"metric":"{metric}","min":0.5}},{{"metric":"v(y)","min":0.5}}"#),
        );
        let text = case.run(0, &[]);
        let r = report(&text);
        assert_eq!(vector(r, "final"), [500.]);
        let last = *list(r, "trace").last().unwrap();
        let values = vector(list(last, "corners")[0], "values");
        assert_eq!(values.len(), 2);
        for (&v, hz) in values.iter().zip([1e4, 1e5]) {
            let expected = if analysis == "ac" {
                1. / 1.5_f64.hypot(std::f64::consts::TAU * hz * 500. * 1e-9)
            } else {
                2. / 3.
            };
            close(v, expected, 1e-10);
        }
    }
}

#[test]
fn degraded_nonlinear_trial_is_rolled_back_before_the_radius_shrinks() {
    let case = Case::new();
    case.write(
        "divider.sp",
        "* nonmonotone response
.param rt=0.3
V1 y 0 {1-(rt-0.4)*(rt-0.4)}
R1 y 0 1k
.op
.end",
    );
    case.plan(0.3375, 0., 1.);
    case.targets("op", r#"{"metric":"v(y)","min":0.999}"#);
    let text = case.run(0, &[]);
    let r = report(&text);
    let trace = list(r, "trace");
    assert_eq!(field(trace[1], "accepted"), "false");
    assert!(number(trace[1], "predicted_gain") > 0.);
    assert!(number(trace[1], "verified_gain") < 0.);
    // The second trial is anchored at the original design, never at the
    // overshoot. Its equal margin also cannot justify acceptance.
    close(vector(trace[2], "parameters")[0], 0.4625, 1e-14);
    assert_eq!(field(trace[2], "accepted"), "false");
    close(number(trace[3], "radius"), 0.0625, 1e-16);
    assert_eq!(field(trace[3], "accepted"), "true");
    close(vector(r, "final")[0], 0.4, 1e-14);
}

#[test]
fn binding_assertions_veto_an_otherwise_improving_candidate() {
    let case = Case::new();
    case.plan(1200., 500., 2500.);
    case.targets("dc", r#"{"metric":"read","min":0.2}"#);
    // Initial and both stencil solves pass. The first proposed step
    // lowers rt to 700 ohms, taking the output above the hard limit.
    for card in [".assert", ".biaschk"] {
        case.write(
            "divider.sp",
            &DIVIDER.replace(".end", &format!("{card} v(y) max=0.55\n.end")),
        );
        fs::write(case.0.join("last.json"), "preserved").unwrap();
        let text = case.run(1, &["--out", "last.json"]);
        assert_eq!(field(&text, "status"), r#""FAIL""#);
        assert!(text.contains("DECK_ASSERTION_FAILED"), "{text}");
        assert!(!text.contains("IMPROVED"));
        assert_eq!(
            fs::read_to_string(case.0.join("last.json")).unwrap(),
            "preserved"
        );
    }
}

#[test]
fn failed_solves_missing_measurements_budget_and_infeasible_limits_fail_closed() {
    let case = Case::new();
    let check = |code, reason: &str| {
        let text = case.run(code, &["--out", "bad.json"]);
        assert_eq!(
            field(&text, "status"),
            if code == 1 {
                r#""FAIL""#
            } else {
                r#""INCONCLUSIVE""#
            }
        );
        assert!(text.contains(reason), "{text}");
        assert!(!text.contains("final_worst_margin") && !text.contains("IMPROVED"));
        assert!(!case.0.join("bad.json").exists());
    };
    case.targets("dc", r#"{"metric":"read","min":0.8,"max":0.2}"#);
    check(1, "SPECS_NOT_MET");
    case.targets("dc", r#"{"metric":"absent","min":0.1}"#);
    check(5, "UNRESOLVED_METRIC");
    case.targets("dc", r#"{"metric":"read","min":0.1}"#);
    case.write("divider.sp", &DIVIDER.replace("at=0.5", "at=2"));
    check(5, "UNRESOLVED_METRIC");
    case.write(
        "divider.sp",
        "* impossible constraints
.param rt=1000
V1 y 0 1
V2 y 0 2
R1 y 0 {rt}
.op
.end",
    );
    case.targets("op", r#"{"metric":"v(y)","min":0.1}"#);
    check(5, "DECK_SOLVER_FAILURE");
    case.write("divider.sp", DIVIDER);
    case.targets("dc", r#"{"metric":"read","min":0.1}"#);
    let plan = case.0.join("design/plan.json");
    fs::write(
        &plan,
        fs::read_to_string(&plan).unwrap().replace("512", "3"),
    )
    .unwrap();
    // Exactly enough to evaluate the initial point and both differences.
    check(5, "LOW_BUDGET");
}

#[test]
fn deck_input_errors_retain_the_offending_parameter_probe_or_card() {
    let case = Case::new();
    let divider = "* divider\n.param rt=2200\nV1 in 0 1\nRh in y {rt}\nRl y 0 1k\n.op\n.end";
    for (deck, metric, hint) in [
        (divider.replace("rt", "other"), "v(y)", "rt"),
        (divider.to_owned(), "v(yy)", "v(yy)"),
        (divider.replace("{rt}", "{rt"), "v(y)", "unclosed"),
        (
            divider.replace(".op", "D1 y 0 badmodel\n.op"),
            "v(y)",
            "badmodel",
        ),
    ] {
        case.write("divider.sp", &deck);
        case.targets("op", &format!(r#"{{"metric":"{metric}","min":0.1}}"#));
        let text = case.run(3, &["--out", "bad.json"]);
        let diagnostics = list(&text, "diagnostics");
        assert_eq!(field(diagnostics[0], "code"), r#""INPUT""#);
        let message = field(diagnostics[0], "message");
        assert!(
            message.contains("divider.sp") && message.contains(hint),
            "{message}"
        );
        assert!(!case.0.join("bad.json").exists());
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&case.0)
            .args(["study", "center", "design/plan.json"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(3));
        assert!(String::from_utf8_lossy(&out.stderr).contains(hint));
    }
}

#[test]
fn only_requested_measurements_must_resolve_at_each_trial() {
    let case = Case::new();
    case.write(
        "divider.sp",
        "* divider
.param rt=2200
V1 a 0 PWL(0 0 1u 1 2u 0)
Rh a y {rt}
Rl y 0 1k
.tran 10n 2u
.meas tran late WHEN v(y)=0.4 RISE=1
.meas tran pk MAX v(y)
.end",
    );
    case.targets("tran", r#"{"metric":"pk","min":0.42,"max":0.58}"#);
    let text = case.run(0, &[]);
    let r = report(&text);
    let initial = list(r, "trace")[0];
    close(
        vector(list(initial, "corners")[0], "values")[0],
        0.3125,
        1e-12,
    );
    close(vector(r, "final")[0], 1000., 1e-5);
    case.targets(
        "tran",
        r#"{"metric":"pk","min":0.42},{"metric":"late","min":0}"#,
    );
    let text = case.run(5, &[]);
    assert!(text.contains("UNRESOLVED_METRIC"), "{text}");
    assert!(field(&text, "diagnostics").contains("late"), "{text}");
}

#[test]
fn issue_1990_center_op_ignores_inline_spectre_dc_sweeps() {
    let case = Case::new();
    case.plan(2000., 500., 2500.);
    let deck = "simulator lang=spectre
parameters rt=2k vb=1
V1 (in 0) vsource dc=vb
R1 (in y) resistor r=rt
R2 (y 0) resistor r=1k";
    let run = |analysis: &str, min: f64, max: f64, code| {
        case.write(
            "targets.json",
            &format!(r#"{{"deck":"divider.scs","analysis":"{analysis}","specs":[{{"metric":"v(y)","min":{min},"max":{max}}}]}}"#),
        );
        case.run(code, &[])
    };
    for dc in [
        "d1 dc param=vb values=[3]",
        "tsw dc param=temp start=-40 stop=125 step=5",
        "op1 dc\ntsw dc param=temp start=-40 stop=125 step=5",
    ] {
        case.write("divider.scs", &format!("{deck}\n{dc}\n"));
        let text = run("op", 0.42, 0.58, 0);
        let r = report(&text);
        close(vector(r, "final")[0], 1000., 1e-5);
        for step in list(r, "trace") {
            let rt = vector(step, "parameters")[0];
            let value = vector(list(step, "corners")[0], "values")[0];
            close(value, 1000. / (1000. + rt), 1e-12);
        }
    }
    case.write(
        "divider.scs",
        &format!("{deck}\nd1 dc param=vb values=[3]\n"),
    );
    assert!(run("op", 0.9, 1.1, 1).contains("SPECS_NOT_MET"));
    let swept = run("dc", 0.9, 1.1, 0);
    assert_eq!(vector(report(&swept), "final"), [2000.]);
}

#[test]
fn center_uses_nominal_parameters_at_every_spectre_trial() {
    let case = Case::new();
    case.plan(0.2, -1., 1.);
    case.write(
        "divider.scs",
        "simulator lang=spectre
parameters a=1 rt=0.2
statistics {
  process { vary a dist=gauss std=0.1 }
}
V1 (out 0) vsource dc=a+rt
R1 (out 0) resistor r=1k
op1 dc
",
    );
    case.write(
        "targets.json",
        r#"{"deck":"divider.scs","analysis":"op","specs":[{"metric":"v(out)","min":0.9,"max":1.1}]}"#,
    );
    let text = case.run(0, &[]);
    let r = report(&text);
    for step in list(r, "trace") {
        let value = vector(list(step, "corners")[0], "values")[0];
        close(value, 1. + vector(step, "parameters")[0], 1e-12);
    }
    close(vector(r, "final")[0], 0., 1e-10);
    close(number(r, "final_worst_margin"), 0.1, 1e-10);
    let path = case.0.join("design/plan.json");
    let typo = fs::read_to_string(&path)
        .unwrap()
        .replace(r#""rt""#, r#""rtt""#);
    fs::write(path, typo).unwrap();
    let text = case.run(3, &[]);
    assert!(field(&text, "diagnostics").contains("rtt"), "{text}");
}

#[test]
fn invalid_objectives_and_output_collisions_preserve_both_inputs() {
    let case = Case::new();
    case.targets("dc", r#"{"metric":"read","min":0.1}"#);
    for input in ["design/bench/targets.json", "design/bench/divider.sp"] {
        let original = fs::read(case.0.join(input)).unwrap();
        case.run(3, &["--out", input]);
        assert_eq!(fs::read(case.0.join(input)).unwrap(), original);
    }
    for bad in [
        r#""corners":[{"name":"bad","params":{"RT":17}}]"#,
        r#""threads":0"#,
        r#""corners":[],"threads":1"#,
        r#""unknown":false"#,
    ] {
        case.write(
            "targets.json",
            &format!(r#"{{"deck":"divider.sp","specs":[{{"metric":"read","min":0.1}}],{bad}}}"#),
        );
        case.run(3, &[]);
    }
}

#[test]
fn scaled_axes_and_independently_scaled_specs_intersect_at_the_minimax_design() {
    let case = Case::new();
    case.write(
        "divider.sp",
        "* drastically different parameter units
.param cval=2p rt=800
V1 x 0 {cval/1p}
V2 y 0 {rt}
R1 x 0 1k
R2 y 0 1k
.op
.end",
    );
    fs::write(case.0.join("design/plan.json"),r#"{
        "schema":"zams.center/1","design_axes":["cval","rt"],"initial":[1e-12,2800],
        "bounds":[[1e-12,3e-12],[1000,3000]],"grid_step":[0,0],"radius":0.25,
        "max_steps":64,"max_evals":512,
        "surfaces":[{"spec_name":"deck:bench/targets.json","surface_id":0,"beta":0,"gradient":[0,0]}]
    }"#).unwrap();
    case.targets("op", r#"{"metric":"v(x)","min":1.8,"max":2.2},{"metric":"v(y)","min":1800,"max":2200,"scale":1000}"#);
    let result = case.run(0, &[]);
    let centered = vector(report(&result), "final");
    close(centered[0], 2e-12, 1e-21);
    close(centered[1], 2000., 1e-6);
    close(number(report(&result), "final_worst_margin"), 0.2, 1e-9);
}

#[test]
fn spectre_checks_override_names_in_later_corners() {
    let case = Case::new();
    case.plan(1000., 900., 1100.);
    case.write(
        "divider.scs",
        "simulator lang=spectre
parameters rt=1k vb=1
Vdd (in 0) vsource dc=vb
Rhigh (in y) resistor r=rt
Rlow (y 0) resistor r=1k
op1 dc
",
    );
    let targets = r#"{"deck":"divider.scs","analysis":"op","threads":2,
        "corners":[{"name":"tt"},{"name":"hi","params":{"vdd":1.4}}],
        "specs":[{"metric":"v(y)","min":0.42,"max":0.58}]}"#;
    case.write("targets.json", targets);
    let error = case.run(3, &[]);
    assert!(
        error.contains("corner hi") && error.contains("vdd"),
        "{error}"
    );
    case.write("targets.json", &targets.replace("vdd", "vb"));
    assert!(case.run(1, &[]).contains("SPECS_NOT_MET"));
}

#[test]
fn spectre_applies_temperature_and_case_sensitive_parameters_without_source_edits() {
    let case = Case::new();
    let source = "simulator lang=spectre
parameters rt=1k vSupply=1
V1 (in 0) vsource dc=vSupply+temp*0.001
R1 (in y) resistor r=rt
R2 (y 0) resistor r=1k
op dc
";
    case.write("divider.scs", source);
    case.write(
        "targets.json",
        r#"{
        "deck":"divider.scs","analysis":"op","threads":2,
        "corners":[{"name":"cold","temp_c":-40,"params":{"vSupply":1.5}},
                   {"name":"warm","temp_c":50,"params":{"vSupply":1.6}}],
        "specs":[{"metric":"v(y)","min":0.8}]
    }"#,
    );
    let text = case.run(0, &[]);
    let r = report(&text);
    assert_eq!(vector(r, "final"), [500.]);
    close(number(r, "final_worst_margin"), 1.46 / 1.5 - 0.8, 1e-12);
    assert_eq!(
        fs::read_to_string(case.0.join("design/bench/divider.scs")).unwrap(),
        source
    );
}

#[test]
fn pins_reject_changed_decks_and_objectives() {
    use zams_cli::pdk_install::sha256_file;
    let case = Case::new();
    case.targets("dc", r#"{"metric":"read","min":0.1}"#);
    let path = case.0.join("design/plan.json");
    let deck_sha = sha256_file(&case.0.join("design/bench/divider.sp")).unwrap();
    let spec_sha = sha256_file(&case.0.join("design/bench/targets.json")).unwrap();
    let pins = format!(r#"{{"deck_sha256":"{deck_sha}","spec_sha256":"{spec_sha}","#);
    let pinned = fs::read_to_string(&path).unwrap().replacen('{', &pins, 1);
    fs::write(&path, pinned).unwrap();
    case.run(0, &[]);
    case.write("divider.sp", &DIVIDER.replace("Rlow y 0 1k", "Rlow y 0 2k"));
    assert!(case.run(3, &[]).contains("FREEZE_PDK_MISMATCH"));
    case.write("divider.sp", DIVIDER);
    case.targets("dc", r#"{"metric":"read","min":0.2}"#);
    assert!(case.run(3, &[]).contains("FREEZE_PDK_MISMATCH"));
}

#[test]
fn verified_center_still_needs_a_positive_worst_margin() {
    let case = Case::new();
    case.write("divider.sp", &DIVIDER.replace("vb=1.0", "vb=0"));
    case.targets("dc", r#"{"metric":"read","min":0}"#);
    let text = case.run(1, &[]);
    assert_eq!(field(&text, "status"), r#""FAIL""#);
    assert!(text.contains("NON_POSITIVE_BETA"), "{text}");
    assert_eq!(number(report(&text), "exit"), 1.);
    assert_eq!(number(report(&text), "final_beta"), 0.);
}

#[test]
fn ordinary_linearized_surfaces_can_still_have_deck_labels() {
    let case = Case::new();
    case.plan(2499., 500., 2500.);
    let plan = case.0.join("design/plan.json");
    let linear = fs::read_to_string(&plan)
        .unwrap()
        .replace(r#""gradient":[0]"#, r#""gradient":[1]"#);
    fs::write(&plan, linear).unwrap();
    // There is no targets.json. A real gradient still selects the original stepper.
    let text = case.run(5, &[]);
    assert!(text.contains("SURROGATE_UNVERIFIED"), "{text}");
    let r = report(&text);
    assert_eq!(vector(r, "final"), [2500.]);
    assert_eq!(number(r, "final_beta"), 1.);
    assert!(!r.contains("worst_margin"));
}

mod adjoint_center {
    use super::*;
    use std::{fmt::Write, path::Path};
    use zams_cli::campaign::center::{
        Budget, CenterFreeze, CenterReport, Failure, MetricGradient, NetlistGradientProvider,
        NetlistGradients, NetlistPoint, TrustRegionStepper,
    };

    fn document(text: &str) -> &str {
        field(field(text, "summary"), "center")
    }

    fn provenance(text: &str) -> &str {
        field(document(text), "gradient_provenance")
    }

    #[test]
    fn adjoint_rejects_a_linearized_plan_without_publishing() {
        let case = Case::new();
        case.plan(0.5, 0., 1.);
        let path = case.0.join("design/plan.json");
        let plan = fs::read_to_string(&path)
            .unwrap()
            .replace("deck:bench/targets.json", "gain")
            .replace(r#""gradient":[0]"#, r#""gradient":[1]"#);
        fs::write(path, plan).unwrap();
        assert!(case.run(5, &[]).contains("SURROGATE_UNVERIFIED"));
        let out = case.run(3, &["--adjoint", "--out", "result.json"]);
        assert_eq!(field(&out, "status"), r#""ERROR""#);
        let diagnostic = list(&out, "diagnostics")[0];
        assert_eq!(field(diagnostic, "code"), r#""INPUT""#);
        assert!(field(diagnostic, "message").contains("INVALID_DECK_OBJECTIVES"));
        assert!(!case.0.join("result.json").exists());
    }

    enum Stub {
        Metric(f64, &'static [f64]),
        MissingRow,
        OverBudget,
        Exhausted,
    }

    impl NetlistGradientProvider for Stub {
        fn gradients(&self, point: NetlistPoint<'_>, remaining: u64) -> Option<NetlistGradients> {
            assert_eq!(point.metrics, ["v(y)"]);
            assert_eq!(point.design, [1000.]);
            assert_eq!(remaining, 3);
            let rows = match self {
                Self::Metric(value, gradient) => vec![Ok(MetricGradient {
                    value: *value,
                    gradient: gradient.to_vec(),
                })],
                Self::MissingRow => vec![],
                Self::OverBudget => vec![Err("unavailable".into())],
                Self::Exhausted => return None,
            };
            Some(NetlistGradients {
                rows,
                forward_solves: if matches!(self, Self::OverBudget) {
                    remaining + 1
                } else {
                    1
                },
                adjoint_solves: 1,
            })
        }
    }

    fn run_with_stub(provider: &Stub) -> Result<CenterReport, Failure> {
        let case = Case::new();
        // Opposed limits keep the divider at the interior linearization.
        case.targets("dc", r#"{"metric":"v(y)","min":0.25,"max":0.75}"#);
        let stepper = TrustRegionStepper {
            wcc: false,
            freeze: CenterFreeze {
                deck_sha256: String::new(),
                spec_sha256: String::new(),
                osdi_manifest_sha256: String::new(),
                pdk_bundle_sha256: String::new(),
                seed: 0,
                budget: Budget {
                    max_steps: 1,
                    max_evals: 4,
                    ..Default::default()
                },
                radius: 0.25,
                radius_min: 0.001,
                design_axes: vec!["rt".into()],
                initial: vec![1000.],
                grid_step: vec![0.],
                bounds: vec![(500., 2500.)],
            },
        };
        stepper.run_deck_with_provider(
            Path::new(env!("CARGO_BIN_EXE_zams")),
            &case.0.join("design/bench/targets.json"),
            provider,
        )
    }

    #[test]
    fn inconsistent_provider_metrics_use_verified_differences_for_both_sides() {
        for (stub, reason) in [
            (
                Stub::Metric(0.6, &[1.]),
                "adjoint and measured values disagree",
            ),
            (Stub::Metric(0.5, &[]), "incomplete parameter gradient"),
            (
                Stub::Metric(0.5, &[f64::NAN]),
                "nonfinite normalized gradient",
            ),
            (
                Stub::Metric(0.5, &[f64::MAX]),
                "nonfinite normalized gradient",
            ),
        ] {
            let doc = run_with_stub(&stub).unwrap().json();
            let work = field(&doc, "gradient_provenance");
            assert_eq!(number(work, "forward_solves"), 4.);
            assert_eq!(number(work, "fd_solves"), 2.);
            let methods = list(work, "margins");
            assert_eq!(methods.len(), 2);
            for method in methods {
                assert_eq!(field(method, "method"), r#""fd_fallback""#);
                assert_eq!(field(method, "reason"), format!(r#""{reason}""#));
            }
            let surfaces = list(&doc, "surfaces");
            close(vector(surfaces[0], "gradient")[0], -0.5, 1e-8);
            close(vector(surfaces[1], "gradient")[0], 0.5, 1e-8);
        }
    }

    #[test]
    fn invalid_provider_batches_fail_closed_and_exhaustion_preserves_low_budget() {
        for stub in [Stub::MissingRow, Stub::OverBudget] {
            assert_eq!(run_with_stub(&stub).unwrap_err(), Failure::DeckSolve);
        }
        assert_eq!(
            run_with_stub(&Stub::Exhausted).unwrap_err(),
            Failure::LowBudget
        );
    }

    // A MOS1 width and fifteen independently parameterized series resistors.
    // The resistor coefficients sum to 15 and make column permutations visible.
    fn mos_case() -> (Case, Vec<String>, Vec<f64>, Vec<[f64; 2]>) {
        let case = Case::new();
        let mut deck = String::from(
            "* MOS load\n.param vb=1.5 W=5u R=4k\nVdd n0 0 {vb}\nVg gate 0 0.6\nRa0 n0 n1 {R}\n",
        );
        let mut axes = vec!["W".to_owned(), "R".to_owned()];
        for i in 1..15 {
            axes.push(format!("R{i}"));
            writeln!(
                deck,
                ".param R{i}=4k\nRa{i} n{i} n{} {{R{i}*{}/15}}",
                i + 1,
                2 * i
            )
            .unwrap();
        }
        deck.push_str(".model nch nmos level=1 kp=50u vto=0.4\nM1 n15 gate 0 0 nch w={W} l=1u\n.dc Vdd 0.9 1.25 0.15\n.end\n");
        case.write("divider.sp", &deck);
        let mut initial = vec![4000.; axes.len()];
        initial[0] = 5e-6;
        let mut bounds = vec![[100., 10000.]; axes.len()];
        bounds[0] = [1e-6, 10e-6];
        let zeros = vec![0; axes.len()];
        fs::write(case.0.join("design/plan.json"),format!(r#"{{
            "schema":"zams.center/1","design_axes":{axes:?},"initial":{initial:?},
            "bounds":{bounds:?},"grid_step":{zeros:?},"radius":1,
            "max_steps":64,"max_evals":256,
            "surfaces":[{{"spec_name":"deck:bench/targets.json","surface_id":0,"beta":0,"gradient":{zeros:?}}}]
        }}"#)).unwrap();
        (case, axes, initial, bounds)
    }

    fn check_probe_gradients(
        case: &Case,
        analysis: &str,
        probe: &str,
        axes: &[String],
        initial: &[f64],
        bounds: &[[f64; 2]],
    ) -> Vec<f64> {
        let solve = |change: Option<(&str, f64)>| {
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
            cmd.current_dir(&case.0).args([
                "mc",
                "design/bench/divider.sp",
                "--analysis",
                analysis,
                "--runs",
                "1",
                "--probe",
                probe,
                "--json",
                "--threads",
                "1",
            ]);
            for (name, &start) in axes.iter().zip(initial) {
                let x = change
                    .filter(|(axis, _)| axis == name)
                    .map_or(start, |(_, x)| x);
                cmd.arg("--set").arg(format!("{name}={x}"));
            }
            let out = cmd.output().unwrap();
            assert!(
                out.status.success(),
                "{}",
                String::from_utf8_lossy(&out.stderr)
            );
            let text = String::from_utf8(out.stdout).unwrap();
            let runs = list(&text, "runs");
            assert_eq!(runs.len(), 1);
            let table = field(runs[0], "table");
            assert_eq!(field(table, "truncated"), "false");
            let row = list(table, "rows")[0];
            Json::new(row, "probe point").array(token).unwrap()[2]
                .parse::<f64>()
                .unwrap()
        };
        // Opposed active limits keep this linearization at the interior point.
        let y = solve(None);
        case.targets(
            analysis,
            &format!(r#"{{"metric":"{probe}","min":{y},"max":{y},"scale":0.25}}"#),
        );
        let out = case.run(1, &["--adjoint"]);
        assert_eq!(field(&out, "status"), r#""FAIL""#);
        assert_eq!(number(report(&out), "final_beta"), 0.);
        let work = provenance(&out);
        assert_eq!(vector(work, "parameters"), initial);
        assert_eq!(number(work, "adjoint_solves"), 1.);
        assert_eq!(number(work, "fd_solves"), 0.);
        let surfaces = list(document(&out), "surfaces");
        let lower = vector(surfaces[0], "gradient");
        let upper = vector(surfaces[1], "gradient");
        assert_eq!(lower.len(), axes.len());
        assert_eq!(upper.len(), axes.len());
        for (i, name) in axes.iter().enumerate() {
            let span = bounds[i][1] - bounds[i][0];
            let h = span * 1e-4;
            let (l, r) = (initial[i] - h, initial[i] + h);
            let physical = (solve(Some((name, r))) - solve(Some((name, l)))) / (r - l);
            let g = physical * span / 0.25;
            assert!(g.abs() > 0.01, "{name} {g}");
            close(lower[i], g, 1e-8 + 1e-3 * g.abs());
            close(upper[i], -g, 1e-8 + 1e-3 * g.abs());
        }
        lower
    }

    #[test]
    fn sixteen_physical_derivatives_match_independent_dc_differences_in_box_units() {
        let (case, axes, initial, bounds) = mos_case();
        let lower = check_probe_gradients(&case, "dc", "v(n15)", &axes, &initial, &bounds);
        assert_eq!(lower.len(), 16);
        // Saturation current is 5 uA through 60 kohm at W = 5 um.
        close(lower[0], -60000. * 9e-6 / 0.25, 1e-6);
        close(lower[1], -5e-6 * 9900. / 0.25, 1e-6);
    }

    fn check_rt_gradient(analysis: &str, deck: &str) -> f64 {
        let case = Case::new();
        case.plan(1000., 500., 2500.);
        case.write("divider.sp", deck);
        check_probe_gradients(
            &case,
            analysis,
            "v(y)",
            &["rt".into()],
            &[1000.],
            &[[500., 2500.]],
        )[0]
    }

    #[test]
    fn dc_sweep_drops_only_the_source_term_of_a_shared_design_axis() {
        let gradient = check_rt_gradient(
            "dc",
            "* Shared source and resistor parameter
.param rt=1k
Vin in 0 {0.2+rt/1k}
Rhigh in y {rt}
Rlow y 0 1k
.dc Vin 0 1.1 0.25
.end",
        );
        // The last applied bias is 1 V. Keeping Vin.dc would flip the sign.
        close(gradient, -0.5 / 0.25, 1e-9);
    }

    #[test]
    fn ac_mos1_gain_matches_differences_through_the_moving_bias() {
        check_rt_gradient(
            "ac",
            "* Source degeneration changes the bias and the small-signal gain
.param rt=1k
Vdd supply 0 1.8
Vg gate 0 0.8 ac 1
Rd supply y 10k
Rs s 0 {rt}
Cl y 0 1n
.model nch nmos level=1 kp=50u vto=0.4 lambda=0.04
M1 y gate s 0 nch w=10u l=1u
.ac lin 2 1k 10k
.end",
        );
    }

    #[test]
    fn sixteen_axes_use_one_reverse_per_corner_and_linearization() {
        let (case, _, _, _) = mos_case();
        case.write(
            "targets.json",
            r#"{
            "deck":"divider.sp","analysis":"op","threads":2,
            "corners":[{"name":"low","params":{"vb":1.1}},{"name":"high","params":{"vb":1.25}}],
            "specs":[{"metric":"v(n15)","min":0.25}]
        }"#,
        );
        let fd = case.run(0, &[]);
        assert!(!fd.contains("gradient_provenance"));
        let adjoint = case.run(0, &["--adjoint"]);
        let work = provenance(&adjoint);
        assert_eq!(
            vector(report(&adjoint), "final"),
            vector(report(&fd), "final")
        );
        assert_eq!(number(report(&adjoint), "steps_used"), 1.);
        // Initial and rail points, each with a fresh verified solve and
        // a shared design solve. FD needs 32 interior and 16 rail probes.
        let baseline = number(report(&fd), "evals_used");
        assert_eq!(baseline, 2. * (2. + 32. + 16.));
        assert_eq!(number(work, "adjoint_solves"), 4.);
        assert_eq!(number(work, "fd_solves"), 0.);
        assert_eq!(number(work, "forward_solves"), 8.);
        assert_eq!(
            number(work, "forward_solves"),
            number(report(&adjoint), "evals_used")
        );
        assert!(number(work, "forward_solves") <= baseline * 0.30);
    }

    #[test]
    fn mixed_margins_preserve_the_surface_schema_and_parallel_bytes() {
        let case = Case::new();
        case.write(
            "divider.sp",
            &DIVIDER.replace("read find v(y) at=0.5", "peak max v(y)"),
        );
        let run = |threads, corners| {
            case.write(
                "targets.json",
                &format!(
                    r#"{{
                "deck":"divider.sp","analysis":"dc","threads":{threads},"corners":{corners},
                "specs":[{{"metric":"v(y)","min":0.2}},{{"metric":"peak","min":0.1}}]
            }}"#
                ),
            );
            case.run(0, &["--adjoint", "--out", "result.json"])
        };
        let single = run(1, r#"[{"name":"tt"}]"#);
        assert_eq!(
            fs::read_to_string(case.0.join("result.json")).unwrap(),
            document(&single)
        );
        let work = provenance(&single);
        let methods = list(work, "margins");
        assert_eq!(methods.len(), 2);
        assert_eq!(field(methods[0], "method"), r#""adjoint""#);
        assert_eq!(field(methods[1], "method"), r#""fd_fallback""#);
        assert!(field(methods[1], "reason").contains("peak"));
        assert_eq!(number(work, "adjoint_solves"), 4.);
        assert_eq!(number(work, "fd_solves"), 7.);
        assert_eq!(number(work, "forward_solves"), 15.);
        let surfaces = list(document(&single), "surfaces");
        assert_eq!(surfaces.len(), 2);
        for (i, surface) in surfaces.iter().enumerate() {
            let mut keys = vec![];
            Json::new(surface, "surface")
                .object(|key, j| {
                    keys.push(key.to_owned());
                    j.skip_value(2)
                })
                .unwrap();
            keys.sort();
            assert_eq!(keys, ["beta", "gradient", "spec_name", "surface_id"]);
            assert_eq!(number(surface, "surface_id"), i as f64);
            assert_eq!(number(methods[i], "surface_id"), i as f64);
        }
        // At the lower rail the analytic probe and inward FD are distinct.
        close(
            vector(surfaces[0], "gradient")[0],
            -2e6 / 1500_f64.powi(2),
            1e-10,
        );
        close(
            vector(surfaces[1], "gradient")[0],
            -2e6 / (1500. * 1500.2),
            1e-10,
        );
        let corners = r#"[{"name":"cold","temp_c":-40},{"name":"tt","temp_c":27},
                         {"name":"warm","temp_c":60},{"name":"hot","temp_c":125}]"#;
        let one = run(1, corners);
        assert_eq!(one, run(4, corners));
        assert_eq!(number(provenance(&one), "adjoint_solves"), 16.);
        assert_eq!(number(provenance(&one), "fd_solves"), 28.);
    }

    #[test]
    fn ac_find_interpolates_projected_gradients_and_reuses_the_final_frequency() {
        let case = Case::new();
        case.write(
            "divider.sp",
            &DIVIDER
                .replace("dec 3 1k 100k", "lin 2 10k 100k")
                .replace("at=10k", "at=55k"),
        );
        case.targets(
            "ac",
            r#"{"metric":"v(y)","min":0.1},{"metric":"ampl","min":0}"#,
        );
        let out = case.run(0, &["--adjoint"]);
        let work = provenance(&out);
        assert_eq!(number(work, "fd_solves"), 0.);
        assert_eq!(number(work, "adjoint_solves"), 8.);
        assert_eq!(number(work, "forward_solves"), 12.);
        let surfaces = list(document(&out), "surfaces");
        let gradient = |hz: f64| {
            let b = std::f64::consts::TAU * hz * 500. * 1e-9;
            -2000. * (1.5 / 1000. + b * b / 500.) / 1.5_f64.hypot(b).powi(3)
        };
        close(vector(surfaces[0], "gradient")[0], gradient(1e5), 1e-10);
        close(
            vector(surfaces[1], "gradient")[0],
            (gradient(1e4) + gradient(1e5)) / 2.,
            1e-10,
        );
    }

    #[test]
    fn design_dependent_sweep_bounds_use_differences_on_the_moving_grid() {
        let case = Case::new();
        for (analysis, fixed, moving) in [
            ("dc", ".dc Vtest 0 1 0.1", ".dc Vdd 0 {rt/1k} {rt/2k}"),
            ("ac", ".ac dec 3 1k 100k", ".ac lin 2 1k {rt*100}"),
        ] {
            case.write("divider.sp", &DIVIDER.replace(fixed, moving));
            case.targets(analysis, r#"{"metric":"v(y)","min":0.1}"#);
            let fd = case.run(0, &[]);
            let out = case.run(0, &["--adjoint"]);
            assert_eq!(report(&out), report(&fd));
            let work = provenance(&out);
            assert_eq!(number(work, "adjoint_solves"), 0.);
            assert!(number(work, "fd_solves") > 0.);
            let method = list(work, "margins")[0];
            assert_eq!(field(method, "method"), r#""fd_fallback""#);
            assert!(field(method, "reason").contains("rt"));
        }
    }

    #[test]
    fn moving_measurement_does_not_invalidate_an_independent_probe() {
        let case = Case::new();
        case.write("divider.sp", &DIVIDER.replace("at=10k", "at={rt*30}"));
        case.targets(
            "ac",
            r#"{"metric":"v(y)","min":0.2},{"metric":"ampl","min":0.1}"#,
        );
        let out = case.run(0, &["--adjoint"]);
        let methods = list(provenance(&out), "margins");
        assert_eq!(field(methods[0], "method"), r#""adjoint""#);
        assert_eq!(field(methods[1], "method"), r#""fd_fallback""#);
        assert!(field(methods[1], "reason").contains("ampl"));
    }

    #[test]
    fn ac_zero_is_local_and_the_forward_budget_includes_adjoint_biases() {
        let case = Case::new();
        case.write(
            "divider.sp",
            &DIVIDER.replace("Vtest vtest 0 0", "Vtest vtest 0 0 ac {vb}"),
        );
        case.write(
            "targets.json",
            r#"{"deck":"divider.sp","analysis":"ac","threads":2,
            "corners":[{"name":"on","params":{"vb":1}},{"name":"off","params":{"vb":0}}],
            "specs":[{"metric":"v(y)","min":0.1},{"metric":"v(vtest)","max":10}]}"#,
        );
        let out = case.run(0, &["--adjoint"]);
        let work = provenance(&out);
        let methods = list(work, "margins");
        for method in &methods[..3] {
            assert_eq!(field(method, "method"), r#""adjoint""#);
        }
        assert_eq!(field(methods[3], "method"), r#""fd_fallback""#);
        assert!(field(methods[3], "reason").contains("zero"));
        // The zero is detected after the reverse solve. Only the affected
        // corner needs perturbations, including one at the lower rail.
        assert_eq!(number(work, "adjoint_solves"), 16.);
        assert_eq!(number(work, "fd_solves"), 7.);
        assert_eq!(number(work, "forward_solves"), 23.);
        let plan = case.0.join("design/plan.json");
        let src = fs::read_to_string(&plan).unwrap();
        let budget = number(provenance(&out), "forward_solves") as u64;
        fs::write(&plan, src.replace("512", &(budget - 1).to_string())).unwrap();
        assert!(case
            .run(5, &["--adjoint", "--out", "missing.json"])
            .contains("LOW_BUDGET"));
        assert!(!case.0.join("missing.json").exists());
        fs::write(plan, src.replace("512", &budget.to_string())).unwrap();
        case.run(0, &["--adjoint"]);
    }

    #[test]
    fn a_later_smooth_point_does_not_hide_an_earlier_magnitude_kink() {
        let case = Case::new();
        case.plan(1000., 500., 2500.);
        case.write(
            "divider.sp",
            "* Balanced when rt = 1k
.param rt=1000
Vdd in 0 0 ac 1
Vneg inv 0 0 ac 1 180
Rhigh in y {rt}
Rlow y 0 1k
Rpos in z {rt}
Rneg z inv 1k
.ac lin 2 10k 100k
.end",
        );
        case.targets(
            "ac",
            r#"{"metric":"v(y)","min":0.1},{"metric":"v(z)","max":10}"#,
        );
        let out = case.run(0, &["--adjoint"]);
        let work = provenance(&out);
        assert_eq!(vector(work, "parameters"), [500.]);
        assert_eq!(field(list(work, "margins")[1], "method"), r#""adjoint""#);
        let prior = list(work, "previous")[0];
        assert_eq!(vector(prior, "parameters"), [1000.]);
        let kink = list(prior, "margins")[1];
        assert_eq!(field(kink, "method"), r#""fd_fallback""#);
        assert!(field(kink, "reason").contains("zero"));
        assert_eq!(number(work, "fd_solves"), 2.);
    }

    #[test]
    fn unsupported_card_maps_keep_the_legacy_fd_steps_with_a_reason() {
        let case = Case::new();
        case.write(
            "divider.sp",
            "* gain\n.param rt=1000\nVin in 0 1\nEg y 0 in 0 {rt/1k}\nR1 y 0 1k\n.op\n.end\n",
        );
        case.targets("op", r#"{"metric":"v(y)","min":0.1}"#);
        let fd = case.run(0, &[]);
        let out = case.run(0, &["--adjoint"]);
        assert_eq!(report(&out), report(&fd));
        let work = provenance(&out);
        assert_eq!(number(work, "fd_solves"), 3.);
        assert_eq!(number(work, "adjoint_solves"), 0.);
        let method = list(work, "margins")[0];
        assert_eq!(field(method, "method"), r#""fd_fallback""#);
        assert!(field(method, "reason").contains("rt"));
    }
}

#[test]
fn issue_1879_center_corners_supersede_spectre_scalar_temp() {
    for (native, spice, parameter) in [("", ".param temp=3", 3.), ("temp=27", "", 27.)] {
        let case = Case::new();
        case.plan(1000., 900., 1100.);
        case.write(
            "divider.scs",
            &format!(
                "simulator lang=spectre
parameters rt=1k {native}
v1 (in 0) vsource dc=1
r1 (in out) resistor r=rt tc1=10m
r2 (out 0) resistor r=1k
o1 dc
simulator lang=spice
{spice}
Vparam p 0 {{temp}}
Vphysical t 0 {{temper}}
.temp 27
.if (temper>100)
Vguard g 0 1
.else
Vguard g 0 0
.endif"
            ),
        );
        let run = |threads, min, max, code| {
            let lo = parameter - 0.01;
            let hi = parameter + 0.01;
            case.write("targets.json", &format!(r#"{{
            "deck":"divider.scs","analysis":"op","threads":{threads},
            "corners":[{{"name":"cold","temp_c":-40}},{{"name":"tt","temp_c":27}},{{"name":"hot","temp_c":125}}],
            "specs":[{{"metric":"v(out)","min":{min},"max":{max}}},
                     {{"metric":"v(p)","min":{lo},"max":{hi}}},
                     {{"metric":"v(t)","min":-41,"max":126}},
                     {{"metric":"v(g)","min":-1,"max":2}}]
        }}"#));
            case.run(code, &[])
        };
        let serial = run(1, 0.45, 0.55, 1);
        assert_eq!(serial, run(4, 0.45, 0.55, 1));
        let checks = list(&serial, "checks");
        assert_eq!(field(checks[0], "reason"), r#""SPECS_NOT_MET""#);

        // A passing range exposes the individual voltages in the trace.
        let wide = run(1, 0.1, 0.9, 0);
        assert_eq!(wide, run(4, 0.1, 0.9, 0));
        let initial = list(report(&wide), "trace")[0];
        let corners = list(initial, "corners");
        assert_eq!(corners.len(), 3);
        for (corner, (ratio, temp)) in corners.iter().zip([(0.33, -40.), (1., 27.), (1.98, 125.)]) {
            let values = vector(corner, "values");
            close(values[0], 1. / (1. + ratio), 1e-14);
            assert_eq!(
                values[1..],
                [parameter, temp, if temp > 100. { 1. } else { 0. }]
            );
        }
    }
}
