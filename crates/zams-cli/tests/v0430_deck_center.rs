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
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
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
        assert_eq!(field(&text, "schema"), r#""zams.result/2""#);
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
fn ordinary_linearized_surfaces_can_still_have_deck_labels() {
    let case = Case::new();
    case.plan(2499., 500., 2500.);
    let plan = case.0.join("design/plan.json");
    let linear = fs::read_to_string(&plan)
        .unwrap()
        .replace(r#""gradient":[0]"#, r#""gradient":[1]"#);
    fs::write(&plan, linear).unwrap();
    // There is no targets.json. A real gradient still selects the original stepper.
    let text = case.run(0, &[]);
    let r = report(&text);
    assert_eq!(vector(r, "final"), [2500.]);
    assert_eq!(number(r, "final_beta"), 1.);
    assert!(!r.contains("worst_margin"));
}
