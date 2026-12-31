#[path = "../support/v0270.rs"]
mod support;
use support::Bench;

fn fixture(source: &str, delta: f64, limit: Option<f64>) -> Bench {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps\nmodule sar(input [63:0] v);endmodule",
    );
    b.put(
        "dut.sp",
        format!("differential\nVref ref 0 0.25\n{source}\n.tran 1p 10p\n.end\n"),
    );
    let checks = limit.map_or(String::new(), |max| {
        format!(r#","checks":{{"rnm_drift":[{{"port":"v","max_v":{max}}}]}}"#)
    });
    b.put("map.json",format!(r#"{{"schema_version":3,"structure":{{"ports":{{"a2d_real":[{{"port":"v","node":"out","ref_node":"ref","delta_abs":{delta}}}]}}}}{checks}}}"#));
    b
}
const RAMP: &str = "V1 out ref PWL(0 0 10p 1)";
fn metric(text: &str, name: &str) -> f64 {
    text.lines()
        .find_map(|s| s.strip_prefix(&format!("rnm_drift[v].{name}=")))
        .unwrap()
        .parse()
        .unwrap()
}

#[test]
fn ramp_and_interior_parabola_have_bounded_verdicts() {
    for source in [RAMP, "B1 out ref V=1-(time/5.137p-1)^2"] {
        for (limit, code) in [(1.0001, 0), (0.9999, 1), (1., 5)] {
            let b = fixture(source, 2., Some(limit));
            let out = b.run("result", &[]);
            let text = String::from_utf8_lossy(&out.stdout);
            assert_eq!(
                out.status.code(),
                Some(code),
                "{source} {limit} {text} {}",
                String::from_utf8_lossy(&out.stderr)
            );
            assert!((metric(&text, "dut_v") - 1.).abs() < 1e-12, "{text}");
        }
    }
}

#[test]
fn mid_tick_publication_preserves_both_maxima_on_restore() {
    let b = fixture(RAMP, 0.15, None);
    let parent = b.ok("parent", &["--save-at", "4ps", "--save-state", "image"]);
    let child = b.ok("child", &["--restart", "image"]);
    assert!(child.contains("rnm_drift[v].status=NOT_CHECKED"));
    for (name, expected) in [("internal_v", 0.15), ("dut_v", 0.2)] {
        assert!((metric(&parent, name) - expected).abs() < 1e-12, "{parent}");
        assert_eq!(
            metric(&parent, name).to_bits(),
            metric(&child, name).to_bits()
        );
    }
    assert_eq!(b.bytes("parent.events"), b.bytes("child.events"));
}
