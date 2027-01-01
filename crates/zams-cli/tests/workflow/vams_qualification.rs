use super::{fs, log_field, Fixture};

impl Fixture {
    // All numeric columns are printed with round-trip precision.
    fn identical_traces(&self, args: &[&str]) -> (String, String) {
        let (one, report) = self.repeatable(args);
        let eight = self.success(&[args, &["--threads", "8"]].concat());
        assert_eq!(one, eight);
        (one, report)
    }
}

#[test]
fn issue_2397_declared_event_indices_retain_the_failed_test_value() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "sample
Va a 0 0.7
Vc ck 0 PULSE(0 1 1u 1n 1n 0.4u 1u)
Rd d 0 1k
.tran 10n 2u
.meas tran vd find v(d) at=1.5u
.end",
    )
    .unwrap();
    for (event, body, value, expected) in [
        (
            "cross(V(ck)-0.5, 1)",
            "code = 0; r = V(a);
          for (i=5; i>=0; i=i-1)
            if (r >= (code + (1<<i))/64.0) code = code + (1<<i);",
            "code/64.0",
            0.6875,
        ),
        (
            "cross(V(ck)-0.5, 1)",
            "for(i=1; i<=4; i=i+1) code=code+1;",
            "code+i",
            9.,
        ),
        (
            "initial_step",
            "for(i=3; i<2; i=i+1) code=code+1;",
            "code+i",
            3.,
        ),
        (
            "initial_step",
            "for(i=4; i>0; i=i-2) code=code+i;",
            "code+i",
            6.,
        ),
    ] {
        fs::write(
            f.0.join("load.vams"),
            format!(
                "module adc(inout electrical a, ck, d);
          integer i, code;
          real r;
          analog begin
            @(initial_step) code = 0;
            @({event}) begin {body} end
            V(d) <+ transition({value}, 0, 1n);
          end
        endmodule"
            ),
        )
        .unwrap();
        let (_, report) = f.identical_traces(&[
            "sim",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(d)",
        ]);
        assert_eq!(
            log_field(&report, "vd = ").parse::<f64>().unwrap(),
            expected
        );
    }
}
