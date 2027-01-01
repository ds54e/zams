//! Closed-form event, integration and restart oracles for the typed backend.
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/test_dir.rs"]
mod test_dir;

const DECK: &str = "event outputs
Vin in 0 1 ac 1
R1 out 0 1k
.tran 10p 600p 0 5p
.dc Vin 0 2 1
.ac lin 2 1meg 2meg
.end";
const MODEL: &[&str] = &["--netlist", "bench.sp", "--typed-vams", "model.va"];
const PROBE: &[&str] = &["--probe", "v(out)"];

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Bench {
    fn new(model: &str) -> Self {
        let b = Self(test_dir::create("vams-events"));
        b.write("bench.sp", DECK);
        b.write("model.va", model);
        b
    }
    fn write(&self, file: &str, content: &str) {
        fs::write(self.0.join(file), content).unwrap();
    }
    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap()
    }
    fn ok(&self, args: &[&str]) -> (String, String) {
        let run = self.run(args);
        let err = String::from_utf8(run.stderr).unwrap();
        assert!(run.status.success(), "{args:?} {err}");
        (String::from_utf8(run.stdout).unwrap(), err)
    }
    fn rows(&self, analysis: &str, extra: &[&str]) -> Vec<Vec<f64>> {
        let probe = if analysis == "op" { &[][..] } else { PROBE };
        csv(&self.ok(&[&[analysis], MODEL, probe, extra].concat()).0)
    }
    fn accepted_rows(&self, probes: &str) -> Vec<Vec<f64>> {
        let wave = |threads: &str, file: &str| {
            let run = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&self.0)
                .env("RAYON_NUM_THREADS", threads)
                .arg("sim")
                .args(MODEL)
                .args(["--threads", threads, "--probe", probes])
                .args(["--wave-grid", "accepted", "--wave-out", file])
                .output()
                .unwrap();
            assert!(
                run.status.success(),
                "{}",
                String::from_utf8_lossy(&run.stderr)
            );
            fs::read(self.0.join(file)).unwrap()
        };
        assert!(
            wave("1", "one.zwf") == wave("4", "four.zwf"),
            "accepted waveforms differ"
        );
        csv(&self.ok(&["wave", "query", "one.zwf", "--probe", probes]).0)
    }
}
fn csv(text: &str) -> Vec<Vec<f64>> {
    text.lines()
        .skip(1)
        .map(|row| row.split(',').map(|v| v.parse().unwrap()).collect())
        .collect()
}
fn close(x: f64, want: f64, tol: f64) {
    assert!((x - want).abs() <= tol, "{x} vs {want}");
}

#[test]
fn cross_rearms_when_its_own_threshold_jumps() {
    let b = Bench::new(
        "module m(inout electrical ph,nx);
        integer n;
        analog begin
          @(initial_step) n=1;
          @(cross(V(ph)-V(nx),1)) n=n+1;
          V(nx)<+n;
        end endmodule",
    );
    b.write(
        "bench.sp",
        "moving threshold
I1 0 ph 2u
C1 ph 0 100p ic=0
R1 nx 0 1k
.tran 50n 1.01m uic
.end",
    );
    let rows = b.accepted_rows("v(ph),v(nx)");
    // At 20 mV/us, the ramp passes each integer volt once every 50 us.
    let mut threshold = 1.;
    assert_eq!(rows[0][2], threshold);
    for row in &rows {
        if row[2] != threshold {
            close(row[1], threshold, 1e-8);
            threshold += 1.;
            assert_eq!(row[2], threshold);
        }
    }
    close(rows.last().unwrap()[1], 20.2, 1e-8);
    assert_eq!(threshold, 21.);
}

#[test]
fn coincident_timers_count_then_dump_at_the_same_instant() {
    let b = Bench::new(
        "module m(inout electrical s,c,w);
        integer cnt,r,bad,windows;
        real tick;
        analog begin
          @(initial_step) begin cnt=0; r=5; bad=0; windows=0; end
          @(timer(10n,10n)) begin cnt=cnt+1; tick=$abstime; end
          @(timer(50n,50n)) begin
            r=cnt; if (cnt!=5 || tick!=$abstime) bad=bad+1;
            cnt=0; windows=windows+1;
          end
          V(s)<+transition(r,0,1n);
          V(c)<+transition(bad,0,1n);
          V(w)<+windows;
        end endmodule",
    );
    b.write(
        "bench.sp",
        "accumulate and dump
R1 s 0 1k
R2 c 0 1k
R3 w 0 1k
.tran 25n 2.025u
.end",
    );
    let rows = b.accepted_rows("v(s),v(c),v(w)");
    assert_eq!(rows.last().unwrap()[3], 40.);
    for row in rows {
        assert_eq!(&row[1..3], &[5., 0.], "t={}", row[0]);
    }
}

#[test]
fn issue_1991_transition_finishes_at_the_next_periodic_tick() {
    let b = Bench::new(
        "module m(inout electrical out);
        integer n;
        analog begin
          @(initial_step) n=0;
          @(timer(1u,1u)) n=n+1;
          V(out)<+transition(n,0,1u);
        end endmodule",
    );
    b.write("bench.sp", "linear DAC\nR1 out 0 1k\n.tran 0.1u 20u\n.end");
    let rows = b.rows("sim", &[]);
    assert_eq!(rows.len(), 200);
    for row in rows {
        close(row[1], (row[0] / 1e-6 - 1.).max(0.), 1e-12);
    }
}

#[test]
fn issue_1993_uic_samples_charge_with_initialized_event_slots() {
    for (initial, capacitance) in [("2p", "c"), ("1p", "(1p+c)"), ("(1+V(out))*1p", "c")] {
        let b = Bench::new(&format!(
            "module m(inout electrical out);
            real c;
            analog begin
              @(initial_step) c={initial};
              I(out)<+ddt({capacitance}*V(out));
            end endmodule"
        ));
        b.write(
            "bench.sp",
            "discharge\nR1 out 0 1k\n.ic v(out)=1\n.tran 10p 2n uic\n.end",
        );
        let rows = b.accepted_rows("v(out)");
        close(rows[0][1], 1., 1e-12);
        close(rows.last().unwrap()[1], (-1_f64).exp(), 1e-5);
    }
}

#[test]
fn issue_1993_uic_zero_time_handlers_sample_the_clamped_bias_in_source_order() {
    for handlers in [
        "@(timer(0,1u)) c=2p;",
        "@(initial_step) c=V(ctl)*4p;",
        "@(timer(0,1u)) c=V(ctl)*4p;",
        "@(timer(0,1u)) c=1p; @(initial_step) c=c+1p;",
        "@(timer(0,1u)) c=1p; @(initial_step) c=c+V(out)*1p;",
        "@(above(V(ctl)-0.3)) c=2p;",
        "@(above(V(ctl)-0.3)) n=1; @(timer(0)) c=(1+n)*1p;",
        "@(above(V(ctl)-0.3)) n=1; @(initial_step) c=(1+n)*1p;",
        "@(initial_step) c=1p; @(above(V(ctl)-0.3)) c=c+1p;",
        "@(timer(0)) c=2p; @(above(V(ctl)-0.5)) c=1p;",
    ] {
        let b = Bench::new(&format!(
            "module m(inout electrical out,ctl);
            real c;
            integer n;
            analog begin
              {handlers}
              I(out)<+ddt(c*V(out));
            end endmodule"
        ));
        b.write(
            "bench.sp",
            "discharge
Vref ref 0 1
Ru ref ctl 1k
Rd ctl 0 1k
R1 out 0 1k
.ic v(out)=1
.tran 10p 2n uic
.end",
        );
        let rows = b.accepted_rows("v(out),v(ctl)");
        close(rows[0][2], 0.5, 1e-12);
        close(rows[0][1], 1., 1e-12);
        close(rows.last().unwrap()[1], (-1_f64).exp(), 1e-5);
    }
}

#[test]
fn issue_1993_uic_solves_the_divider_without_precharging_storage() {
    let b = Bench::new(
        "module m(inout electrical out,ctl);
        real c;
        analog begin
          @(timer(0,1u)) c=V(ctl)*4p+V(out)*1p;
          I(out)<+ddt(c*V(out));
        end endmodule",
    );
    // Both start at zero without an IC. A current-fed capacitor has no DC path.
    for (drive, expected) in [("R1 ref out 1k", 1. - (-1_f64).exp()), ("I1 0 out 1m", 1.)] {
        b.write(
            "bench.sp",
            &format!(
                "charge
Vref ref 0 1
Ru ref ctl 1k
Rd ctl 0 1k
{drive}
.tran 10p 2n uic
.end"
            ),
        );
        let rows = b.accepted_rows("v(out),v(ctl)");
        close(rows[0][2], 0.5, 1e-12);
        close(rows[0][1], 0., 1e-12);
        close(rows.last().unwrap()[1], expected, 1e-5);
    }
}

#[test]
fn issue_1993_uic_handlers_read_initial_storage_and_solve_algebraic_controls() {
    let b = Bench::new(
        "module m(inout electrical out,ctl);
        real c;
        analog begin
          @(initial_step) c=(1+V(ctl))*1p;
          I(out)<+ddt(c*V(out));
        end endmodule",
    );
    // The resistor pulls ctl toward 1 V. The initial winding current or
    // capacitor voltage sets the control sampled by the event at t=0.
    for (storage, ctl) in [
        ("Cc ctl 0 1p", 0.),
        ("Cc ctl 0 1p IC=0.5", 0.5),
        ("Vctl ctl 0 0.5\n.ic v(ctl)=0.5", 0.5),
        ("Cc ctl 0 1p\n.ic v(ctl)=0.25", 0.25),
        ("Cc ctl ref 1p IC=0.5", 1.5),
        ("Cc ctl 0 1p IC=1\nCd ctl 0 1p", 0.5),
        ("Lc ctl 0 1u", 1.),
        ("Lc ctl 0 1u IC=0.5m", 0.5),
    ] {
        b.write(
            "bench.sp",
            &format!(
                "charge
Vref ref 0 1
Ru ref ctl 1k
{storage}
R1 ref out 1k
.tran 10p 2n uic
.end"
            ),
        );
        let rows = b.accepted_rows("v(out),v(ctl)");
        close(rows[0][1], 0., 1e-12);
        close(rows[0][2], ctl, 1e-12);
        close(rows.last().unwrap()[1], 1. - (-2. / (1. + ctl)).exp(), 1e-5);
    }
}

const RAIL_CHARGE: &str = "module m(inout electrical out,ref);
    real c;
    analog begin
      @(timer(0,1u)) c=(2+V(out,ref))*1p;
      I(out,ref)<+ddt(c*V(out,ref));
    end endmodule";

#[test]
fn issue_1993_uic_holds_the_branch_difference_to_a_driven_rail() {
    let b = Bench::new(RAIL_CHARGE);
    for (ic, start, tau_ns) in [
        ("", 1., 2.),
        (".ic v(out)=0.5 v(ref)=0.25", 1.25, 2.25),
        // The reversed parallel IC supplies 0.5 pC. The sampled 2.5 pF
        // and the 1 pF linear capacitor share it in the main projection.
        ("Cp ref out 1p ic=-0.5", 1. + 0.5 / 3.5, 3.5),
    ] {
        b.write(
            "bench.sp",
            &format!("rail\nVref ref 0 1\nR1 out 0 1k\n{ic}\n.tran 10p 2n uic\n.end"),
        );
        let rows = b.accepted_rows("v(out),v(ref)");
        close(rows[0][1], start, 1e-12);
        close(rows[0][2], 1., 1e-12);
        close(
            rows.last().unwrap()[1],
            start * (-2_f64 / tau_ns).exp(),
            1e-5,
        );
    }
}

#[test]
fn issue_1993_uic_coupling_does_not_precharge_a_grounded_event_branch() {
    let b = Bench::new(
        "module m(inout electrical out);
        real c;
        analog begin
          @(timer(0,1u)) c=(1+V(out))*1p;
          I(out)<+ddt(c*V(out));
        end endmodule",
    );
    b.write(
        "bench.sp",
        "coupling\nVref ref 0 1\nCx out ref 1f\nR1 out 0 1k\n.tran 10p 2n uic\n.end",
    );
    let rows = b.accepted_rows("v(out)");
    // The event sees zero. The rail step then injects 1 fC into 1001 fF.
    close(rows[0][1], 1. / 1001., 1e-12);
    close(
        rows.last().unwrap()[1],
        (-2_f64 / 1.001).exp() / 1001.,
        1e-7,
    );
}

#[test]
fn issue_1993_uic_floating_event_branch_keeps_supernode_kcl() {
    let b = Bench::new(&RAIL_CHARGE.replace("2+V(out,ref)", "1.5+V(out)"));
    b.write(
        "bench.sp",
        "floating\nVdd dd 0 1\nR1 out 0 1k\nR2 dd ref 1k\n.tran 10p 2n uic\n.end",
    );
    let rows = b.accepted_rows("v(out),v(ref)");
    // Equal returns set both plates to 0.5 V. The 2 pF sees 2 kOhm.
    close(rows[0][1], 0.5, 1e-12);
    close(rows[0][2], 0.5, 1e-12);
    close(rows.last().unwrap()[1], 0.5 * (-0.5_f64).exp(), 1e-5);
}

#[test]
fn issue_1993_uic_samples_the_driven_gate_without_clamping_meyer_history() {
    let b = Bench::new(
        "module m(inout electrical out,g);
        real c;
        analog begin
          @(timer(0,1u)) c=(1+V(g))*1p;
          I(out)<+ddt(c*V(out));
        end endmodule",
    );
    b.write(
        "bench.sp",
        "Meyer rate histories
Vg g 0 1
Vdd dd 0 1
R2 dd d 1k
.model nch nmos level=1 vto=0.45 kp=200u tox=4n
M1 d g 0 0 nch w=1u l=1u
R1 out 0 1k
.ic v(out)=1
.tran 10p 2n uic
.end",
    );
    let rows = b.accepted_rows("v(out),v(g)");
    close(rows.last().unwrap()[2], 1., 1e-12);
    close(rows.last().unwrap()[1], (-1_f64).exp(), 1e-5);
}

#[test]
fn issue_1993_uic_source_laws_override_algebraic_ic_during_sampling() {
    let b = Bench::new(
        "module m(inout electrical out,ref);
        real c;
        analog begin
          @(timer(0,1u)) c=(1+V(ref))*1p;
          I(out)<+ddt(c*V(out));
        end endmodule",
    );
    for law in [
        "Vref ref 0 1",
        "Vdd dd 0 1\nRu dd mid 1k\nRd mid 0 1k\nE1 ref 0 mid 0 2",
        "Vdd dd 0 1\nE1 ref 0 VALUE={2*v(dd)-1}",
        // Here KCL at mid determines ref. If the extra hold makes the
        // trial singular, the ordinary projection still supplies 1 V.
        "G1 ref 0 mid 0 1m\nG2 mid 0 ref 0 1m\nI1 0 mid 1m",
    ] {
        b.write(
            "bench.sp",
            &format!(
                "voltage law
{law}
R2 ref 0 1k
R1 out 0 1k
.ic v(out)=1 v(ref)=0
.tran 10p 2n uic
.end"
            ),
        );
        let rows = b.accepted_rows("v(out),v(ref)");
        close(rows[0][2], 1., 1e-12);
        close(rows.last().unwrap()[1], (-1_f64).exp(), 1e-5);
    }
}

#[test]
fn issue_1993_uic_charge_handler_survives_the_four_pin_vbic_retry() {
    let lib = osdi_dir::osdi_dir().join("osdi/vbic_1p3.osdi");
    if !lib.is_file() {
        return;
    }
    let b = Bench::new(RAIL_CHARGE);
    let deck = include_str!("../../../zams-solve/tests/support/v0161/vbic4.sp")
        .replace("pre_osdi osdi/vbic_1p3.osdi", "Vref ref 0 1\nR1 out 0 1k");
    b.write("bench.sp", &deck);
    let (output, log) =
        b.ok(&[&["sim"], MODEL, PROBE, &["--osdi", lib.to_str().unwrap()]].concat());
    // Only the main projection publishes the warning. The trial must
    // still recover the full rail before the event samples V(out,ref).
    assert_eq!(log.matches("uic jump failed with terminal bias").count(), 1);
    close(csv(&output).last().unwrap()[1], (-0.15_f64).exp(), 1e-6);
}

#[test]
fn issues_1992_1993_uic_and_resampled_limiter_are_byte_identical_at_one_and_four_workers() {
    let b = Bench::new(RAIL_CHARGE);
    b.write(
        "bench.sp",
        "limiter on a discharging event capacitor
Vref ref 0 1
R1 out 0 1k
B1 limited 0 V={tanh(50*(v(out)-0.6))}
R2 limited 0 1k
.tran 10p 2n uic
.end",
    );
    let run = |threads, file: &str| {
        let options = [
            "--method",
            "gear",
            "--threads",
            threads,
            "--probe",
            "v(out),v(limited)",
            "--wave-out",
            file,
        ];
        b.ok(&[&["sim"], MODEL, &options].concat());
        fs::read(b.0.join(file)).unwrap()
    };
    assert!(
        run("1", "one.zwf") == run("4", "four.zwf"),
        "print-grid waveform bytes differ"
    );
    let rows = csv(&b
        .ok(&["wave", "query", "one.zwf", "--probe", "v(out),v(limited)"])
        .0);
    assert_eq!(rows.len(), 201);
    close(rows.last().unwrap()[1], (-1_f64).exp(), 1e-4);
    for row in rows {
        close(row[2], (50. * (row[1] - 0.6)).tanh(), 1e-12);
    }
}

#[test]
fn issue_1993_provisional_initializers_can_read_slots_and_earlier_blocks() {
    for init in [
        "begin r=1k; m=n; end",
        "r0=500; @(initial_step) r=2*r0; @(initial_step) m=n;",
        // The provisional divide fails until the timer has run.
        "r=1k; @(initial_step) m=1/n;",
    ] {
        let b = Bench::new(&format!(
            "module m(inout electrical out,monitor);
            real n,m,r0,r;
            analog begin
              @(timer(0,1u)) n=n+1;
              @(initial_step) {init}
              I(out)<+V(out)/r;
              I(monitor)<+m*1m;
            end endmodule"
        ));
        b.write(
            "bench.sp",
            "resistor\nI1 0 out 1m\nR1 monitor 0 1k\n.tran 10p 2n\n.end",
        );
        for row in b.accepted_rows("v(out),v(monitor)") {
            close(row[1], 1., 1e-12);
            close(row[2], -1., 1e-12);
        }
    }
}

#[test]
fn issue_1993_initial_resistance_seeds_only_the_first_solve() {
    // The timer sees r=0 before initial_step and can overwrite it. The
    // stamped resistance must already be finite for the provisional solve.
    for (timer, resistance) in [
        ("n=0;", "r"),
        ("r=2k;", "r"),
        ("begin n=r; r=2k; end", "(r+n)"),
    ] {
        let b = Bench::new(&format!(
            "module m(inout electrical out);
            real r,n;
            analog begin
              @(timer(0,1u)) {timer}
              @(initial_step) r=1k;
              I(out)<+V(out)/{resistance};
            end endmodule"
        ));
        b.write("bench.sp", "resistor\nI1 0 out 1m\n.tran 10p 2n\n.end");
        for row in b.accepted_rows("v(out)") {
            close(row[1], 1., 1e-12);
        }
    }
}

#[test]
fn timer_rise_fall_and_restart_in_mid_ramp() {
    let src = "module m(inout electrical out); integer x;
    analog begin
        @(initial_step) x=x+1;
        @(timer(100p,200p)) x=1-x;
        V(out)<+transition(x,20p,40p,80p);
    end endmodule";
    let b = Bench::new(src);
    assert_eq!(b.rows("op", &[])[0][1], 1.);
    for row in b.rows("dc", &[]) {
        assert_eq!(row[1], 1.);
    }
    for row in b.rows("ac", &[]) {
        assert_eq!(row[3], 0.);
    }
    let cold = b.rows("sim", &["--save-state", "state", "--save-at", "150p"]);
    assert_eq!(cold.len(), 60);
    for row in &cold {
        let t = row[0] * 1e12;
        let edge = |start: f64, duration: f64| ((t - start) / duration).clamp(0., 1.);
        close(
            row[1],
            1. - edge(120., 80.) + edge(320., 40.) - edge(520., 80.),
            1e-12,
        );
    }
    let tail = b.rows("sim", &["--restart", "state"]);
    assert!(tail.len() > 40);
    assert_eq!(tail, cold[cold.len() - tail.len()..]);
    for hit in [false, true] {
        let (_, stats) = b.ok(&[
            &["sim"],
            MODEL,
            PROBE,
            &["--incremental", "--cache-dir", "cache", "--verify-cold"],
        ]
        .concat());
        assert!(
            stats.contains(&format!("cache_hit={hit}")) && stats.contains("verify_cold_0_ulp=true"),
            "{stats}"
        );
    }
    b.write("model.va", &src.replace("1-x", "2-x"));
    let bad = b.run(&[&["sim"], MODEL, PROBE, &["--restart", "state"]].concat());
    assert!(!bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("mismatch"));
}

#[test]
fn rc_cross_above_and_timer_count_once_after_rejection() {
    let b = Bench::new(
        "module m(inout electrical in,out,count,tick,high);
        integer x;
        real stamp,atick,above_time;
        analog begin
          @(cross(V(in)-0.5,+1)) begin x=x+1; stamp=$abstime*1e12; end
          @(above(V(in)-0.75)) begin x=x+10; above_time=$abstime*1e12; end
          @(timer(97p,109p)) begin x=x+100; atick=$abstime*1e12; end
          V(out)<+stamp;
          V(count)<+x;
          V(tick)<+atick;
          V(high)<+above_time;
        end endmodule",
    );
    b.write(
        "bench.sp",
        "rc
Vin src 0 pulse(0 1 1p 1p 1p 1n 2n)
Rin src in 1k
C1 in 0 100f
R1 out 0 1k
R2 count 0 1k
R3 tick 0 1k
R4 high 0 1k
.tran 10p 600p 0 70p
.end",
    );
    let run = |extra: &[&str]| {
        b.ok(&[
            &["sim"],
            MODEL,
            &[
                "--probe",
                "v(out),v(count),v(tick),v(high)",
                "--profile",
                "--reltol",
                "1e-6",
            ],
            extra,
        ]
        .concat())
    };
    let (text, profile) = run(&["--save-state", "state", "--save-at", "115p"]);
    assert!(
        profile.split_whitespace().any(|s| s
            .strip_prefix("lte_rejected=")
            .is_some_and(|n| n.parse::<usize>().unwrap() > 0)),
        "{profile}"
    );
    let rows = csv(&text);
    let tail = csv(&run(&["--restart", "state"]).0);
    assert!(tail.len() > 40);
    assert_eq!(tail, rows[rows.len() - tail.len()..]);
    // RC response after a 1 ps linear input ramp ending at 2 ps, tau=100 ps.
    let time = |v: f64| 2. + 100. * ((-100. * (-0.01_f64).exp_m1()) / (1. - v)).ln();
    let last = rows.last().unwrap();
    close(last[1], time(0.5), 1.);
    close(last[4], time(0.75), 1.);
    assert_eq!(last[2], 511.);
    for row in rows {
        let t = row[0] * 1e12;
        let k = ((t - 97.) / 109.).floor();
        let tick = if k < 0. { 0. } else { 97. + k * 109. };
        close(row[3], tick, 1e-12);
    }
}

#[test]
fn integrator_initial_bias_ac_and_transient() {
    let b = Bench::new(
        "module m(inout electrical in,out);
    analog V(out)<+idt(V(in)*1e9,2); endmodule",
    );
    assert_eq!(b.rows("op", &[])[0][1], 2.);
    for row in b.rows("dc", &[]) {
        assert_eq!(row[1], 2.);
    }
    for row in b.rows("ac", &[]) {
        close(row[1], 0., 1e-12);
        close(row[2], -1e9 / (std::f64::consts::TAU * row[0]), 1e-10);
    }
    for row in b.rows("sim", &[]) {
        close(row[1], 2. + 1e9 * row[0], 1e-11);
    }
}

#[test]
fn open_loop_idt_tracks_sine_as_reltol_tightens() {
    let b = Bench::new(
        "module m(inout electrical in,out);
         analog V(out)<+idt(V(in)*1e9,2); endmodule",
    );
    // No other storage can drive the adaptive step controller.
    b.write(
        "bench.sp",
        "sine integral
Vin in 0 sin(0 1 5g)
R1 out 0 1k
.tran 10p 600p 0 10p
.end",
    );
    let error = |tol: &str| {
        let (text, profile) =
            b.ok(&[&["sim"], MODEL, PROBE, &["--profile", "--reltol", tol]].concat());
        let rows = csv(&text);
        assert_eq!(rows.len(), 60);
        let omega = std::f64::consts::TAU * 5e9;
        let peak = rows
            .iter()
            .map(|row| {
                let exact = 2. + 1e9 * (1. - (omega * row[0]).cos()) / omega;
                (row[1] - exact).abs()
            })
            .fold(0., f64::max);
        (peak, profile)
    };
    let (loose, _) = error("1e-3");
    let (tight, profile) = error("1e-6");
    assert!(
        tight < 5e-6 && tight < loose / 10.,
        "loose={loose} tight={tight}"
    );
    assert!(
        profile.split_whitespace().any(|s| s
            .strip_prefix("lte_rejected=")
            .is_some_and(|n| n.parse::<usize>().unwrap() > 0)),
        "{profile}"
    );
}

#[test]
fn hidden_state_and_unsupported_events_report_the_offending_token() {
    let b = Bench::new("");
    for (body, col, token, cause) in [
        ("V(out)<+x;", 11, "x", "VAMS-L006"),
        ("if (V(out)>0) @(timer(1p)) x=1;", 17, "@", "VAMS-TYPE001"),
        // Both expressions are valid. The voltage-only adapter rejects the guard.
        ("@(cross(V(out)*2-1)) x=1;", 5, "cross", "VAMS-BIND001"),
        ("@(cross(sin(V(out)))) x=1;", 5, "cross", "VAMS-BIND001"),
        (
            "I(out)<+transition(V(out)>0,0,1p) + absdelay(V(out),2p);",
            28,
            ">",
            "VAMS-BIND001",
        ),
        (
            "I(out)<+transition(V(out),0,1p);",
            11,
            "transition",
            "VAMS-TRANS001",
        ),
        ("@(timer(V(out))) x=1;", 3, "@", "VAMS-TYPE001"),
        ("@(timer(1p,V(out))) x=1;", 14, "V", "VAMS-ELAB007"),
    ] {
        b.write(
            "model.va",
            &format!(
                "module m(inout electrical out); real x;\nanalog begin\n  {body}\nend endmodule"
            ),
        );
        let run = b.run(&[&["sim"], MODEL, PROBE].concat());
        let err = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(3), "{err}");
        assert!(
            err.contains(&format!(
                "UNSUPPORTED_VAMS model.va:3:{col} construct={token} analysis=tran cause={cause}"
            )),
            "{err}"
        );
    }
}

#[test]
fn filtered_initial_step_never_fires_unconditionally() {
    let b = Bench::new("");
    for names in [
        r#""dc""#,
        r#""ac""#,
        r#""tran""#,
        r#""bogus""#,
        r#""dc","tran""#,
    ] {
        b.write(
            "model.va",
            &format!(
                "module m(inout electrical out); integer x;
analog begin
  @(initial_step({names})) x=1;
  V(out)<+x;
end endmodule"
            ),
        );
        for (command, analysis) in [("sim", "tran"), ("op", "op"), ("dc", "dc"), ("ac", "ac")] {
            let run = b.run(&[&[command], MODEL].concat());
            let err = String::from_utf8_lossy(&run.stderr);
            assert_eq!(run.status.code(), Some(3), "{names} {command} {err}");
            assert!(err.contains(&format!(
                "UNSUPPORTED_VAMS model.va:3:5 construct=initial_step analysis={analysis} cause=VAMS-TYPE001"
            )), "{err}");
        }
    }
}

#[test]
fn refusal_spans_and_exit_codes() {
    let b = Bench::new("");
    for (body, token) in [
        ("I(out)<+$table_model(V(out),\"file\");", "$table_model"),
        ("I(out)<+idt(1,2,1);", "idt"),
        ("if (V(out)>0) I(out)<+ddt(V(out));", "ddt"),
        ("if (V(out)>0) I(out)<+transition(1);", "transition"),
        ("I(out)<+transition(V(out),0,1p);", "transition"),
        ("I(out)<+transition(1);", "transition"),
        ("I(out)<+$random;", "$random"),
        ("I(out)<+$fopen(\"a\");", "$fopen"),
        ("$fwrite(1,\"a\");", "$fwrite"),
    ] {
        b.write(
            "model.va",
            &format!("module m(inout electrical out);\nanalog begin\n  {body}\nend endmodule"),
        );
        let col = 3 + body.find(token).unwrap();
        for (command, analysis) in [("sim", "tran"), ("ac", "ac")] {
            let result = b.run(&[&[command], MODEL, PROBE].concat());
            let err = String::from_utf8_lossy(&result.stderr);
            assert_eq!(result.status.code(), Some(3), "{err}");
            let expected = format!(
                "UNSUPPORTED_VAMS model.va:3:{col} construct={token} analysis={analysis} cause="
            );
            assert!(err.contains(&expected), "{err}");
        }
    }
}

fn cosim_bench() -> Bench {
    let b = Bench::new("");
    let examples = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples/cosim-vams");
    for name in ["pulse.sv", "island.sp", "filter.va"] {
        fs::copy(examples.join(name), b.0.join(name)).unwrap();
    }
    b.write(
        "map.json",
        &include_str!("../../examples/cosim-vams/map.json")
            .replace("\"driver\"", "\"typed\"")
            .replace("\"module\"", "\"top\""),
    );
    b
}

#[test]
fn typed_cosim_rejects_hidden_state_at_the_read() {
    let b = cosim_bench();
    b.write(
        "detect.vams",
        "module threshold(input electrical trig, output electrical flag,out); real x;
analog begin
  V(out)<+x;
end endmodule",
    );
    let run = b.run(&[
        "cosim",
        "--connect",
        "map.json",
        "--sv",
        "pulse.sv",
        "--top",
        "pulse",
        "--digital-backend",
        "icarus",
        "--digital-bin",
        "iverilog",
    ]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert_eq!(run.status.code(), Some(3), "{err}");
    assert!(
        err.lines().any(|line| line.contains("UNSUPPORTED_VAMS ")
            && line.ends_with("detect.vams:3:11 construct=x analysis=cosim cause=VAMS-L006")),
        "{err}"
    );
}

#[test]
fn typed_cosim_replay_and_worker_counts_are_bit_exact() {
    let b = cosim_bench();
    b.write(
        "detect.vams",
        "module threshold(input electrical trig, output electrical flag,out);
        integer n;
        analog begin
          @(timer(60p,120p)) n=n+1;
          @(cross(V(trig)-0.5,+1)) n=n+10;
          V(flag)<+transition(n,12p,18p);
          V(out)<+idt(1e9,0.5);
        end endmodule",
    );
    let run = |threads: &str, extra: &[&str]| {
        let (output, _) = b.ok(&[
            &[
                "cosim",
                "--connect",
                "map.json",
                "--sv",
                "pulse.sv",
                "--top",
                "pulse",
                "--probe",
                "v(filter.out),v(detector.flag),v(detector.out)",
                "--digital-backend",
                "icarus",
                "--digital-bin",
                "iverilog",
                "--threads",
                threads,
                "--wave-out",
                "wave.zwf",
                "--event-log",
                "log.events",
            ][..],
            extra,
        ]
        .concat());
        let field = |key: &str| {
            output
                .lines()
                .find_map(|s| s.strip_prefix(key))
                .unwrap()
                .trim()
                .to_owned()
        };
        assert!(
            field("island[detector].rollback_count=")
                .parse::<usize>()
                .unwrap()
                > 0
        );
        close(
            field("v(detector.out) =").parse().unwrap(),
            0.5 + 240e-12 * 1e9,
            1e-12,
        );
        assert_eq!(field("v(detector.flag) =").parse::<f64>().unwrap(), 12.);
        (
            field("committed_trajectory_hash="),
            field("event_log_hash="),
            fs::read(b.0.join("wave.zwf")).unwrap(),
            fs::read(b.0.join("log.events")).unwrap(),
        )
    };
    let cold = run("1", &[]);
    for threads in ["2", "4", "8", "12"] {
        assert!(cold == run(threads, &[]), "{threads} workers");
    }
    assert!(cold == run("1", &["--save-at", "105ps", "--save-state", "state"]));
    assert!(cold == run("1", &["--restart", "state"]));
}

#[test]
fn initial_step_resistance_is_available_for_the_first_stamp() {
    let model = "module m(inout electrical out);
        parameter real w=2u, l=1u;
        real r;
        analog begin
          @(initial_step) r=1k*l/w;
          I(out)<+V(out)/r;
        end endmodule";
    let b = Bench::new(model);
    for hint in ["", ".nodeset v(out)=0.5"] {
        b.write(
            "bench.sp",
            &format!("divider\nVin in 0 1\nR1 in out 500\n{hint}\n.tran 1n 3n\n.end"),
        );
        assert_eq!(b.rows("dc", &[]), [vec![0.5]]);
        let rows = b.rows("sim", &[]);
        assert_eq!(rows.len(), 3);
        for row in rows {
            assert_eq!(row[1], 0.5);
        }
    }

    // A genuinely singular initial law must still fail stamp validation.
    b.write("model.va", &model.replace("1k*l/w", "0"));
    let run = b.run(&[&["dc"], MODEL, PROBE].concat());
    assert_eq!(run.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&run.stderr).contains("invalid initial device stamp"));
}

#[test]
fn startup_events_fire_once_and_static_analyses_freeze_the_bias() {
    let b = Bench::new(
        "module m(inout electrical in,out);
integer x;
analog begin
  @(initial_step) x=x+1;
  @(timer(0)) x=x+2;
  @(cross(V(in)-0.5,+1)) x=x+4;
  V(out)<+x;
end endmodule",
    );
    for row in b.rows("sim", &[]) {
        assert_eq!(row[1], 3.);
    }
    for row in b.rows("dc", &[]) {
        assert_eq!(row[1], 1.);
    }
    for row in b.rows("ac", &[]) {
        assert_eq!(row[3], 0.);
    }

    b.write(
        "model.va",
        "module m(inout electrical out);
        integer x;
        analog begin
          @(timer(0)) x=2;
          @(initial_step) x=x+1;
          V(out)<+x;
        end endmodule",
    );
    for row in b.rows("sim", &[]) {
        assert_eq!(row[1], 3.);
    }
    for row in b.rows("dc", &[]) {
        assert_eq!(row[1], 1.);
    }

    for (event, body) in [
        ("above", "above(V(in)-0.5)"),
        ("initial_step", "initial_step"),
    ] {
        b.write(
            "model.va",
            &format!(
                "module m(inout electrical in,out);
real x;
analog begin
  @({body}) x=x+V(in);
  V(out)<+x;
end endmodule"
            ),
        );
        for row in b.rows("sim", &[]) {
            assert_eq!(row[1], 1.);
        }
        for command in ["op", "ac"] {
            let out = b.run(&[&[command], MODEL].concat());
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(3), "{err}");
            assert!(
                err.contains(&format!(
                    "UNSUPPORTED_VAMS model.va:4:5 construct={event} analysis={command} cause="
                )),
                "{err}"
            );
        }
    }
}
