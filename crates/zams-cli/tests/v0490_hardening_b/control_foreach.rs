use crate::cold_cli::Bench;

fn divider(script: &str) -> Bench {
    let b = Bench::new();
    b.deck(&format!(
        "V1 in 0 1
R1 in out 1k
R2 out 0 1k
.control
{script}
.endc"
    ));
    b
}

fn check_after_loop(setup: &str) {
    let b = divider(&format!(
        "{setup}
foreach r 1k 2k 3k
 echo pass $r
end
echo after the loop: $r
alter r2 = $r
op
print v(out)"
    ));
    let out = b.ok(&["case.sp", "--threads", "1"]);
    assert!(
        out.contains("pass 1k\npass 2k\npass 3k\nafter the loop: 3k\n"),
        "{out}"
    );
    let voltage: f64 = out
        .split_once("v(out) = ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert_eq!(voltage, 0.75);
}

#[test]
fn foreach_overwrites_existing_variable() {
    check_after_loop("set r = 1k");
}

#[test]
fn foreach_keeps_new_variable() {
    check_after_loop("");
}

#[test]
fn nested_loops_share_global_bindings() {
    let b = divider(
        "foreach r 1k 2k
 echo outer $r
 foreach R 4k 5k
  set last = $r
 end
 echo inner $r
end
echo final $r $last
op",
    );
    let out = b.ok(&["case.sp"]);
    assert!(
        out.contains("outer 1k\ninner 5k\nouter 2k\ninner 5k\nfinal 5k 5k\n"),
        "{out}"
    );
}

#[test]
fn later_analysis_uses_final_binding_in_compat_and_execution() {
    let b = divider(
        "foreach stop 0 2u
 echo pass $stop
end
tran 1n $stop",
    );
    b.ok(&["compat", "case.sp"]);
    assert!(b.ok(&["case.sp"]).contains("2001 points"));
}

#[test]
fn compat_preserves_assignment_to_foreach_variable() {
    let b = divider(
        "foreach stop 1u 0
 set stop=2u
end
tran 1n $stop",
    );
    b.ok(&["compat", "case.sp"]);
    assert!(b.ok(&["case.sp"]).contains("2001 points"));
}
