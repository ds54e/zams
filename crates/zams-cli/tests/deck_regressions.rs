//! Exercise the full command path and compare round-trip output at each worker count.
#[path = "support/variation.rs"]
mod support;
use support::Fixture;

fn stable<T: PartialEq + std::fmt::Debug>(mut run: impl FnMut(&str) -> T) -> T {
    let one = run("1");
    for threads in ["4", "8"] {
        assert_eq!(one, run(threads), "{threads} workers");
    }
    one
}

#[test]
fn comma_joined_passive_pins_preserve_unit_values() {
    let op = |card: &str| {
        let f = Fixture::new(&format!("* title\nV1 in 0 1\n{card}\n.end\n"));
        stable(|n| f.run(&["op", "test.sp", "--threads", n], 0))
    };
    for card in ["R1 in,0 1kohm", "R1 in, 0 1kohm", "R1 in,0 r=1kohm"] {
        assert_eq!(op(card), "v(in),i(v1)\n1,-0.001\n");
    }
    assert_eq!(op("C1 in,0 1pF"), op("C1 in 0 1p"));
    // A capacitor is open at DC. Check the scale and both pins at frequency too.
    let ac = |card: &str| {
        let f = Fixture::new(&format!(
            "* filter\nV1 in 0 AC 1\nR1 in,out 2kohm\n{card}\n.ac lin 3 1meg 3meg\n.end\n"
        ));
        stable(|n| {
            f.run(
                &[
                    "ac",
                    "test.sp",
                    "--probe",
                    "v(out)",
                    "--threads",
                    n,
                    "-o",
                    "ac.csv",
                ],
                0,
            );
            f.bytes("ac.csv")
        })
    };
    let reference = ac("C1 out 0 25p");
    assert_ne!(reference, ac("C1 out 0 1p"));
    assert_eq!(ac("C1 out,0 25pF"), reference);
}
