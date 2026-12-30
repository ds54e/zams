//! Bounded second line for a COSIM-OSC diagnostic. Preserve the first line
//! for tools that recognize a particular scheduler or transport failure.
use std::collections::BTreeMap;

/// Drive-change limit for the in-process host, SV harnesses and VPI watcher.
pub const MAX_DELTAS: u32 = 64;

pub fn detail<'a>(
    time: impl std::fmt::Display,
    deltas: u32,
    samples: impl IntoIterator<Item = (&'a str, String)>,
) -> String {
    let mut pins = BTreeMap::new();
    let mut x_toggle = false;
    for (name, values) in samples {
        if !values.as_bytes().windows(2).any(|w| w[0] != w[1]) {
            continue;
        }
        // Only a changing four-state pin can contribute an X transition.
        x_toggle |= values
            .as_bytes()
            .windows(2)
            .any(|w| w[0].eq_ignore_ascii_case(&b'x') != w[1].eq_ignore_ascii_case(&b'x'));
        pins.insert(name, values);
        if pins.len() > 16 {
            pins.pop_last();
        }
    }
    let names = pins.keys().copied().collect::<Vec<_>>().join(",");
    let recent = pins
        .iter()
        .map(|(name, values)| format!("{name}={values}"))
        .collect::<Vec<_>>()
        .join(", ");
    format!("time={time} delta_iterations={deltas} oscillating_pins=[{names}] recent=[{recent}] x_toggle={x_toggle}")
}

#[test]
fn fixed_unknowns_do_not_toggle_and_truncation_follows_sorting() {
    let pins = [
        "z", "y", "x", "w", "v", "u", "t", "s", "r", "q", "p", "o", "n", "m", "l", "k", "j",
    ];
    let result = detail(
        1,
        64,
        pins.map(|p| (p, "0101".into()))
            .into_iter()
            .chain([("a", "xxxx".into())]),
    );
    assert!(result.contains("[j,k,l,m,n,o,p,q,r,s,t,u,v,w,x,y]"));
    assert!(result.contains("x_toggle=false"));
    for values in ["1x", "x0", "zx"] {
        assert!(detail(1, 64, [("q", values.into())]).contains("x_toggle=true"));
    }
}
