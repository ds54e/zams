use crate::{archived_deck, osdi_dir};
use std::fmt::Write;
use zams_solve::{parse_spice_str, SpiceDeck};

// Repeat the archived stage's device geometry, rail connections and load.
pub fn chain(stages: usize) -> SpiceDeck {
    let path = osdi_dir::osdi_dir().join("oracle/decks/psp103_1kmos_chain.sp");
    let src = archived_deck::read_deck(&path);
    let (body, control) = src.split_once(".control").unwrap();
    let mut expanded = body.to_owned();
    let template = |prefix: &str| {
        body.lines()
            .find_map(|line| line.strip_prefix(prefix))
            .unwrap()
    };
    let pmos = template("Nmp0 n1 n0 ");
    let nmos = template("Nmn0 n1 n0 ");
    let load = template("C0 n1 ");
    for i in 500..stages {
        let next = i + 1;
        writeln!(
            expanded,
            "Nmp{i} n{next} n{i} {pmos}\nNmn{i} n{next} n{i} {nmos}\nC{i} n{next} {load}"
        )
        .unwrap();
    }
    expanded.push_str(".control");
    expanded.push_str(control);
    parse_spice_str(&expanded, path.parent()).unwrap()
}
