use std::fmt::Write;

pub fn deck(side: usize, resistance: &str) -> String {
    let mut deck = String::from("* corner-driven mesh\nI1 0 n0 dc 0 ac 1\n");
    for i in 0..side * side {
        if i % side != 0 {
            writeln!(deck, "Rh{i} n{} n{i} {resistance}", i - 1).unwrap();
        }
        if i >= side {
            writeln!(deck, "Rv{i} n{} n{i} {resistance}", i - side).unwrap();
        }
    }
    let last = side * side - 1;
    writeln!(
        deck,
        "Rl n{last} 0 1m
Cl n{last} 0 1
.ac lin 3 100 300
.noise v(n{last}) I1 lin 3 100 300
.tf v(n{last}) I1
.end"
    )
    .unwrap();
    deck
}
