pub const RING: &str = "Vdd dd 0 1.8
.model mn nmos(level=1 vto=0.4 kp=100u)
.model mp pmos(level=1 vto=-0.4 kp=50u)
Mn0 out b 0 0 mn w=2u l=1u
Mp0 out b dd dd mp w=4u l=1u
C0 out 0 20f
Mn1 a out 0 0 mn w=2u l=1u
Mp1 a out dd dd mp w=4u l=1u
C1 a 0 20f
Mn2 b a 0 0 mn w=2u l=1u
Mp2 b a dd dd mp w=4u l=1u
C2 b 0 20f
Ikick 0 out PULSE(0 200u 50p 20p 20p 100p 10n)";

pub fn chain(n: usize, ladder: bool) -> String {
    use std::fmt::Write;
    let mut deck = String::from("V1 n0 0 PWL(0 0 1n 1)\n");
    for i in 1..=n {
        writeln!(deck, "R{i} n{} n{i} 20\nC{i} n{i} 0 1f", i - 1).unwrap();
        if ladder {
            writeln!(deck, "Rl{i} n{i} 0 1meg").unwrap();
        }
    }
    deck
}
