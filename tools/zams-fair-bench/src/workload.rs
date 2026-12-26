use std::fmt::Write;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Workload {
    Core,
    Mesh,
    Sram,
    Buck,
    Mixer,
    Bus,
}

use Workload::*;

pub(crate) const COMMERCIAL: [Workload; 5] = [Mesh, Sram, Buck, Mixer, Bus];

impl Workload {
    // Stable deck ID, crossing level (V), transient stop (s).
    pub fn spec(self) -> (&'static str, f64, f64) {
        match self {
            Core => ("core", 0.5, 0.),
            Mesh => ("emir_rc_mesh_1k", 0.97, 8e-9),
            Sram => ("sram_array_bank", 0.6, 8e-9),
            Buck => ("pmic_buck_switch", 1., 24e-6),
            Mixer => ("rf_mixer_twotone", 0.45, 1e-6),
            Bus => ("coupled_bus_rlc", 0.5, 6e-9),
        }
    }

    pub fn deck(self) -> String {
        let (name, _, stop) = self.spec();
        let mut s = format!("{name}\n");
        let step = match self {
            Core => unreachable!(),
            Mesh => {
                s.push_str("Vdd src 0 1\nRfeed src n0 0.1\n");
                for i in 0..1024 {
                    let id = format!("n{i}");
                    let node = if i == 1023 { "out" } else { &id };
                    writeln!(s, "C{i} {node} 0 0.2p").unwrap();
                    for d in [1, 32] {
                        if (d == 1 && i % 32 != 0) || (d == 32 && i >= 32) {
                            writeln!(s, "R{i}_{d} {node} n{} 0.25", i - d).unwrap();
                        }
                    }
                    if i % 16 == 15 {
                        writeln!(s, "I{i} {node} 0 pulse(0 1m 1n 100p 100p 3n 10n)").unwrap();
                    }
                }
                "50p"
            }
            Sram => {
                s += include_str!("../circuits/sram_drive.inc");
                for i in 0..16 {
                    let id = format!("q{i}");
                    let q = if i == 0 { "out" } else { &id };
                    let gate = if i == 0 { "sel" } else { "wl" };
                    let b = format!("b{i}");
                    for (x, y, bit) in [(q, b.as_str(), "bl"), (&b, q, "bb")] {
                        writeln!(s, "Mn{x} {x} {y} 0 0 n w=2u l=1u").unwrap();
                        writeln!(s, "Mp{x} {x} {y} dd dd p w=1u l=1u").unwrap();
                        writeln!(s, "Ma{x} {x} {gate} {bit} 0 n w=4u l=1u").unwrap();
                        writeln!(s, "C{x} {x} 0 10f").unwrap();
                    }
                }
                "20p"
            }
            Buck => {
                s += include_str!("../circuits/buck.inc");
                "10n"
            }
            Mixer => {
                s += include_str!("../circuits/mixer.inc");
                "1n"
            }
            Bus => {
                for (line, delay, end) in
                    [("a", "500p", "a"), ("b", "2n", "out"), ("c", "500p", "c")]
                {
                    writeln!(s, "V{line} d{line} 0 pulse(0 1 {delay} 100p 100p 8n 12n)").unwrap();
                    writeln!(s, "R{line} d{line} l{line} 40").unwrap();
                    writeln!(s, "L{line} l{line} {end} 2n").unwrap();
                    writeln!(s, "C{line} {end} 0 2p").unwrap();
                }
                s.push_str("Cab a out 0.5p\nCbc out c 0.5p\n");
                "5p"
            }
        };
        format!("{s}.tran {step} {stop:e} 0 {step}\n.end\n")
    }
}
