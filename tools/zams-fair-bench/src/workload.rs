use crate::{k7, k7::Noise, pex_mesh, pex_mesh::Tier};
use std::fmt::Write;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Workload {
    Core,
    Mesh,
    Sram,
    Buck,
    Mixer,
    Bus,
    Pex,
    PexMesh(pex_mesh::Mesh),
    Grid,
    RfBus,
    K7a(Tier),
    K7b(Tier),
    K7c(Tier, Noise),
}

use Workload::*;

pub(crate) const COMMERCIAL: [Workload; 5] = [Mesh, Sram, Buck, Mixer, Bus];
pub(crate) const ENGINES: [Workload; 3] = [Pex, Grid, RfBus];

// Keep workload keys static for the report and baseline maps.
macro_rules! tier_id {
    ($name:literal, $tier:expr) => {
        match $tier {
            Tier::Smoke => concat!($name, "_smoke"),
            Tier::Schematic => concat!($name, "_schematic"),
            Tier::Medium => concat!($name, "_medium"),
            Tier::Large => concat!($name, "_large"),
        }
    };
}

impl Workload {
    pub fn rf(self) -> bool {
        matches!(self, K7a(_) | K7b(_))
    }

    // Stable deck ID, crossing level (V), transient stop (s).
    pub fn spec(self) -> (&'static str, f64, f64) {
        match self {
            Core => ("core", 0.5, 0.),
            Mesh => ("emir_rc_mesh_1k", 0.97, 8e-9),
            Sram => ("sram_array_bank", 0.6, 8e-9),
            Buck => ("pmic_buck_switch", 1., 24e-6),
            Mixer => ("rf_mixer_twotone", 0.45, 1e-6),
            Bus => ("coupled_bus_rlc", 0.5, 6e-9),
            Pex => ("pex_rc_mesh_3d", 0.5, 2e-9),
            PexMesh(mesh) => (mesh.tier.id(), 0.5, 2e-9),
            Grid => ("power_grid_emir_mesh", 0.98, 4e-9),
            RfBus => ("rf_coupled_rlc_bus", 0.5, 3e-9),
            K7a(t) => (tier_id!("k7a", t), 0., 0.),
            K7b(t) => (tier_id!("k7b", t), 0., 0.),
            K7c(t, mode) => {
                let id = match mode {
                    Noise::Noiseless => tier_id!("k7c_noiseless", t),
                    Noise::Wiener => tier_id!("k7c_wiener", t),
                    Noise::ClockedWhite => tier_id!("k7c_clocked_white", t),
                    Noise::Clocked => tier_id!("k7c_clocked", t),
                };
                (id, 0.6, 1e-9)
            }
        }
    }

    pub fn deck_sha256(self) -> Option<&'static str> {
        Some(match self {
            Pex => "120bd3ee955b3e3b287850c535436bb5146150b5821c7ae9d8652deabe805464",
            Grid => "f4885396b7d17e3a7378469928df5c5a6b288d92da266ab628b34fc278cf603e",
            RfBus => "43481f500ef637ec8650111a3124bc1f229cb65a8d0b1ba892285eccb9af3dbc",
            _ => return None,
        })
    }

    pub fn deck(self) -> String {
        let (name, _, stop) = self.spec();
        let mut s = format!("{name}\n");
        let step = match self {
            Core => unreachable!(),
            PexMesh(mesh) => return mesh.deck(),
            K7a(t) => return k7::coupled(t),
            K7b(t) => return k7::lna(t),
            K7c(t, noise) => return k7::trannoise(t, noise),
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
            Pex => {
                // Alternate horizontal and vertical metal tracks. Stagger the
                // vias between layers, with continuous stitching at the axes.
                s += "Vin in 0 pulse(0 1 200p 60p 60p 4n 8n)\nRdrv in n0 55\nCload out 0 18f\n";
                for i in 0..576 {
                    let (x, y, z) = (i % 12, i / 12 % 12, i / 144);
                    let id = format!("n{i}");
                    let node = if i == 575 { "out" } else { &id };
                    writeln!(s, "Cg{i} {node} 0 4f").unwrap();
                    for (pos, stride, metal) in [(x, 1, z % 2 == 0), (y, 12, z % 2 == 1)] {
                        if pos > 0 {
                            let (kind, value) = if metal { ("R", "2") } else { ("C", "1f") };
                            writeln!(s, "{kind}{i}_{stride} {node} n{} {value}", i - stride)
                                .unwrap();
                        }
                    }
                    if z > 0 {
                        let via = x == 0 || y == 0 || (x + y + z) % 4 == 0;
                        let (kind, value) = if via { ("R", "0.36") } else { ("C", "0.8f") };
                        writeln!(s, "{kind}z{i} {node} n{} {value}", i - 144).unwrap();
                    }
                }
                "1p"
            }
            Grid => {
                s += "Vdd src 0 1\nRpad src p0 0.08\nRret g0 0 0.04\n";
                for i in 0..256 {
                    let (x, y) = (i % 16, i / 16);
                    let (p, g) = if i == 255 {
                        ("out".into(), "bounce".into())
                    } else {
                        (format!("p{i}"), format!("g{i}"))
                    };
                    writeln!(s, "C{i} {p} {g} 0.8p").unwrap();
                    for (pos, d) in [(x, 1), (y, 16)] {
                        if pos > 0 {
                            writeln!(s, "Rp{i}_{d} {p} p{} 0.18", i - d).unwrap();
                            writeln!(s, "Rg{i}_{d} {g} g{} 0.12", i - d).unwrap();
                        }
                    }
                    if x >= 13 && y >= 13 {
                        writeln!(s, "Ia{i} {p} {g} pulse(0 5m 400p 80p 80p 800p 5n)").unwrap();
                    }
                    if x >= 12 && y >= 12 {
                        writeln!(s, "Ib{i} {p} {g} pulse(0 6m 2n 80p 80p 1n 5n)").unwrap();
                    }
                }
                "4p"
            }
            RfBus => {
                // Ten lossy sections per line. The outer lines switch first.
                for (line, delay) in [("a", "200p"), ("b", "1n"), ("c", "240p")] {
                    writeln!(s, "V{line} d{line} 0 pulse(0 1 {delay} 60p 60p 4n 8n)").unwrap();
                    writeln!(s, "R{line} d{line} {line}0 28").unwrap();
                    for i in 1..=10 {
                        let id = format!("{line}{i}");
                        let node = if id == "b10" { "out" } else { &id };
                        writeln!(s, "R{id} {line}{} r{id} 0.35", i - 1).unwrap();
                        writeln!(s, "L{id} r{id} {node} 0.45n").unwrap();
                        writeln!(s, "C{id} {node} 0 0.18p").unwrap();
                    }
                }
                for i in 1..=10 {
                    let mid = if i == 10 {
                        "out".into()
                    } else {
                        format!("b{i}")
                    };
                    for line in ["a", "c"] {
                        writeln!(s, "Cx{line}{i} {line}{i} {mid} 0.045p").unwrap();
                        writeln!(s, "K{line}{i} L{line}{i} Lb{i} 0.14").unwrap();
                    }
                    writeln!(s, "Kac{i} La{i} Lc{i} 0.04").unwrap();
                }
                "80f"
            }
        };
        format!("{s}.tran {step} {stop:e} 0 {step}\n.end\n")
    }
}
