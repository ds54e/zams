//! Synthetic RF and transient-noise decks. All tiers use the same metal stack.
use crate::{pex_mesh::Tier, workload::Workload};
use std::fmt::Write;

#[cfg(test)]
mod tests;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Noise {
    Noiseless,
    Wiener,
    ClockedWhite,
    Clocked,
}

impl Noise {
    /// Arguments appended to a transient command for this deck.
    pub fn args(self) -> &'static [&'static str] {
        match self {
            Self::Noiseless => &[],
            Self::Wiener => &["--noise-seed", "44"],
            Self::ClockedWhite => &["--noise-seed", "44", "--noise-fmax", "5e10"],
            Self::Clocked => &[
                "--noise-seed",
                "44",
                "--noise-fmax",
                "5e10",
                "--noise-flicker",
            ],
        }
    }
}

// One pair of tracks on each of three metal layers. Stitch the endpoints
// and stagger interior vias. Unstitched sites couple through the dielectric.
// The small width difference between tracks excites mode conversion.
fn stack(s: &mut String, bundle: usize, sections: usize) {
    // Number along the track so inter-layer links stay local in the sparse system.
    for x in 0..=sections {
        for z in 0..3 {
            let at = format!("{bundle}_{z}_{x}");
            writeln!(s, "Cx{at} a{at} b{at} 0.08f").unwrap();
            for (rail, r) in [('a', 200), ('b', 210)] {
                let node = format!("{rail}{at}");
                writeln!(s, "Cg{node} {node} 0 0.25f").unwrap();
                if x > 0 {
                    writeln!(s, "Rm{node} {node} {rail}{bundle}_{z}_{} {r}m", x - 1).unwrap();
                }
                if z > 0 {
                    let via = x == 0 || x == sections || x % 4 == 2 * (z - 1);
                    let (device, value) = if via { ("Rv", "70m") } else { ("Cz", "0.1f") };
                    writeln!(
                        s,
                        "{device}{node} {node} {rail}{bundle}_{}_{x} {value}",
                        z - 1
                    )
                    .unwrap();
                }
            }
        }
    }
}

fn sections(tier: Tier) -> usize {
    match tier {
        Tier::Smoke => 4,
        Tier::Schematic => 16,
        Tier::Medium => 128,
        Tier::Large => 1024,
    }
}

// DEC takes points per decade. This card alone gives 200 points, including
// the start. The adapter fixes the endpoints at exactly 10 MHz and 20 GHz.
const SWEEP: &str = ".sp dec 60 10meg 21g";
pub(crate) const POINTS: usize = 200;
pub(crate) const START_HZ: f64 = 10e6;
pub(crate) const STOP_HZ: f64 = 20e9;

/// K7a. Ports 1/2 launch the pair and ports 3/4 receive it.
pub fn coupled(tier: Tier) -> String {
    let n = sections(tier);
    let mut s = format!("{}\n", Workload::K7a(tier).spec().0);
    s += "P1 a0_0_0 0 port=1 z0=50\nP2 b0_0_0 0 port=2 z0=50\n";
    writeln!(s, "P3 a0_2_{n} 0 port=3 z0=50\nP4 b0_2_{n} 0 port=4 z0=50").unwrap();
    stack(&mut s, 0, n);
    writeln!(s, "{SWEEP} 0 mode=mm\n.end").unwrap();
    s
}

/// K7b. The far end of each trace connects to the biased MOS1 cascode.
pub fn lna(tier: Tier) -> String {
    let n = sections(tier);
    let mut s = format!("{}\n", Workload::K7b(tier).spec().0);
    s += "P1 a0_0_0 0 port=1 z0=50\nP2 b0_0_0 0 port=2 z0=50\n";
    stack(&mut s, 0, n);
    // DC blocks keep the port terminations out of the cascode bias network.
    writeln!(s, "Cin a0_2_{n} gate 100p\nCout drain b0_2_{n} 100p").unwrap();
    s += "Vdd dd 0 1.8
Vbias bias 0 0.62
Vcas cas 0 1.12
Vload load 0 1.15
Rbias bias gate 10k
M1 mid gate 0 0 nch w=160u l=0.5u
M2 drain cas mid 0 nch w=160u l=0.5u
Mp drain load dd dd pch w=60u l=0.5u
Rload dd drain 130
Cgs gate 0 100f
Cgd gate mid 12f
Cd drain 0 40f
.model nch nmos (level=1 vto=0.4 kp=350u lambda=0.04 kf=1e-25 af=1)
.model pch pmos (level=1 vto=-0.4 kp=140u lambda=0.04 kf=1e-25 af=1)
";
    // Zams uses the positional SPICE noise selector.
    writeln!(s, "{SWEEP} 1\n.end").unwrap();
    s
}

/// K7c. Use [Noise::args] with this deck to select the noise process.
pub fn trannoise(tier: Tier, noise: Noise) -> String {
    let side = tier.side();
    let mut s = format!("{}\n", Workload::K7c(tier, noise).spec().0);
    s += "Vdd dd 0 1.2
Va ia 0 pulse(0 1.2 100p 60p 60p 2n 4n)
Vb ib 0 pulse(0 1.2 150p 60p 60p 2n 4n)
";
    // Both clocked runs use the same white draws. Only Clocked enables MOS1 1/f.
    let kf = if noise == Noise::Clocked {
        "1e-25"
    } else {
        "0"
    };
    writeln!(
        s,
        ".model nch nmos (level=1 vto=0.4 kp=200u lambda=0.02 kf={kf} af=1)"
    )
    .unwrap();
    writeln!(
        s,
        ".model pch pmos (level=1 vto=-0.4 kp=100u lambda=0.02 kf={kf} af=1)"
    )
    .unwrap();
    for i in 0..side / 2 {
        let supply = if i == 0 {
            "dd".into()
        } else {
            format!("v{}", i - 1)
        };
        writeln!(s, "Rs{i} {supply} v{i} 20m\nCs{i} v{i} 0 1p").unwrap();
        for rail in ['a', 'b'] {
            let id = format!("{rail}{i}");
            writeln!(s, "Mp{id} {id}_0_0 i{rail} v{i} v{i} pch w=100u l=0.5u").unwrap();
            writeln!(s, "Mn{id} {id}_0_0 i{rail} 0 0 nch w=50u l=0.5u").unwrap();
            writeln!(s, "Cl{id} {id}_2_{side} 0 0.5p").unwrap();
        }
        stack(&mut s, i, side);
    }
    writeln!(s, "Rtap a{}_2_{side} out 10\nCtap out 0 0.2p", side / 2 - 1).unwrap();
    s += ".tran 10p 1n 0 10p\n.end\n";
    s
}

// Mirror the rectangular CSV contract. Every column participates in parity.
pub(crate) fn rf_columns(workload: Workload) -> Vec<String> {
    let ports = if matches!(workload, Workload::K7a(_)) {
        4
    } else {
        2
    };
    let mut names = vec!["frequency_hz".to_owned()];
    let mut complex = |label: String| {
        names.extend([format!("{label}_re"), format!("{label}_im")]);
    };
    for i in 1..=ports {
        for j in 1..=ports {
            complex(format!("s{i}{j}"));
        }
    }
    if ports == 4 {
        let pairs = [('d', 1), ('d', 2), ('c', 1), ('c', 2)];
        for (out, i) in pairs {
            for (input, j) in pairs {
                complex(format!("s{out}{input}{i}{j}"));
            }
        }
    } else {
        names.extend(
            [
                "nf_db",
                "nfmin_db",
                "rn_ohm",
                "gamma_opt_re",
                "gamma_opt_im",
                "k",
                "delta_mag",
                "mu",
                "mu_prime",
            ]
            .map(str::to_owned),
        );
    }
    names
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Gain {
    pub midband: f64,
    pub peak: f64,
    pub peak_hz: f64,
}

pub(crate) fn check_rf(workload: Workload, wave: &crate::Wave) -> crate::Result<Option<Gain>> {
    if wave.rows().len() != POINTS {
        return Err(format!("expected {POINTS} SP frequencies").into());
    }
    let mut gain = Gain::default();
    for (i, row) in wave.rows().enumerate() {
        let expected = START_HZ * (STOP_HZ / START_HZ).powf(i as f64 / (POINTS - 1) as f64);
        if (row[0] / expected - 1.).abs() > 1e-12 {
            return Err(format!("wrong log frequency at SP point {i}").into());
        }
        if matches!(workload, Workload::K7a(_)) {
            // Differential through response from pairs (1,2) to (3,4).
            const SDD21: usize = 41;
            const S41: usize = 25;
            for part in 0..2 {
                let s = |out: usize, input: usize| row[1 + 8 * (out - 1) + 2 * (input - 1) + part];
                let dd21 = ((s(3, 1) - s(3, 2)) - (s(4, 1) - s(4, 2))) * 0.5;
                if (dd21 - row[SDD21 + part]).abs() > 1e-12 {
                    return Err("inconsistent Sdd21".into());
                }
            }
            let magnitude = |column: usize| row[column].hypot(row[column + 1]);
            if magnitude(SDD21) == 0. || magnitude(S41) == 0. {
                return Err("missing differential transmission or coupling".into());
            }
        } else {
            // The 100 pF DC blocks attenuate the low end. Use the upper
            // center sample of the log grid and find the peak over all rows.
            let s21 = row[5].hypot(row[6]);
            if !s21.is_finite() {
                return Err("non-finite LNA forward gain".into());
            }
            if i == POINTS / 2 {
                gain.midband = s21;
            }
            if s21 > gain.peak {
                gain.peak = s21;
                gain.peak_hz = row[0];
            }
            let [nf, nfmin, rn, re, im] = row[9..14] else {
                unreachable!()
            };
            if nfmin < 0. || nfmin > nf || rn <= 0. || re.hypot(im) > 1. {
                return Err(format!("invalid noise parameters at {} Hz", row[0]).into());
            }
        }
    }
    if matches!(workload, Workload::K7b(_)) {
        if gain.peak <= 1. || gain.midband <= 1. {
            return Err(format!(
                "expected LNA |S21| > 1 at mid-band and peak, got {} and {}",
                gain.midband, gain.peak
            )
            .into());
        }
        return Ok(Some(gain));
    }
    Ok(None)
}
