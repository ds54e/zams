use std::collections::BTreeSet;

struct Kit {
    name: &'static str,
    corner: &'static str,
    n: &'static str,
    rf: &'static str,
    p: &'static str,
    rail: f64,
    bias: f64,
}

const KITS: [Kit; 2] = [
    Kit {
        name: "SG13G2",
        corner: ".lib bundle/pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib mos_tt",
        n: "sg13_lv_nmos l=130n w=1u",
        rf: "sg13_lv_nmos l=130n w=10u ng=4",
        p: "sg13_lv_pmos l=130n w=2u",
        rail: 1.2,
        bias: 0.6,
    },
    Kit {
        name: "SKY130",
        corner: ".lib sky130.lib.spice tt\n.options scale=1u",
        n: "sky130_fd_pr__nfet_01v8 l=0.15 w=1 as=0.3 ad=0.3 ps=2.6 pd=2.6",
        rf: "sky130_fd_pr__nfet_01v8 l=0.15 w=10 as=3 ad=3 ps=20.6 pd=20.6",
        p: "sky130_fd_pr__pfet_01v8 l=0.15 w=3 as=0.9 ad=0.9 ps=6.6 pd=6.6",
        rail: 1.8,
        bias: 0.9,
    },
];

struct Case {
    name: &'static str,
    mode: &'static str,
    body: String,
    analysis: String,
    grid: Vec<f64>,
}

fn inventory(kit: &Kit) -> Vec<Case> {
    let mut cases = Vec::new();
    let mut names = BTreeSet::new();
    let mut circuits = BTreeSet::new();
    let rail = kit.rail;
    for block in include_str!("foundry.sp.in").trim().split("\n\n") {
        let (title, cards) = block.split_once('\n').unwrap();
        let (mode, name) = title.strip_prefix("* ").unwrap().split_once(' ').unwrap();
        assert!(names.insert(name), "duplicate {name}");
        let cards = cards
            .replace("@N@", kit.n)
            .replace("@RF@", kit.rf)
            .replace("@P@", kit.p)
            .replace("@VDD@", &rail.to_string())
            .replace("@BIAS@", &kit.bias.to_string())
            .replace("@HIGH@", &(0.85 * rail).to_string());
        assert!(!cards.contains('@'));
        assert!(cards.lines().any(|line| line.starts_with('X')));
        let elements: Vec<_> = cards
            .lines()
            .filter(|s| !s.starts_with('*'))
            .map(|line| {
                let (element, args) = line.split_once(' ').unwrap();
                if line.starts_with('X') {
                    assert!(args.contains(kit.n) || args.contains(kit.p) || args.contains(kit.rf));
                }
                (element.as_bytes()[0], args.to_owned())
            })
            .collect();
        assert!(circuits.insert(elements), "duplicate circuit {name}");
        let mut body = format!(
            "{} {name}\n{}\n\
             .options temp=27 tnom=27 method=trap reltol=1e-6 abstol=1e-14 vntol=1e-9\n\
             Vdd dd 0 {rail}\n{cards}\n",
            kit.name, kit.corner
        );
        let (analysis, grid) = match mode {
            "dc" | "line" => {
                let (source, start, step) = if mode == "dc" {
                    body.push_str("Vin in 0 0\n");
                    ("Vin", 0., rail / 8.)
                } else {
                    ("Vdd", rail - 0.16, 0.02)
                };
                (
                    format!("dc {source} {start} {rail} {step}"),
                    (0..=8).map(|i| start + step * f64::from(i)).collect(),
                )
            }
            "noise" | "ac" => {
                writeln!(body, "Vin in 0 DC {} AC 1", kit.bias).unwrap();
                let command = if mode == "noise" {
                    "noise V(out) Vin"
                } else {
                    "ac"
                };
                (
                    format!("{command} dec 1 1meg 10g"),
                    (6..=10).map(|exp| 10_f64.powi(exp)).collect(),
                )
            }
            "tran" | "ring" => {
                if mode == "tran" {
                    writeln!(
                        body,
                        "Vin in 0 PWL(0 0 100p 0 250p {rail} 500p {rail} 650p 0)"
                    )
                    .unwrap();
                }
                let (load, step) = if mode == "ring" {
                    ("20f", "0.1p")
                } else {
                    ("10f", "0.25p")
                };
                writeln!(body, "Cload out 0 {load}").unwrap();
                (
                    format!("tran 5p 1n 0 {step}"),
                    (1..=200).map(|i| f64::from(i) * 5e-12).collect(),
                )
            }
            _ => panic!("unknown analysis {mode}"),
        };
        cases.push(Case {
            name,
            mode,
            body,
            analysis,
            grid,
        });
    }
    assert_eq!(cases.len(), 30);
    for required in ["lna", "ota", "bandgap", "ring_vco", "ldo", "comparator"] {
        assert!(names.contains(required));
    }
    cases
}

impl Case {
    fn command(&self) -> (&'static str, &'static str) {
        match self.mode {
            "dc" | "line" => ("dc", "source_value,v(out)"),
            "tran" | "ring" => ("sim", "time_s,v(out)"),
            "ac" => (
                "ac",
                "frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg",
            ),
            "noise" => ("noise", "frequency_hz,output_psd,input_psd"),
            _ => unreachable!(),
        }
    }

    fn validate(&self, rows: &[Vec<f64>], kit: &Kit) -> Result<(), &'static str> {
        check_grid(rows, &self.grid)?;
        if self.mode == "ac" {
            if !rows.iter().all(|r| r[3] > 0.) {
                return Err("nonpositive gain");
            }
            if self.name == "lna" && !rows.iter().any(|r| r[3] > 1.) {
                return Err("no RF voltage gain");
            }
            return Ok(());
        }
        if self.mode == "noise" {
            return rows
                .iter()
                .all(|r| r[1] > 0. && r[2] > 0.)
                .then_some(())
                .ok_or("nonpositive PSD");
        }
        let (lo, hi) = rows
            .iter()
            .map(|r| r[1])
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                (lo.min(v), hi.max(v))
            });
        if self.mode == "line" {
            if !(lo > 0.5 && hi < 1.5 && hi - lo < 0.05) {
                return Err("poor line regulation");
            }
        } else if hi - lo <= 0.05 {
            return Err("insufficient output swing");
        }
        if self.name == "comparator" && !(lo < 0.1 * kit.rail && hi > 0.9 * kit.rail) {
            return Err("incomplete comparator transition");
        }
        if self.mode == "ring" {
            let rises = rows
                .windows(2)
                .filter(|w| w[0][0] > 100e-12 && w[0][1] < kit.bias && w[1][1] >= kit.bias)
                .count();
            if rises < 2 {
                return Err("ring did not sustain oscillation");
            }
        }
        Ok(())
    }
}

fn check_grid(rows: &[Vec<f64>], grid: &[f64]) -> Result<(), &'static str> {
    if rows.len() != grid.len() {
        return Err("incomplete analysis");
    }
    for (row, &axis) in rows.iter().zip(grid) {
        if row.is_empty()
            || !row.iter().all(|v| v.is_finite())
            || (row[0] - axis).abs() > 1e-10 * axis.abs()
        {
            return Err("non-finite result or wrong grid");
        }
    }
    Ok(())
}
