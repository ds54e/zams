//! In-process coverage of readers private to the zams binary.
use super::*;
#[path = "mutations.rs"]
mod mutations;
use mutations::{reject, Rng};

impl Rng {
    fn bad_expression(&mut self, i: usize) -> String {
        let x = self.index(1_000_000);
        match i % 10 {
            0 => format!(
                "{}1{}",
                "(".repeat(129 + x % 1024),
                ")".repeat(129 + x % 1024)
            ),
            1 => format!("1e+999{x}"),
            2 => format!("1e-999{x} +"),
            3 => format!("sqrt({x}+1"),
            4 => format!("{{{x}*µΩ}}"),
            5 => format!("{}1", "-".repeat(129 + x % 400)),
            6 => format!("min({x},)"),
            7 => format!("{x}e-"),
            _ => format!("{}]", self.perturb("abs(1k-2.4e-6)*3")),
        }
    }
}

fn deck(path: &Path) -> super::Result<()> {
    let cards = cards::Cards::load(path)?;
    front::Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new())?;
    Ok(())
}

#[test]
fn spice_and_expressions() {
    let dir = Scratch::new().unwrap();
    let path = dir.0.join("case.sp");
    let mut rng = Rng(0x2501);
    for i in 0..5000 {
        let expr = rng.bad_expression(i);
        reject(i, &expr, || expr::Expr::parse(&expr));
        let card = match i % 7 {
            0 => format!("R{i} a 0 {{{expr}}}"),
            1 => format!(".param x={{{expr}}}\nR1 a 0 {{x}}"),
            2 => format!("V{i} a 0 PWL(0 1 1n {}", rng.index(1000)),
            3 => format!("\n\nR{i} a\n\n"),
            4 => format!("B{i} a 0 v={{{expr}}}"),
            _ => format!("{}\nRbad a", rng.perturb("R1 a 0 1k")),
        };
        let s = format!("fixture\n{card}\n.end\n");
        fs::write(&path, &s).unwrap();
        reject(i, &s, || deck(&path));
    }
}

#[test]
fn spectre_cards() {
    let dir = Scratch::new().unwrap();
    let path = dir.0.join("case.scs");
    let mut rng = Rng(0x2502);
    for i in 0..3000 {
        let card = match i % 4 {
            0 => format!("R{i} (a 0) resistor r=({})", rng.bad_expression(i / 4)),
            1 => format!("V{i} (a 0 vsource dc={i}"),
            2 => format!("parameters n={i}\nR1 (a 0) resistor r="),
            _ => format!("{}\nRbad (", rng.perturb("V1 (a 0) vsource type=dc dc=1")),
        };
        let s = format!("simulator lang=spectre\n{card}\n");
        fs::write(&path, &s).unwrap();
        reject(i, &s, || deck(&path));
    }
}

#[test]
fn spef_and_dspf() {
    let dir = Scratch::new().unwrap();
    let mut rng = Rng(0x2503);
    for i in 0..2000 {
        let value = match i % 8 {
            0 | 1 => format!("1e999{i}"),
            2 | 3 => format!("-{i}"),
            4 | 5 => String::new(),
            _ => format!("{}?", rng.perturb("2.7e-6")),
        };
        let (file, s) = if i % 2 == 0 {
            (
                "case.spef",
                format!(
                    "*SPEF \"IEEE 1481-1998\"\n*R_UNIT 1 OHM\n*D_NET out 0\n\
                     *RES\n{i} out node{i} {value}\n*END\n"
                ),
            )
        } else {
            (
                "case.dspf",
                format!("*|DSPF 1.0\n.SUBCKT mesh out 0\nR{i} out 0 {value}\n.ENDS\n"),
            )
        };
        let path = dir.0.join(file);
        fs::write(&path, &s).unwrap();
        reject(i, &s, || rc::Network::load(&path));
    }
}

#[test]
fn touchstone_networks() {
    let dir = Scratch::new().unwrap();
    let mut rng = Rng(0x2504);
    for i in 0..2000 {
        let n = [1, 2, 4][i % 3];
        let path = dir.0.join(format!("net.s{n}p"));
        let count = 2 * n * n;
        let fields = match i % 4 {
            0 => " 0".repeat(rng.index(count)),
            1 => format!("{} 1e999{i}", " 0".repeat(count - 1)),
            2 => format!("{} {}?", " 0".repeat(rng.index(count)), rng.perturb(".123")),
            _ => format!("{}\n[Number of Ports] {i}", " 0".repeat(count)),
        };
        let s = format!("# Hz S RI R 50\n{i}{fields}\n");
        fs::write(&path, &s).unwrap();
        reject(i, &s, || {
            touchstone::Cache::default().bind(
                touchstone::Instance {
                    clip: false,
                    name: "y1".into(),
                    pins: vec!["p".into(); 2 * n],
                    file: path.clone(),
                    multiplier: 1.,
                    origin: zams_solve::SourceLine {
                        file: path.clone().into(),
                        line: 1,
                    },
                },
                &mut BTreeSet::new(),
                None,
                false,
            )
        });
    }
}

#[test]
fn m35_1_structural_reset_netlists() {
    use std::fmt::Write;
    use zams_solve::{linear::Backend, parse_netlist};

    let mut rng = Rng(0x35_01_dc);
    let decks: Vec<_> = (0..10_000)
        .map(|_| {
            let mut deck = format!("I0 0 bus {}u\n", 1 + rng.index(999));
            for leg in 0..2 + rng.index(6) {
                let r = 1 + rng.index(10_000);
                let load = 1 + rng.index(10_000);
                writeln!(deck, "Ra{leg} bus n{leg} {r}\nRb{leg} n{leg} 0 {load}").unwrap();
                if rng.index(2) == 1 {
                    writeln!(deck, "I{} n{leg} 0 {}n", leg + 1, rng.index(1000)).unwrap();
                }
            }
            deck
        })
        .collect();
    // Distribute independent cold solves across the requested pool. Keep
    // case order stable so each voltage is compared to the same 1T baseline.
    let solve = |workers: usize| {
        std::thread::scope(|scope| {
            let jobs: Vec<_> = decks
                .chunks(decks.len().div_ceil(workers))
                .map(|chunk| {
                    scope.spawn(move || {
                        let backend = Backend::Schur {
                            border: vec![0],
                            num_workers: workers,
                        };
                        chunk
                            .iter()
                            .map(|text| {
                                let c = parse_netlist(text).unwrap();
                                let x = c.dc(0., &backend).unwrap();
                                assert!(x.len() >= 3 && x.iter().all(|v| v.is_finite()), "{text}");
                                x.into_iter().map(f64::to_bits).collect::<Vec<_>>()
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            jobs.into_iter()
                .flat_map(|job| job.join().unwrap())
                .collect::<Vec<_>>()
        })
    };
    let baseline = solve(1);
    for workers in 2..=20 {
        let actual = solve(workers);
        assert_eq!(actual.len(), decks.len());
        for (i, (a, b)) in baseline.iter().zip(actual).enumerate() {
            assert_eq!(a, &b, "case {i} at {workers}T\n{}", decks[i]);
        }
    }
}

#[test]
fn m35_1_structural_reset_readers() {
    const NETWORK: &str = "[Version] 2.0\n# MHz Y RI\n[Number of Ports] 2\n\
        [Number of Frequencies] 2\n[Two-Port Data Order] 12_21\n\
        [Reference] 37.5 83\n[Network Data]\n\
        0 .013 .005 -.023 .007 .049 -.02 .05 .027 2 .03 0\n\
        .017 .2 -.005 -.007 .031 .042\n[End]";
    const LIMITS: &str = "[M1]\navg=\"1 mA/um\"\nrms=\"2 A/m\"\n[M2]\npeak=\"3 A/um\"";
    let mut rng = Rng(0x35_01_ee);
    let spec = |s: &str, ibis| characterize::Spec::parse(s, Path::new("spec.toml"), ibis);
    let seeds = [
        include_str!("../../examples/cell.toml"),
        include_str!("../../examples/pad.toml"),
    ];
    touchstone::check_network(NETWORK, 2).unwrap();
    assert_eq!(emir::parse_limits(LIMITS).unwrap().len(), 2);
    for (i, seed) in seeds.iter().enumerate() {
        spec(seed, i == 1).unwrap();
    }
    for i in 0..10_000 {
        let _ = touchstone::check_network(&rng.perturb(NETWORK), 2);
        let _ = emir::parse_limits(&rng.perturb(LIMITS));
        let _ = spec(&rng.perturb(seeds[i % 2]), i % 2 == 1);
    }
}
