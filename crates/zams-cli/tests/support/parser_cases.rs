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
            )
        });
    }
}
