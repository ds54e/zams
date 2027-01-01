//! One connected current-driven array, described once for both solvers.
use f1_dae_ir::{
    Assembler, Bsim4, Builder, Capacitor, Circuit, Diode, GROUND, LevelOne, Register, Resistor,
};
use std::path::PathBuf;
use zams_solve::{self as z, Complex64, Mos1, MosType, Node, Source};

pub const CELLS: usize = 128;
pub const DIM: usize = 3 + 3 * CELLS;
pub const INPUT: usize = 0;
pub const VDD: usize = 1;
pub const OUT: usize = 2;
pub const H: f64 = 1.0 / (1_u64 << 31) as f64;
pub const STEPS: usize = 16;
pub const HZ: [f64; 5] = [10., 1e3, 1e5, 1e7, 1e9];
pub const SUPPLY: f64 = 0.12;
pub const P: [f64; 13] = [
    300.15, 1000., 10., 2700., 120., 250., 15000., 20e-15, 0.6e-12, 4e-12, 2e-12, 4e-13, 1.2,
];

pub trait Models:
    Assembler
    + Register<Resistor>
    + Register<Capacitor>
    + Register<Diode>
    + Register<LevelOne>
    + Register<Bsim4>
{
}
impl<A> Models for A where
    A: Assembler
        + Register<Resistor>
        + Register<Capacitor>
        + Register<Diode>
        + Register<LevelOne>
        + Register<Bsim4>
{
}

enum Part {
    R(Resistor),
    C(Capacitor),
    D(Diode),
    M(String),
    B4(usize),
}

pub struct Deck {
    pub reference: z::Circuit,
    pub drive: Source,
    parts: Vec<Part>,
}

fn library() -> PathBuf {
    std::env::var_os("ZAMS_OSDI_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(std::env::var_os("HOME").unwrap()).join("zams-work/osdi"))
        .join("osdi/bsim4_ecl.osdi")
}

impl Deck {
    pub fn new() -> z::Result<Self> {
        let path = library();
        let mut b = z::parse_spice_str(
            "F1 array\n.options gmin=0 reltol=1e-10 abstol=1e-15 vntol=1e-12",
            None,
        )?
        .builtin_builder()?;
        // SAFETY: admit only the known Berkeley adapter from the worker kit.
        // The loader checks this receipt on the sealed image before dlopen.
        const SHA: &str = "7bcbd269ec9af017b128abdbecc70da8cdbaab7a36d632fdfc02d9a0fdeff8cd";
        unsafe { b.load_osdi_library_with_sha256(&path, Some(SHA))? };
        for name in ["in", "vdd", "out"] {
            b.node(name);
        }
        let drive = Source::Pwl(vec![
            (0., 0.70e-3),
            (4. * H, 0.87e-3),
            (8. * H, 0.87e-3),
            (12. * H, 0.70e-3),
        ]);
        b.named_current(
            "iin",
            z::GROUND,
            Node(INPUT),
            drive.clone(),
            Complex64::new(1., 0.),
        )?;
        b.current(z::GROUND, Node(VDD), Source::Dc(SUPPLY));
        let r = |a, b, resistance| {
            Part::R(Resistor {
                pins: [a, b],
                resistance,
                kelvin: 0,
            })
        };
        let cap = |a, capacitance| {
            Part::C(Capacitor {
                pins: [a, GROUND],
                capacitance,
                cubic: 0.,
            })
        };
        let mut parts = vec![
            r(INPUT, GROUND, 1),
            r(VDD, GROUND, 2),
            cap(VDD, 9),
            cap(OUT, 10),
        ];
        let mut native = 0;
        for i in 0..CELLS {
            let [d, g, s] = ["d", "g", "s"].map(|pin| b.node(&format!("{pin}{i}")).0);
            let name = format!("m{i}");
            let mut model = Mos1::new(MosType::Nmos, Node(d), Node(g), Node(s), z::GROUND);
            model.w = (10. + (i % 7) as f64) * 1e-6;
            model.gmin = 0.;
            model.gamma = 0.32;
            model.kf = 1e-29;
            b.named_mos1(&name, model);
            parts.extend([
                r(d, VDD, 3),
                r(s, GROUND, 4),
                r(g, INPUT, 5),
                r(d, OUT, 6),
                cap(g, 7),
                cap(d, 8),
                Part::D(Diode {
                    pins: [d, GROUND],
                    saturation: 11,
                    ideality: 12,
                    kf: 2e-15,
                    af: 1.2,
                }),
            ]);
            parts.push(Part::M(name));
            if i % 8 == 0 {
                b.add_osdi_instance(
                    "bsim4_ecl",
                    &[
                        ("type".into(), 1.),
                        ("vth0".into(), 0.45),
                        ("k1".into(), 0.53),
                        ("k2".into(), -0.0186),
                        ("tnoimod".into(), 0.),
                        ("fnoimod".into(), 0.),
                        ("kf".into(), 1e-27),
                    ],
                    &[],
                    &[("w".into(), 2e-6), ("l".into(), 0.5e-6)],
                    &[Node(d), Node(g), Node(s), z::GROUND],
                    27.,
                )?;
                parts.push(Part::B4(native));
                native += 1;
            }
        }
        for part in &parts {
            match part {
                Part::R(r) => b.resistor(Node(r.pins[0]), Node(r.pins[1]), r.ohms(&P)),
                Part::C(c) => b.capacitor(Node(c.pins[0]), Node(c.pins[1]), P[c.capacitance]),
                Part::D(d) => b.diode_model(
                    Node(d.pins[0]),
                    Node(d.pins[1]),
                    z::DiodeModel {
                        isat: P[d.saturation],
                        vt: P[d.ideality] * 0.02585,
                        kf: d.kf,
                        af: d.af,
                        ..Default::default()
                    },
                )?,
                Part::M(_) | Part::B4(_) => {}
            }
        }
        let reference = b.build()?;
        assert_eq!(reference.initial().len(), DIM);
        assert_eq!(reference.node("in"), Some(Node(INPUT)));
        assert_eq!(reference.node("out"), Some(Node(OUT)));
        assert_eq!(reference.node("vdd"), Some(Node(VDD)));
        assert!(parts.len() >= 1000);
        Ok(Self {
            reference,
            drive,
            parts,
        })
    }

    pub fn len(&self) -> usize {
        self.parts.len()
    }

    pub fn bind<A: Models>(&self, workers: usize) -> z::Result<Circuit<A>> {
        let mut b = Builder::<A>::new(DIM, P.len(), workers);
        for (rank, part) in self.parts.iter().enumerate() {
            match part {
                Part::R(r) => b.push(*r),
                Part::C(c) => b.push(*c),
                Part::D(d) => b.push(*d),
                Part::M(name) => b.push_with_capacitance_rank(
                    LevelOne::new(self.reference.mos1_instance(name).unwrap().clone()),
                    self.parts.len() + rank,
                ),
                Part::B4(index) => b.push(Bsim4::new(self.reference.osdi_probe_arena(*index)?)),
            }
        }
        Ok(b.build())
    }
}
