//! Small flat CMOS reference circuits. All timing, current and charge come
//! from the solver. The truth functions select sensitizing input vectors.
use zams_solve::{CircuitBuilder, Mos1, MosType, Node, GROUND};

#[derive(Clone, Copy)]
pub struct Cell {
    pub name: &'static str,
    pub pins: &'static [&'static str],
    pub function: &'static str,
    pub logic: fn(usize) -> bool,
}

impl Cell {
    pub fn sequential(self) -> bool {
        matches!(self.name, "DFF" | "LATCH")
    }
    pub fn output(self) -> &'static str {
        if self.sequential() {
            "q"
        } else {
            "y"
        }
    }
}

pub fn cell(name: &str) -> Option<Cell> {
    let a = &["a"][..];
    let ab = &["a", "b"][..];
    let abc = &["a", "b", "c"][..];
    type Definition = (
        &'static str,
        &'static [&'static str],
        &'static str,
        fn(usize) -> bool,
    );
    let (name, pins, function, logic): Definition = match name {
        "INV" => ("INV", a, "!a", |v| v == 0),
        "BUF" => ("BUF", a, "a", |v| v != 0),
        "NAND2" => ("NAND2", ab, "!(a & b)", |v| v != 3),
        "NOR2" => ("NOR2", ab, "!(a | b)", |v| v == 0),
        "AOI21" => ("AOI21", abc, "!((a & b) | c)", |v| v < 4 && v != 3),
        "OAI21" => ("OAI21", abc, "!((a | b) & c)", |v| v <= 4),
        "MUX2" => ("MUX2", &["a", "b", "s"], "(a & !s) | (b & s)", |v| {
            v & (1 << (v >> 2)) != 0
        }),
        "XOR2" => ("XOR2", ab, "a ^ b", |v| v == 1 || v == 2),
        "PAD" => ("PAD", &["a", "en"], "a", |v| v & 1 != 0),
        "DFF" => ("DFF", &["d", "clk"], "iq", |v| v & 1 != 0),
        "LATCH" => ("LATCH", &["d", "clk"], "iq", |v| v & 1 != 0),
        _ => return None,
    };
    Some(Cell {
        name,
        pins,
        function,
        logic,
    })
}

struct Cmos<'a> {
    b: &'a mut CircuitBuilder,
    vdd: Node,
    name: &'static str,
    temp_c: Option<f64>,
}

impl Cmos<'_> {
    fn fet(&mut self, p: bool, d: Node, g: Node, s: Node, strength: f64) {
        let kind = if p { MosType::Pmos } else { MosType::Nmos };
        let mut m = Mos1::new(kind, d, g, s, if p { self.vdd } else { GROUND });
        m.vth = 0.32;
        m.l = 0.1e-6;
        m.w = 1e-6 * strength;
        m.kp = 200e-6;
        m.cj = 0.2e-15 * strength;
        m.gmin = 1e-16;
        if self.name == "PAD" && strength == 16. {
            m.isat = 1e-26;
        }
        // Lump pad gate storage at the inputs. The separate protection
        // network below supplies the pad junction currents.
        if self.name == "PAD" {
            m.cox = 0.;
            m.cgdo = 0.;
            m.cgso = 0.;
            self.b.capacitor(g, GROUND, strength * 0.4e-15);
        }
        if let Some(t) = self.temp_c {
            m = m.at_temperature(t);
        }
        self.b.mos1(m);
    }
    fn inv(&mut self, a: Node, y: Node) {
        self.fet(false, y, a, GROUND, 1.);
        self.fet(true, y, a, self.vdd, 1.);
    }
    fn complement(&mut self, a: Node) -> Node {
        let n = self.b.private_node();
        self.inv(a, n);
        n
    }
    fn gate(&mut self, a: Node, b: Node, y: Node, nor: bool, c: Option<Node>) {
        // NAND/NOR, optionally extended with the third AOI/OAI input.
        let mid = self.b.private_node();
        let (series, parallel) = if nor {
            (self.vdd, GROUND)
        } else {
            (GROUND, self.vdd)
        };
        self.fet(nor, y, a, mid, 2.);
        self.fet(nor, mid, b, series, 2.);
        let rail = if let Some(c) = c {
            self.fet(nor, y, c, series, 1.);
            let n = self.b.private_node();
            self.fet(!nor, n, c, parallel, 2.);
            n
        } else {
            parallel
        };
        self.fet(!nor, y, a, rail, 1.);
        self.fet(!nor, y, b, rail, 1.);
    }
    fn pass(&mut self, a: Node, y: Node, en: Node, bar: Node) {
        self.fet(false, y, en, a, 1.);
        self.fet(true, y, bar, a, 1.);
    }
    fn latch(&mut self, d: Node, q: Node, en: Node, bar: Node) {
        let x = self.b.private_node();
        self.pass(d, x, en, bar);
        let xb = self.complement(x);
        self.inv(xb, q);
        self.pass(q, x, bar, en);
        self.b.capacitor(x, GROUND, 1e-15);
    }
}

pub fn stamp(b: &mut CircuitBuilder, cell: Cell) {
    stamp_at(b, cell, None)
}

pub fn stamp_at(b: &mut CircuitBuilder, cell: Cell, temp_c: Option<f64>) {
    let vdd = b.node("vdd");
    let y = b.node(cell.output());
    let mut pins: Vec<_> = cell.pins.iter().map(|p| b.node(p)).collect();
    // Contact resistance separates the pass terminals and the ideal stimulus.
    if cell.name == "XOR2" {
        for pin in &mut pins {
            let contact = b.private_node();
            b.resistor(*pin, contact, 20.);
            *pin = contact;
        }
    }
    let a = pins[0];
    let mut m = Cmos {
        b,
        vdd,
        name: cell.name,
        temp_c,
    };
    match cell.name {
        "INV" => m.inv(a, y),
        "BUF" => {
            let n = m.complement(a);
            m.inv(n, y);
        }
        "NAND2" | "NOR2" | "AOI21" | "OAI21" => m.gate(
            a,
            pins[1],
            y,
            matches!(cell.name, "NOR2" | "OAI21"),
            pins.get(2).copied(),
        ),
        "MUX2" | "XOR2" => {
            let (s, other) = if pins.len() == 3 {
                (pins[2], pins[1])
            } else {
                (pins[1], m.complement(a))
            };
            let bar = m.complement(s);
            let x = m.b.private_node();
            m.pass(a, x, bar, s);
            m.pass(other, x, s, bar);
            let n = m.complement(x);
            m.inv(n, y);
        }
        "PAD" => {
            let en = pins[1];
            let bar = m.complement(en);
            let up = m.b.private_node();
            let dn = m.b.private_node();
            m.gate(a, en, up, false, None);
            m.gate(a, bar, dn, true, None);
            // Separate diffusion contacts also limit forward clamp current.
            for (p, g) in [(true, up), (false, dn)] {
                let drain = m.b.private_node();
                m.fet(p, drain, g, if p { vdd } else { GROUND }, 16.);
                m.b.resistor(drain, y, 12.);
            }
            let clamp = m.b.private_node();
            m.b.resistor(y, clamp, 15.);
            m.b.diode(GROUND, clamp, 1e-13, 0.026);
            m.b.diode(clamp, vdd, 1e-13, 0.026);
            m.b.resistor(y, GROUND, 1e12);
        }
        "LATCH" | "DFF" => {
            let clk = pins[1];
            let bar = m.complement(clk);
            let mut d = a;
            if cell.name == "DFF" {
                d = m.b.private_node();
                m.latch(a, d, bar, clk);
            }
            m.latch(d, y, clk, bar);
        }
        _ => unreachable!(),
    }
}
