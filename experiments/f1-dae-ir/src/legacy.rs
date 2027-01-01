//! Local control for A/B tests. Keep card order and match every instance.
use crate::{
    Assembler, Capacitor, DaeEvalContract, Diode, Mosfet, Register, Resistor,
    assembly::{Bound, Work},
};

#[derive(Default)]
pub struct LegacyMatchAssembler(Vec<Card>);

enum Card {
    R(Bound<Resistor>),
    C(Bound<Capacitor>),
    D(Bound<Diode>),
    M(Bound<Mosfet>),
}

macro_rules! register {
    ($model:ty, $card:ident) => {
        impl Register<$model> for LegacyMatchAssembler {
            fn register(&mut self, device: Bound<$model>) {
                self.0.push(Card::$card(device));
            }
        }
    };
}

register!(Resistor, R);
register!(Capacitor, C);
register!(Diode, D);
register!(Mosfet, M);

impl Assembler for LegacyMatchAssembler {
    fn evaluate(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>) {
        for card in &self.0 {
            match card {
                Card::R(r) => r.eval(at, work),
                Card::C(c) => c.eval(at, work),
                Card::D(d) => d.eval(at, work),
                Card::M(m) => m.eval(at, work),
            }
        }
    }
}
