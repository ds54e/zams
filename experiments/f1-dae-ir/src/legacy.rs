//! Local control for A/B tests. Keep card order and match every instance.
use crate::{
    Assembler, Bsim4, Capacitor, DaeEvalContract, Diode, LevelOne, Mosfet, Register, Resistor,
    assembly::{Bound, Work},
};

#[derive(Default)]
pub struct LegacyMatchAssembler(Vec<Card>);

enum Card {
    R(Bound<Resistor>),
    C(Bound<Capacitor>),
    D(Bound<Diode>),
    M(Bound<Mosfet>),
    M1(Bound<LevelOne>),
    B4(Bound<Bsim4>),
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
register!(LevelOne, M1);
register!(Bsim4, B4);

impl Assembler for LegacyMatchAssembler {
    fn evaluate(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>) {
        if at.mode() == crate::EvalMode::Noise {
            self.run::<true>(at, work);
        } else {
            self.run::<false>(at, work);
        }
    }
}

impl LegacyMatchAssembler {
    fn run<const NOISE: bool>(&self, at: DaeEvalContract<'_>, work: &mut Work<'_>) {
        for card in &self.0 {
            match card {
                Card::R(r) => r.eval::<NOISE>(at, work),
                Card::C(c) => c.eval::<NOISE>(at, work),
                Card::D(d) => d.eval::<NOISE>(at, work),
                Card::M(m) => m.eval::<NOISE>(at, work),
                Card::M1(m) => m.eval::<NOISE>(at, work),
                Card::B4(m) => m.eval::<NOISE>(at, work),
            }
        }
    }
}
