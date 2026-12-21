use super::Celox;
use celox::{BigUint, SimBackend};
use zams_cosim_runner_core::{LogicVector, Result, TypedBackend};

type Planes = (BigUint, BigUint);

fn unpack(words: &[u64]) -> BigUint {
    let digits = words
        .iter()
        .flat_map(|&word| [word as u32, (word >> 32) as u32]);
    BigUint::new(digits.collect())
}

fn pack(width: u32, (value, mask): Planes) -> Result<LogicVector> {
    let plane = |v: BigUint| {
        let mut words = v.to_u64_digits();
        // BigUint omits leading zero words. Leave any extra words intact
        // so LogicVector rejects an out-of-range value instead of truncating.
        let count = width.div_ceil(64) as usize;
        if words.len() < count {
            words.resize(count, 0);
        }
        words
    };
    LogicVector::new(width, plane(value), plane(mask))
}

impl<B: SimBackend> TypedBackend for Celox<B> {
    fn is_real(&self, pin: usize) -> bool {
        self.real[pin]
    }

    fn settle_typed(
        &mut self,
        levels: &[LogicVector],
        previous: Option<&[LogicVector]>,
    ) -> Result<()> {
        let guard = !self.internal.is_empty()
            && previous
                .is_some_and(|old| self.data_pins.iter().any(|&pin| old[pin] != levels[pin]));
        if previous.is_some() {
            for (pin, bits) in levels.iter().enumerate() {
                if bits.planes().1.iter().any(|&word| word != 0)
                    && (!self.signals[pin].is_4state || self.triggers.iter().any(|t| t.pin == pin))
                {
                    return Err(format!(
                        "X/Z on two-state or trigger input {}",
                        self.ports[pin].name
                    )
                    .into());
                }
            }
        }
        self.settle_with(guard, |sim, signal, pin| {
            let (a, b) = levels[pin].planes();
            sim.set_four_state(signal, unpack(a), unpack(b));
        })
    }

    fn output_typed(&self, pin: usize) -> Result<LogicVector> {
        pack(
            self.ports[pin].width,
            self.sim.backend_ref().get_four_state(self.signals[pin]),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use zams_cosim_runner_core::LogicBit;

    #[test]
    fn celox_planes_keep_polarity_word_order_and_high_zero_words() -> Result<()> {
        let a = [0x8000_0000_0000_0006, 1, 0];
        let b = [12, 3, 0];
        let bits = pack(130, (unpack(&a), unpack(&b)))?;
        assert!(pack(64, (unpack(&a), unpack(&b))).is_err());
        assert_eq!(bits.planes(), (&a[..], &b[..]));
        for (index, state) in [
            (0, LogicBit::Zero),
            (1, LogicBit::One),
            (2, LogicBit::X),
            (3, LogicBit::Z),
            (63, LogicBit::One),
            (64, LogicBit::X),
            (65, LogicBit::Z),
            (129, LogicBit::Zero),
        ] {
            assert_eq!(bits.bit(index), Some(state));
        }
        Ok(())
    }
}
