use super::Celox;
use celox::{BigUint, SimBackend};
use zams_cosim_runner_core::{LogicVector, PortValue, Resolution, Result, TypedBackend};

type Planes = (BigUint, BigUint);

const NOT_FOUND: u8 = 1;
const AMBIGUOUS: u8 = 2;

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

impl<B: SimBackend> Celox<B> {
    fn is_instance_array(&self, path: &str) -> bool {
        // Index the hierarchy once, only for sessions with hierarchical probes.
        let arrays = self.instance_arrays.get_or_init(|| {
            self.sim
                .program()
                .design
                .instances()
                .filter_map(|instance| {
                    let segments = &instance.path.0;
                    let (_, index) = segments.last()?;
                    // Any nonzero sibling rules out a scalar. Celox also retains
                    // the explicit index in the display path for singleton [0].
                    if *index == 0 && !instance.display_path.last()?.ends_with(']') {
                        return None;
                    }
                    Some(
                        segments
                            .iter()
                            .map(|(name, _)| name.as_str())
                            .collect::<Vec<_>>()
                            .join("."),
                    )
                })
                .collect()
        });
        arrays.contains(path)
    }

    fn observed(&self, path: &str) -> std::result::Result<(celox::SignalRef, Resolution), u8> {
        // V4 paths carry no indices. Reject the first indexed prefix before
        // looking up the leaf, even if the array has no element zero.
        if path
            .match_indices('.')
            .any(|(i, _)| self.is_instance_array(&path[..i]))
        {
            return Err(AMBIGUOUS);
        }
        let mut names = path.split('.');
        let var = names.next_back().ok_or(NOT_FOUND)?;
        let instances = names.map(|n| (n, 0)).collect::<Vec<_>>();
        let signal = self
            .sim
            .try_child_signal(&instances, var)
            .map_err(|_| NOT_FOUND)?;
        // Contiguous unpacked arrays have no special backend layout. Use
        // the elaborated declaration for both shape and value kind.
        let program = self.sim.program();
        let addr = program
            .get_addr(&instances, &[var])
            .map_err(|_| NOT_FOUND)?;
        let info = program.design.variable_info(&addr).ok_or(NOT_FOUND)?;
        let resolution = Resolution {
            status: if !info.array_dims.is_empty()
                || !info.unpacked_ranges.is_empty()
                || signal.array_layout.is_some()
            {
                3
            } else if matches!(
                info.type_kind,
                celox::PortTypeKind::ShortReal | celox::PortTypeKind::String
            ) {
                4
            } else {
                0
            },
            kind: if info.type_kind == celox::PortTypeKind::Real {
                b'R'
            } else {
                b'L'
            },
            width: signal.width as u32,
        };
        Ok((signal, resolution))
    }
}
impl<B: SimBackend> TypedBackend for Celox<B> {
    fn set_time_fs(&mut self, time_fs: u128) -> Result<()> {
        if self.time_slots.is_empty() {
            return Ok(());
        }
        // Celox converts global precision ticks to each scope's time unit.
        let ticks = (time_fs + self.precision_fs / 2) / self.precision_fs;
        let ticks = u64::try_from(ticks).map_err(|_| "Celox simulation time overflow")?;
        for &slot in &self.time_slots {
            self.sim.set(slot, ticks);
        }
        Ok(())
    }

    fn resolve(&self, path: &str) -> Resolution {
        self.observed(path).map_or_else(
            |status| Resolution {
                status,
                kind: b'L',
                width: 0,
            },
            |(_, r)| r,
        )
    }
    fn observe(&mut self, path: &str) -> Result<PortValue> {
        let (signal, resolution) = self
            .observed(path)
            .map_err(|_| "invalid Celox observation")?;
        if resolution.status != 0 {
            return Err("invalid Celox observation".into());
        }
        let value = pack(
            resolution.width,
            self.sim.backend_ref().get_four_state(signal),
        )?;
        Ok(if resolution.kind == b'R' {
            PortValue::Real(f64::from_bits(value.planes().0[0]))
        } else {
            PortValue::Logic(value)
        })
    }
    fn snapshot_kind(&self) -> u8 {
        1
    }
    fn save_native(&mut self) -> Result<Vec<u8>> {
        let mut bytes = Vec::new();
        self.sim.save_state()?.write_to(&mut bytes)?;
        Ok(bytes)
    }
    fn restore_native(&mut self, data: &[u8]) -> Result<()> {
        let mut input = data;
        let file = celox::StateFile::read_from(&mut input)?;
        if !input.is_empty() {
            return Err("trailing native state bytes".into());
        }
        self.sim.load_state(&file)?;
        Ok(())
    }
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
                if bits.planes().1.iter().any(|&word| word != 0) && !self.signals[pin].is_4state {
                    return Err(format!("X/Z on two-state input {}", self.ports[pin].name).into());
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
