use crate::{
    detmath,
    disk_io::{invalid, Decoder, Encoder},
    noise::mix,
    Result,
};

/// One instance's xoshiro256++ stream. A copy is a complete checkpoint,
/// including the unconsumed half of a polar Box-Muller pair.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VamsRng {
    state: [u64; 4],
    spare: Option<f64>,
}

impl VamsRng {
    pub fn new(base_seed: u64, instance_path_hash: u64) -> Self {
        // SplitMix64's permutation maps the four distinct counters to
        // distinct words, so even the zero seed cannot give a zero state.
        let mut seed = base_seed ^ mix(instance_path_hash);
        let state = std::array::from_fn(|_| {
            seed = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
            mix(seed)
        });
        Self { state, spare: None }
    }

    pub fn next_u64(&mut self) -> u64 {
        let s = &mut self.state;
        let result = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        result
    }

    // Map the upper 53 bits exactly to [-1, 1). The disk test below
    // excludes both the boundary and the singularity at the origin.
    fn coordinate(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1. / (1_u64 << 52) as f64) - 1.
    }

    /// Standard normal variate using the solver's deterministic logarithm
    /// and the correctly rounded IEEE 754 square root.
    pub fn gaussian(&mut self) -> f64 {
        if let Some(value) = self.spare.take() {
            return value;
        }
        loop {
            let x = self.coordinate();
            let y = self.coordinate();
            let r2 = x * x + y * y;
            if r2 > 0. && r2 < 1. {
                let scale = detmath::sqrt(-2. * detmath::log(r2) / r2);
                self.spare = Some(y * scale);
                return x * scale;
            }
        }
    }

    pub(super) fn encode(&self, w: &mut Encoder) {
        for word in self.state {
            w.word(word);
        }
        w.flag(self.spare.is_some());
        if let Some(value) = self.spare {
            w.float(value);
        }
    }

    pub(super) fn decode(r: &mut Decoder) -> Result<Self> {
        let state = [r.word()?, r.word()?, r.word()?, r.word()?];
        if state == [0; 4] {
            return Err(invalid());
        }
        let spare = r.flag()?.then(|| r.finite()).transpose()?;
        Ok(Self { state, spare })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn xoshiro256_plus_plus_and_polar_reference_bits() {
        // SplitMix64 from zero. The second candidate lies outside the disk.
        let mut rng = VamsRng::new(0, 0);
        let mut normal = rng;
        for expected in [
            0x5317_5d61_490b_23df,
            0x61da_6f3d_c380_d507,
            0x5c0f_df91_ec9a_7bfc,
            0x02ee_bf8c_3bbe_5e1a,
            0x7eca_04eb_af4a_5eea,
            0x0543_c377_57f0_8d9a,
        ] {
            assert_eq!(rng.next_u64(), expected);
        }
        for expected in [
            0xbff8_a8af_17f2_fe67,
            0xbff0_8da2_bc24_f66e,
            0xbf70_8d7c_b6a3_955d,
            0xbfda_373e_c4a7_2f01,
        ] {
            assert_eq!(normal.gaussian().to_bits(), expected);
        }
        assert_eq!(normal, rng);
    }

    #[test]
    fn checkpoint_preserves_spare_bits_and_rejects_bad_streams() -> Result<()> {
        for spare in [None, Some(-0.), Some(f64::from_bits(1))] {
            let mut rng = VamsRng::new(17, 119);
            rng.spare = spare;
            let mut w = Encoder(vec![]);
            rng.encode(&mut w);
            let restored = VamsRng::decode(&mut Decoder(&w.0))?;
            assert_eq!(restored.spare.map(f64::to_bits), spare.map(f64::to_bits));
            assert_eq!(restored.state, rng.state);
            assert!(VamsRng::decode(&mut Decoder(&w.0[..w.0.len() - 1])).is_err());
        }
        assert!(VamsRng::decode(&mut Decoder(&[0; 33])).is_err());
        let mut w = Encoder(vec![]);
        let mut invalid = VamsRng::new(17, 119);
        invalid.spare = Some(f64::NAN);
        invalid.encode(&mut w);
        assert!(VamsRng::decode(&mut Decoder(&w.0)).is_err());
        Ok(())
    }

    #[test]
    fn polar_gaussian_moments_100000() {
        const N: usize = 100_000;
        let mut rng = VamsRng::new(0x5eed, 42);
        let values: Vec<_> = (0..N).map(|_| rng.gaussian()).collect();
        assert!(values.iter().all(|x| x.is_finite()));
        let n = N as f64;
        let mean = values.iter().sum::<f64>() / n;
        let mut moments = [0.; 3];
        for x in values {
            let d = x - mean;
            let d2 = d * d;
            moments[0] += d2;
            moments[1] += d2 * d;
            moments[2] += d2 * d2;
        }
        let [variance, third, fourth] = moments.map(|m| m / n);
        let skewness = third / (variance * variance.sqrt());
        let excess = fourth / (variance * variance) - 3.;
        // Four asymptotic standard errors for each normal moment.
        assert!(mean.abs() < 4. / n.sqrt(), "mean {mean}");
        assert!(
            (variance - 1.).abs() < 4. * (2. / n).sqrt(),
            "variance {variance}"
        );
        assert!(skewness.abs() < 4. * (6. / n).sqrt(), "skewness {skewness}");
        assert!(
            excess.abs() < 4. * (24. / n).sqrt(),
            "excess kurtosis {excess}"
        );
    }
}
