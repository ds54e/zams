//! Reports use only fixed JSON keys, enum literals, integers and checked numbers.
//! Debug formatting of finite f64s round-trips the entire binary64 value.
use super::{Error, Result};

pub fn number(x: f64) -> Result<String> {
    if !x.is_finite() {
        return Err(Error::Solve("non-finite report value".into()));
    }
    Ok(format!("{x:?}"))
}

fn numbers(values: impl IntoIterator<Item = f64>) -> Result<String> {
    let values = values.into_iter().map(number).collect::<Result<Vec<_>>>()?;
    Ok(format!("[{}]", values.join(",")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn json_numbers_are_finite_and_lossless() {
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(numbers([1., v]).is_err());
        }
        for v in [f64::MIN, -0., 0., f64::from_bits(1), f64::EPSILON, f64::MAX] {
            assert_eq!(
                number(v).unwrap().parse::<f64>().unwrap().to_bits(),
                v.to_bits()
            );
        }
    }
}
