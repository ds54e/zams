#[cfg(test)]
mod tests {
    use super::super::{CscPattern, HelixLu};
    use zams_lin::sparse_lu::check_triplets as check;

    #[test]
    fn triplet_solve_is_bitwise_equal_across_workers() -> crate::Result<()> {
        let n = 4096;
        let mut entries = Vec::new();
        for j in (0..n).rev() {
            entries.push((j, j, 1e20));
            if j > 0 {
                entries.push((0, j, -0.125));
            }
            entries.push((j, j, 3.));
            entries.push((j, j, -1e20));
        }
        check::<true>(n, &entries);
        let (a, values) = CscPattern::from_triplets::<true>(n, &entries);
        let solve = |workers| -> crate::Result<_> {
            let mut lu = HelixLu::analyze(&a, &values, workers)?;
            lu.factor(&values)?;
            let mut rhs: Vec<_> = (0..n).map(|i| (i + 1) as f64).collect();
            lu.solve(&mut rhs, &mut vec![0.; n]);
            Ok(rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(solve(1)?, solve(20)?);
        Ok(())
    }
}
