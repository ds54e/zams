#![forbid(unsafe_code)]

use crate::session_tests::session::{AnalysisKind, Error, Session};

const DIVIDER: &str =
    "divider\n.param top=1k bottom=2k\nV1 in 0 2\nR1 in out {top}\nR2 out 0 {bottom}\n.end";

#[test]
fn op_sens_tracks_patches_and_flattened_axes_without_mutating_the_bias() -> Result<(), Error> {
    let mut s = Session::new(1)?;
    assert!(matches!(s.op_sens("out", &[]), Err(Error::Invalid(_))));
    s.source(DIVIDER, None)?;
    s.patch_param("top", 2000.)?;
    let before = s.run(AnalysisKind::Op)?;
    let names = ["R2", "top", "V1.dc"];
    let result = s.op_sens("V(OUT)", &names)?;
    assert!(result.iter().map(|(k, _)| k.as_str()).eq(names));
    for ((_, row), expected) in result.iter().zip([
        [2000., 0.00025, 0.5],
        [2000., -0.00025, -0.5],
        [2., 0.5, 1.],
    ]) {
        assert_eq!(row.len(), 3);
        for (&v, reference) in row.iter().zip(expected) {
            assert!((v / reference - 1.).abs() < 1e-12);
        }
    }
    let flat = s.op_sens("v(in,out)", &[])?;
    assert_eq!(flat.len(), 3);
    assert!((flat.iter().find(|(k, _)| k == "r1").unwrap().1[1] - 0.00025).abs() < 1e-15);
    for workers in [1, 2, 4] {
        let clone = s.clone_with_workers(workers)?;
        let other = clone.op_sens("out", &names)?;
        for ((_, a), (_, b)) in result.iter().zip(other) {
            assert!(a
                .iter()
                .copied()
                .map(f64::to_bits)
                .eq(b.into_iter().map(f64::to_bits)));
        }
    }
    assert_eq!(before, s.eval(AnalysisKind::Op, true)?);
    Ok(())
}

#[test]
fn op_sens_rejects_bad_requests_and_ambiguous_points() -> Result<(), Error> {
    let mut s = Session::new(1)?;
    s.source(DIVIDER, None)?;
    for probe in [
        "",
        "v()",
        "v(out,)",
        "v(out,out)",
        "0",
        "i(v1)",
        "v(missing)",
    ] {
        assert!(s.op_sens(probe, &[]).is_err(), "{probe}");
    }
    for params in [["top", "TOP"], ["top", ""], ["R1", "unknown"]] {
        assert!(s.op_sens("out", &params).is_err());
    }
    assert_eq!(s.op_sens("out", &["top"])?.len(), 1);
    s.source(
        &DIVIDER.replace(".end", ".step param top list 1k 2k\n.end"),
        None,
    )?;
    assert!(matches!(s.op_sens("out", &[]), Err(Error::Unsupported(_))));
    s.source("bad bias\nV1 x 0 1\nV2 x 0 2\n.end", None)?;
    assert!(matches!(s.op_sens("x", &[]), Err(Error::Solve(_))));
    Ok(())
}

#[test]
fn op_sens_accumulates_shared_bindings_and_preserves_a_zero_output_derivative() -> Result<(), Error>
{
    let mut s = Session::new(1)?;
    let shared = "shared\n.param r=1k\nV1 in 0 3\nRa in a {r}\nRb a out {r}\nRc out 0 1k\n.end";
    s.source(shared, None)?;
    let rows = s.op_sens("out", &["r", "ra", "rb"])?;
    assert_eq!(rows[0].1[1], rows[1].1[1] + rows[2].1[1]);
    assert!((rows[0].1[2] + 2. / 3.).abs() < 1e-12);
    s.source(&shared.replace("V1 in 0 3", "V1 in 0 0"), None)?;
    let row = &s.op_sens("out", &["v1.dc"])?[0].1;
    assert_eq!(row.len(), 2);
    assert!((row[1] - 1. / 3.).abs() < 1e-12);
    Ok(())
}

#[test]
fn op_sens_projects_every_use_or_rejects_the_whole_column() -> Result<(), Error> {
    let mut s = Session::new(1)?;
    // At 1k all three resistances coincide. Only two depend on r, the second
    // with slope 2. Value matching would give an ambiguous assignment.
    let shared =
        "series\n.param r=1k\nV1 in 0 3\nRa in a {r}\nRb a out { r * r / 1k }\nRc out 0 1k\n.end";
    s.source(shared, None)?;
    let row = &s.op_sens("out", &["r"])?[0].1;
    assert!((row[1] + 0.001).abs() < 1e-15);
    assert!((row[2] + 1.).abs() < 1e-12);
    for unsupported in [
        shared.replace("{ r * r / 1k }", "{abs(r)}"),
        shared
            .replace("r=1k", "r=1k other={ 2 * r }")
            .replace("1k }", "other }"),
    ] {
        s.source(&unsupported, None)?;
        assert!(matches!(
            s.op_sens("out", &["ra", "r"]),
            Err(Error::Unsupported(_))
        ));
        assert_eq!(s.op_sens("out", &["ra", "rb"])?.len(), 2);
    }
    Ok(())
}
