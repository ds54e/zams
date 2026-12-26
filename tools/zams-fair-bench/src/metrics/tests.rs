use super::*;

#[test]
fn empty_waveform_fails_even_before_workload_checks() {
    let empty = Wave::empty();
    for kind in [Workload::Core, Workload::Mixer] {
        let error = domain(kind, &empty, &[]).unwrap_err();
        assert_eq!(error.to_string(), "empty waveform");
    }
}

fn trace() -> Wave {
    Wave::parse(
        b"time,v(out)\n0,1\n1,9\n2,3\n4,8\n8,-4\n10,6\n",
        &Signals::new(Workload::Core),
    )
    .unwrap()
}

#[test]
fn cursor_holds_the_endpoint_and_reports_positive_infinity() {
    let wave = trace();
    let mut cursor = Cursor::new(&wave, 1).unwrap();
    assert_eq!(cursor.next_time(), 0.);
    assert_eq!(cursor.at(10.).unwrap(), 6.);
    assert_eq!(cursor.next_time(), f64::INFINITY);
    assert_eq!(cursor.at(12.).unwrap(), 6.);
    assert_eq!(cursor.next_time(), f64::INFINITY);
}

#[test]
fn cursor_interpolates_between_the_nearest_knots_after_skipping_samples() {
    let wave = trace();
    let mut cursor = Cursor::new(&wave, 1).unwrap();
    assert_eq!(cursor.at(0.25).unwrap(), 3.);
    // Skip t = 1, 2 and 4. At t = 5 the segment from 8 to -4 is 1/4 complete.
    assert_eq!(cursor.at(5.).unwrap(), 5.);
    assert_eq!(cursor.next_time(), 8.);
    assert_eq!(cursor.at(7.5).unwrap(), -2.5);
    assert_eq!(cursor.at(9.).unwrap(), 1.);
}
