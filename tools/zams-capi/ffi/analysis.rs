use super::report_call;
use crate::session_tests::invalid;

#[test]
fn report_errors_clear_outputs_and_respect_utf8_boundaries() {
    let mut out = Some(42);
    let mut error = [1; 16];
    report_call(&mut out, &mut error, || panic!("test"));
    assert!(out.is_none());
    assert_eq!(&error[..15], b"internal panic\0");
    report_call(&mut out, &mut error[..3], || Err(invalid("aé")));
    assert_eq!(&error[..2], b"a\0");
    assert_eq!(error[3], b'e');
}

#[test]
fn wrong_layout_is_rejected_before_reading_any_other_field() {
    // A foreign recording must fail at the header, before any counts or offsets.
    let mut input = std::io::Cursor::new(b"BADMAGIC\xff\xff\xff\xff");
    let Err(err) = crate::zwf::Reader::open(&mut input) else {
        panic!("accepted a foreign layout");
    };
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    assert_eq!(input.position(), crate::zwf::MAGIC.len() as u64);
}
