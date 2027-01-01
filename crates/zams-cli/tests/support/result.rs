//! Compare every byte except the requested worker count in result/3 provenance.
pub fn serial_provenance(report: &str) -> String {
    let mut normalized = report.to_owned();
    for key in ["threads", "thread_count"] {
        let marker = format!(r#""{key}":"#);
        if let Some((head, tail)) = normalized.split_once(&marker) {
            let start = head.len() + marker.len();
            let digits = tail.bytes().take_while(u8::is_ascii_digit).count();
            if digits != 0 {
                normalized.replace_range(start..start + digits, "1");
            }
        }
    }
    normalized
}
