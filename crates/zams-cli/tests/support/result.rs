//! Compare every byte except the requested worker count in result/2 provenance.
pub fn serial_provenance(report: &str) -> String {
    report.replacen(r#""threads":20}"#, r#""threads":1}"#, 1)
}
