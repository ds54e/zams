//! Migration diagnostics for the pre-0.12 Zams UDN.
use super::{sv_name, Result};

pub(super) fn package(words: &[&str]) -> Result<()> {
    if words.iter().any(|word| sv_name(word) == "zams_ee_pkg") {
        return Err("COSIM-UDN-RENAMED: package zams_ee_pkg was renamed to zams_norton_pkg in zams 0.12.0. Import zams_norton_pkg::* and declare inout norton_net ports. See docs/cosim.md.".into());
    }
    Ok(())
}

// Check only the declared type of a mapped port. Other IP may use its own
// nettype with the same name, including a package-qualified type.
pub(super) fn port(top: &str, name: &str, kind: &[&str]) -> Result<()> {
    if kind.last().is_some_and(|word| sv_name(word) == "EEnet") {
        return Err(format!("COSIM-UDN-RENAMED: {top}.{name}: EEnet is not a Zams net type since 0.12.0. Declare inout norton_net {name} and import zams_norton_pkg. Zams does not implement Cadence EE_pkg::EEnet; see docs/cosim.md.").into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::{check_ports, tokens, BTreeMap, Mappings, Result};

    #[test]
    fn retired_package_takes_priority_over_port_inference() {
        for src in [
            "import zams_ee_pkg::*; module dut(inout EEnet pad); endmodule",
            "module dut(inout zams_ee_pkg::EEnet pad); endmodule",
        ] {
            let mapped = Mappings::from([("pad", ("acmi", "", 0))]);
            let err =
                check_ports(&tokens(src), "dut", &mapped, &BTreeMap::new(), false).unwrap_err();
            assert!(err.to_string().starts_with("COSIM-UDN-RENAMED: package zams_ee_pkg was renamed to zams_norton_pkg in zams 0.12.0."));
        }
    }

    #[test]
    fn mapped_legacy_ports_explain_how_to_migrate() {
        for src in [
            "module dut(input EEnet pad); endmodule",
            "module dut(inout EE_pkg::EEnet other, pad[0:1]); endmodule",
            "module dut(.pad(p)); inout EEnet p; endmodule",
        ] {
            for (mapped, udn) in [
                (Mappings::from([("pad", ("acmi", "", 0))]), BTreeMap::new()),
                (Mappings::new(), BTreeMap::from([("pad".to_owned(), 0)])),
            ] {
                let err = check_ports(&tokens(src), "dut", &mapped, &udn, true).unwrap_err();
                assert_eq!(err.to_string(), "COSIM-UDN-RENAMED: dut.pad: EEnet is not a Zams net type since 0.12.0. Declare inout norton_net pad and import zams_norton_pkg. Zams does not implement Cadence EE_pkg::EEnet; see docs/cosim.md.");
            }
        }
    }

    #[test]
    fn explicit_udn_report_checks_a_supplied_dut_but_allows_map_only() -> Result<()> {
        use crate::{cosim::ie_report, Scratch};
        use std::fs;

        let dir = Scratch::new()?;
        let map = dir.0.join("map.json");
        let sv = dir.0.join("dut.sv");
        fs::write(&map, r#"{"io_udn":[{"port":"pad","node":"out"}]}"#)?;
        fs::write(&sv, "module dut(inout EEnet pad); endmodule")?;
        let mut args = vec![
            "--ie-report".into(),
            "--connect".into(),
            map.display().to_string(),
        ];
        let mut output = Vec::new();
        ie_report::run(&args, &mut output)?;
        assert!(String::from_utf8(output)?.contains("N2E port=pad"));
        args.extend([
            "--sv".into(),
            sv.display().to_string(),
            "--top".into(),
            "dut".into(),
        ]);
        let err = ie_report::run(&args, &mut Vec::new()).unwrap_err();
        assert!(err.to_string().contains("COSIM-UDN-RENAMED: dut.pad"));
        Ok(())
    }

    #[test]
    fn unrelated_internal_net_and_trivia_are_ignored() -> Result<()> {
        let src = r#"// import zams_ee_pkg::*;
            module dut(input logic enable, inout EEnet unused);
                EE_pkg::EEnet internal;
                initial $display("zams_ee_pkg");
            endmodule"#;
        let mapped = Mappings::from([("enable", ("acmi", "", 1))]);
        check_ports(&tokens(src), "dut", &mapped, &BTreeMap::new(), false)?;
        Ok(())
    }
}
