//! Readers of sim --json-out must agree on the wrapper version and run layout.
use crate::Result;
use zams_cli::cosim_config::reader::Json;

pub(crate) struct Summary<'a> {
    /// Preserve the original array (including full-precision values) for PVT.
    pub runs: Option<&'a str>,
    pub points: usize,
    pub assertion_failure: Option<(bool, String)>,
}

pub(crate) fn read<'a>(
    text: &'a str,
    mut measurements: impl FnMut(&mut Json<'_>) -> Result<()>,
) -> Result<Summary<'a>> {
    let mut json = Json::new(text, "sim summary");
    let mut versioned = false;
    let mut summary = Summary {
        runs: None,
        points: 1,
        assertion_failure: None,
    };
    let mut field = |key: &str, j: &mut Json<'_>| match key {
        "schema_version" => j.schema_version(&[1]).map(drop),
        "protocol_version" => Err("unexpected protocol_version in sim summary".into()),
        "measurements" => measurements(j),
        "assertion_failure" => {
            let mut violated = false;
            let mut soa = None;
            j.object(|key, j| {
                match key {
                    "resolved" => violated = j.boolean()?,
                    "soa" => {
                        let start = j.rest();
                        j.skip_value(8)?;
                        soa = Some(start[..start.len() - j.rest().len()].trim_end().to_owned());
                    }
                    _ => j.skip_value(8)?,
                }
                Ok(())
            })?;
            if violated || summary.assertion_failure.is_none() {
                summary.assertion_failure = Some((violated, soa.ok_or("missing SOA evidence")?));
            }
            Ok(())
        }
        "runs" => Err("unexpected nested runs in sim summary".into()),
        _ => j.skip_value(64),
    };
    json.object(|key, j| {
        if key == "schema" {
            if j.string()? != "zams.result/2" {
                return Err("unexpected sim schema version".into());
            }
            versioned = true;
            Ok(())
        } else if key == "runs" {
            let start = j.rest();
            // The wrapper owns the version. Check any explicit run tag too.
            summary.points = j.array(|j| j.object(&mut field))?.len();
            summary.runs = Some(start[..start.len() - j.rest().len()].trim_end());
            Ok(())
        } else {
            versioned |= key == "schema_version";
            field(key, j)
        }
    })?;
    if !versioned {
        return Err("missing sim summary schema_version (expected 1)".into());
    }
    if !json.rest().is_empty() {
        return Err("trailing data after sim summary".into());
    }
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checks_root_and_run_versions_without_interpreting_measurement_names() {
        let read = |s| read(s, |j| j.skip_value(8));
        let summary =
            read(r#"{"runs": [ {}, {"measurements":{"schema_version":99}} ], "schema_version":1}"#)
                .unwrap();
        assert_eq!(summary.points, 2);
        assert_eq!(
            summary.runs,
            Some(r#"[ {}, {"measurements":{"schema_version":99}} ]"#)
        );
        assert_eq!(read(r#"{"schema_version":1,"tstop":1}"#).unwrap().points, 1);
        for bad in [
            r#"{}"#,
            r#"{"schema_version":2}"#,
            r#"{"schema_version":"1"}"#,
            r#"{"schema_version":1.00000000000000001}"#,
            r#"{"schema_version":1,"schema_version":2}"#,
            r#"{"schema_version":1,"runs":[{"schema_version":2}]}"#,
            r#"{"schema_version":1,"runs":[],"protocol_version":3}"#,
        ] {
            assert!(
                read(bad).err().unwrap().to_string().contains("version"),
                "{bad}"
            );
        }
        assert!(read(r#"{"schema_version":1}{}"#).is_err());
    }
}
