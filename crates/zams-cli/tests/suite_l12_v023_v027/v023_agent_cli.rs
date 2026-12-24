//! Keep the release suite available under the roadmap's short target name.
#[path = "v023_agent_cli_json.rs"]
mod release;

use release::json;
use zams_cli::json_envelope::{validate_versions, Envelope, Provenance, Status};

#[test]
fn envelope_preserves_structured_data_and_records_reproducible_inputs() {
    let mut report = Envelope {
        schema: "zams.example/1",
        status: Status::Pass,
        provenance: Provenance {
            command: "example",
            input: Some(("a\"b\n.sp", b"abc")),
            threads: 4.try_into().unwrap(),
            deterministic: true,
        },
        payload: r#"{"values":[0.125,null],"reason":"NO_FEASIBLE_POINT_FOUND"}"#,
    };
    for (status, label) in [
        (Status::Pass, "PASS"),
        (Status::Fail, "FAIL"),
        (Status::Unknown, "UNKNOWN"),
        (Status::Inconclusive, "INCONCLUSIVE"),
        (Status::Error, "ERROR"),
    ] {
        report.status = status;
        let text = report.json().unwrap();
        assert_eq!(text, report.json().unwrap());
        validate_versions(&text, report.schema).unwrap();
        let data = json::parse(&text);
        assert_eq!(data["schema_version"].string(), "zams.envelope/1");
        assert_eq!(data["schema"].string(), report.schema);
        assert_eq!(
            data["zams_version"].string(),
            zams_cli::json_envelope::PACKAGE_VERSION
        );
        assert_eq!(data["status"].string(), label);
        assert_eq!(data["units"]["voltage"].string(), "V");
        assert_eq!(data["units"]["time"].string(), "s");
        let p = &data["provenance"];
        assert_eq!(p["command"].string(), "example");
        assert_eq!(p["threads"].number(), 4.);
        assert!(matches!(p["deterministic"], json::Json::True));
        assert_eq!(p["input"]["name"].string(), "a\"b\n.sp");
        assert_eq!(
            p["input"]["sha256"].string(),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        assert_eq!(data["payload"]["values"].array()[0].number(), 0.125);
        assert!(validate_versions(&text, "zams.example/2").is_err());
        assert!(
            validate_versions(&text.replace("envelope/1", "envelope/2"), report.schema).is_err()
        );
    }
    for payload in [r#"{},"status":"PASS""#, "[]", r#"{"x":0,"x":1}"#] {
        report.payload = payload;
        assert!(report.json().is_err());
    }
}

#[test]
fn legacy_json_keeps_command_specific_statuses() {
    for (args, status) in [
        (&["why", "missing.sp", "--live", "--json"][..], "refusal"),
        (&["wave", "summary", "missing.zwf", "--json"], "ERROR"),
    ] {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(3));
        let data = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(data["schema"].string(), "zams.result/2");
        assert_eq!(data["status"].string(), "ERROR");
        assert_eq!(data["summary"]["status"].string(), status);
    }
}
