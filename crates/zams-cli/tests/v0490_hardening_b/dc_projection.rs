use crate::cold_cli::Bench;
use std::fs;

fn import(body: &str) -> Bench {
    let b = Bench::new();
    b.deck(body);
    b.ok(&["case.sp", "-o", "d.raw"]);
    b.ok(&["wave", "import", "d.raw", "--out", "d.zwf"]);
    b
}

const NESTED: &str = "V1 in 0 0
V2 b 0 0
R1 in out 1k
R2 out b 1k
.dc V1 0 2 1 V2 0 4 2";

const CSV: &str = "v(v-sweep),v(v-outer),v(out)
0,0,0
1,0,0.5
2,0,1
0,2,1
1,2,1.5
2,2,2
0,4,2
1,4,2.5
2,4,3
";

#[test]
fn nested_query_and_csv_keep_both_axes_once() {
    let b = import(NESTED);
    for probes in ["v(out)", "v(out),v(v-outer),v(v-sweep)"] {
        assert_eq!(b.ok(&["wave", "query", "d.zwf", "--probe", probes]), CSV);
        assert_eq!(
            b.ok(&["wave", "export", "d.zwf", "--format", "csv", "--probe", probes]),
            CSV
        );
    }
}

#[test]
fn nested_npy_contains_both_fields_and_their_samples() {
    let b = import(NESTED);
    b.ok(&[
        "wave", "export", "d.zwf", "--format", "npy", "--probe", "v(out)", "--out", "d.npy",
    ]);
    let bytes = fs::read(b.0.join("d.npy")).unwrap();
    let end = 10 + usize::from(u16::from_le_bytes([bytes[8], bytes[9]]));
    let header = std::str::from_utf8(&bytes[10..end]).unwrap();
    assert!(header.contains("[('v(v-sweep)', '<f8'), ('v(v-outer)', '<f8'), ('v(out)', '<f8')]"));
    let expected: Vec<_> = CSV
        .lines()
        .skip(1)
        .flat_map(|line| line.split(','))
        .flat_map(|v| v.parse::<f64>().unwrap().to_le_bytes())
        .collect();
    assert_eq!(&bytes[end..], expected);
}

#[test]
fn current_outer_axis_survives_psf_and_query() {
    let b = import(
        "V1 in 0 0
I2 0 out 0
R1 in out 1k
R2 out 0 1k
.dc V1 0 2 1 I2 0 2m 1m",
    );
    let table = b.ok(&["wave", "query", "d.zwf", "--probe", "v(out)"]);
    assert!(table.starts_with("v(v-sweep),i(i-outer),v(out)\n"));
    assert!(table.contains("1,0.001,1\n"));
    let psf = b.ok(&[
        "wave", "export", "d.zwf", "--format", "psfascii", "--probe", "v(out)",
    ]);
    assert_eq!(psf.matches("\"i(i-outer)\"").count(), 10);
}

#[test]
fn single_sweep_does_not_promote_the_first_probe_to_an_axis() {
    let b = import(NESTED.strip_suffix(" V2 0 4 2").unwrap());
    assert_eq!(
        b.ok(&["wave", "query", "d.zwf", "--probe", "v(out)"]),
        "v(v-sweep),v(out)\n0,0\n1,0.5\n2,1\n"
    );
}

#[test]
fn single_sweep_with_outer_named_signal_projects_only_requested_probes() {
    let b = import(
        "V1 v-outer 0 0
R1 v-outer out 1k
R2 out 0 1k
.dc V1 0 2 1
.save v(v-outer) v(out)",
    );
    let expected = "v(v-sweep),v(out)\n0,0\n1,0.5\n2,1\n";
    assert_eq!(
        b.ok(&["wave", "query", "d.zwf", "--probe", "v(out)"]),
        expected
    );
    assert_eq!(
        b.ok(&["wave", "export", "d.zwf", "--format", "csv", "--probe", "v(out)"]),
        expected
    );
    b.ok(&[
        "wave", "export", "d.zwf", "--format", "raw", "--probe", "v(out)", "--out", "only.raw",
    ]);
    let raw = fs::read(b.0.join("only.raw")).unwrap();
    let header = String::from_utf8_lossy(&raw);
    assert!(header.contains("No. Variables: 2"));
    assert!(!header.contains("v(v-outer)"));
}
