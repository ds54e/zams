#[path = "../support/wave_a.rs"]
mod wave_a;
use wave_a::*;

fn events(n: usize) -> String {
    (0..n)
        .map(|i| format!("{i}.0000000000000000\ta2d\tdata\t{}\n", i % 2))
        .collect()
}
fn query(b: &Bench, args: &[&str], code: i32) -> json::Json {
    let out = b.run(
        &[&["wave", "query", "--events", "log", "--json"][..], args].concat(),
        code,
    );
    json::parse(std::str::from_utf8(&out.stdout).unwrap())
}
#[test]
fn bounded_preview_uncapped_csv() {
    let b = Bench::new();
    for n in [20, 21, 4096] {
        b.put("log", &events(n));
        let r = query(&b, &["-o", "out.csv"], 0);
        assert_eq!(r["schema"].string(), "zams.result/3");
        let run = &r["runs"].array()[0];
        assert_eq!(run["analysis"].string(), "events");
        let t = &run["table"];
        assert_eq!(t["rows"].array().len(), 20);
        assert_eq!(t["total_rows"].number(), n as f64);
        assert_eq!(matches!(t["truncated"], json::Json::True), n > 20);
        assert_eq!(
            String::from_utf8(b.read("out.csv"))
                .unwrap()
                .lines()
                .count(),
            n + 1
        );
    }
}
#[test]
fn merge_filters_keep_history_before_window() {
    let b = Bench::new();
    b.put("log", &events(5));
    b.put(
        "obs",
        "#zams.observe/1\n0\tstate\t0\n1500\tstate\t1\n2000\tstate\tx\n",
    );
    let r = query(
        &b,
        &[
            "--observe",
            "obs",
            "--signal",
            "st?te",
            "--signal",
            "d*",
            "--start",
            "1p",
            "--end",
            "2p",
            "--edge",
            "rising",
        ],
        0,
    );
    let rows = r["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0].array()[1].string(), "a2d");
    assert_eq!(rows[1].array()[1].string(), "observe");
    assert_eq!(rows[1].array()[3].string(), "0");
    let r = query(&b, &["--dir", "d2a", "--signal", "nothing*"], 0);
    assert!(r["runs"].array()[0]["table"]["rows"].array().is_empty());
}
#[test]
fn malformed_inputs_bad_flags_and_failed_writes() {
    let b = Bench::new();
    let good = events(2);
    for bad in [
        good.replace('\n', "\r\n"),
        format!("\u{feff}{good}"),
        format!("{good}corrupt\n"),
        format!("{good}{}", events(1)),
    ] {
        b.put("log", &bad);
        query(&b, &["-o", "out.csv"], 3);
        assert!(!b.0.join("out.csv").exists());
    }
    b.put("log", &good);
    for bad in [
        ["--probe", "data"],
        ["--dir", "both"],
        ["--edge", "bad"],
        ["--start", "-1"],
    ] {
        query(&b, &bad, 2);
    }
    query(&b, &["--signal", "missing"], 3);
    query(&b, &["-o", "missing/out.csv"], 6);
    b.put("obs", "#zams.observe/1\n0\tstate\t?\n");
    query(&b, &["--observe", "obs"], 3);
}

#[test]
fn wide_logic_and_binary64_edges_preserve_low_bits() {
    let b = Bench::new();
    b.put("log","0.0000000000000000\ta2d_real\tin\t3ff0000000000000\n1.0000000000000000\ta2d_real\tin\t3ff0000000000001\n");
    let prefix = "1".repeat(160);
    b.put(
        "side",
        &format!("#zams.observe/1\n0\tbus\t{prefix}0\n500\tbus\t{prefix}1\n"),
    );
    let r = query(&b, &["--observe", "side", "--edge", "rising"], 0);
    let rows = r["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0].array()[2].string(), "bus");
    assert_eq!(rows[1].array()[2].string(), "in");
    assert_eq!(rows[1].array()[3].string(), "1");
    assert_eq!(rows[1].array()[4].string(), "1.0000000000000002");
}

#[test]
fn observed_real_query_preserves_fractional_changes() {
    let b = Bench::new();
    b.put("log", &events(1));
    b.put(
        "obs",
        "#zams.observe/1\n0\tlevel\trbfc0000000000000\n1000\tlevel\tr3ff0000000000001\n",
    );
    let r = query(
        &b,
        &["--observe", "obs", "--edge", "rising", "-o", "levels.csv"],
        0,
    );
    let rows = r["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].array()[3].string(), "-0.125");
    assert_eq!(rows[0].array()[4].string(), "1.0000000000000002");
    assert!(String::from_utf8(b.read("levels.csv"))
        .unwrap()
        .ends_with(",-0.125,1.0000000000000002\n"));
}

#[test]
fn issue_1021_scalar_edges_include_both_sides_of_unknown_levels() {
    let b = Bench::new();
    let mut log = String::new();
    let mut obs = String::from("#zams.observe/1\n");
    for (i, bit) in "0x1x0z1z0xz01".chars().enumerate() {
        log.push_str(&format!("{i}.0000000000000000\ta2d\tck\t{bit}\n"));
        obs.push_str(&format!("{}\tstate\t{bit}\n", i * 1000));
    }
    b.put("log", &log);
    b.put("side", &obs);
    for source in ["a2d", "observe"] {
        for (edge, expected) in [
            ("rising", &["0x", "x1", "0z", "z1", "0x", "01"][..]),
            ("falling", &["1x", "x0", "1z", "z0", "z0"]),
        ] {
            let r = query(
                &b,
                &["--observe", "side", "--dir", source, "--edge", edge],
                0,
            );
            let rows = r["runs"].array()[0]["table"]["rows"].array();
            let edges = rows
                .iter()
                .map(|row| {
                    let cells = row.array();
                    format!("{}{}", cells[3].string(), cells[4].string())
                })
                .collect::<Vec<_>>();
            assert_eq!(edges, expected, "{source} {edge}");
        }
    }
    let r = query(&b, &["--edge", "any"], 0);
    assert_eq!(r["runs"].array()[0]["table"]["rows"].array().len(), 13);
}
