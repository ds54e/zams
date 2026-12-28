use super::*;
use crate::cosim_config::reader::Json;
use zams_solve::pex_adjoint::RcValue::{Farads, Ohms};

const PROBE: Probe = Probe {
    p: Node(0),
    n: Node(1),
    branch: Node(2),
};

fn two_port() -> LinearizedLoop {
    let mut g = Matrix::new(3);
    for (i, sign) in [(0, 1.), (1, -1.)] {
        g.add(i, i, 1.);
        g.add(2, i, sign);
        g.add(i, 2, sign);
    }
    g.add(0, 1, 8.);
    LinearizedLoop {
        g,
        c: Matrix::new(3),
        probe: PROBE,
    }
}

fn segment<'a>(net: &'a str, id: &'a str, value: RcValue) -> Segment<'a> {
    Segment {
        net,
        id,
        layer: "M1",
        aggressor: None,
        value,
        terminals: (PROBE.p, GROUND),
        sites: [None, None],
    }
}

fn solve<'a>(segments: &'a [Segment<'a>], workers: usize) -> Result<Budget<'a>> {
    let mut full = two_port();
    for s in segments {
        match s.value {
            Ohms(r) => full.g.add(0, 0, r.recip()),
            Farads(c) => full.c.add(0, 0, c),
        }
    }
    Budget::solve("Vprobe", 1. / TAU, &two_port(), &full, segments, workers)
}

// Retain the original number tokens and field order for the hash audit.
fn fields(src: &str) -> Vec<(String, &str)> {
    let mut j = Json::new(src, "budget");
    let mut pairs = Vec::new();
    j.object(|key, j| {
        let start = j.rest();
        j.skip_value(64)?;
        let value = &start[..start.len() - j.rest().len()];
        pairs.push((key.to_owned(), value));
        Ok(())
    })
    .unwrap();
    assert!(j.rest().is_empty());
    pairs
}

#[test]
fn tian_budget_matches_two_port_and_round_trips_hashes_and_numbers() -> Result<()> {
    let c = 0.125_f64.next_up();
    let mut rows = [segment("n", "1", Farads(c)), segment("p", "1", Ohms(2.))];
    rows[0].sites[1] = Some([-0.0, c]);
    let budget = solve(&rows, 1)?;
    // Y12=8, Y21=0, Y11+Y22=2+1/R+jC at omega=1.
    let denom = Complex64::new(2.5, c);
    let gain = Complex64::new(8., 0.) / denom;
    assert!((budget.extracted_gain - gain.abs()).abs() < 1e-14);
    assert!((budget.schematic_gain - 4.).abs() < 1e-14);
    for (row, factor) in budget
        .segments
        .iter()
        .zip([Complex64::new(0.5, 0.), Complex64::new(0., -c)])
    {
        assert!((row.delta - gain * factor / denom).abs() < 1e-14);
    }
    let doc = budget.json(&sha256_bytes(b"abc"), &sha256_bytes(b""), true);
    let root = fields(&doc);
    assert_eq!(
        root.iter().map(|p| p.0.as_str()).collect::<Vec<_>>(),
        [
            "schema_version",
            "schema",
            "status",
            "schematic_sha256",
            "parasitics_sha256",
            "budget_sha256",
            "payload",
        ]
    );
    assert_eq!(root[0].1, "1");
    assert_eq!(root[1].1, r#""zams.pex_budget/1""#);
    assert_eq!(root[2].1, r#""PASS""#);
    assert_eq!(
        root[3].1,
        r#""ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad""#
    );
    assert_eq!(
        root[4].1,
        r#""e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855""#
    );
    let payload = root[6].1;
    assert_eq!(root[5].1, quote(&hex(&sha256_bytes(payload.as_bytes()))));
    let body = fields(payload);
    assert!(body.is_sorted_by(|a, b| a.0 < b.0));
    let body: BTreeMap<_, _> = body.into_iter().collect();
    assert_eq!(
        body["extracted_gain"].parse::<f64>()?.to_bits(),
        budget.extracted_gain.to_bits()
    );
    assert_eq!(body["k_log_mode"], r#""report_only""#);
    assert!((body["k_log"].parse::<f64>()? - (gain.abs() / 4.).ln()).abs() < 1e-14);
    assert!(body["nets"].starts_with(r#"[{"c_cc_f":0.0,"c_gnd_f":0.0,"impact":"#));
    assert!(body["nets"].contains(r#""net":"p","r_ohm":2.0,"rank":1,"segment_count":1"#));
    let nominal = Json::new(body["segments"], "segments").array(|j| {
        let mut v = None;
        j.object(|key, j| {
            if key == "nominal" {
                v = Some(j.number()?.parse::<f64>()?);
                Ok(())
            } else {
                j.skip_value(64)
            }
        })?;
        Ok(v.unwrap().to_bits())
    })?;
    assert_eq!(nominal, [2f64.to_bits(), c.to_bits()]);
    assert!(doc.contains(&format!("[null,[-0.0,{c}]]")));
    Ok(())
}

#[test]
fn shuffled_parallel_segments_and_equal_net_impacts_are_bit_exact() -> Result<()> {
    let mut rows = [
        segment("b", "2", Farads(0.25)),
        segment("a", "1", Farads(0.25)),
        segment("b", "1", Farads(0.25)),
        segment("a", "2", Farads(0.25)),
    ];
    let run = |rows: &[Segment], workers| -> Result<_> {
        let budget = solve(rows, workers)?;
        assert_eq!(
            budget.nets.iter().map(|p| p.0).collect::<Vec<_>>(),
            ["a", "b"]
        );
        assert_eq!(budget.nets[0].1.c_gnd_f, 0.5);
        assert_eq!(budget.nets[0].1.count, 2);
        let mut bits = vec![
            budget.extracted_gain.to_bits(),
            budget.schematic_gain.to_bits(),
        ];
        bits.extend(budget.nets.iter().map(|p| p.1.impact.to_bits()));
        for row in &budget.segments {
            bits.extend([
                row.impact.to_bits(),
                row.delta.re.to_bits(),
                row.delta.im.to_bits(),
            ]);
        }
        let order: Vec<_> = budget
            .segments
            .iter()
            .map(|r| (r.segment.net, r.segment.id))
            .collect();
        assert_eq!(order, [("a", "1"), ("a", "2"), ("b", "1"), ("b", "2")]);
        Ok((
            bits,
            budget.json(&[1; 32], &[2; 32], true),
            budget.lyrdb("TOP")?,
        ))
    };
    let serial = run(&rows, 1)?;
    rows.reverse();
    for s in &mut rows {
        s.terminals = (GROUND, PROBE.p);
    }
    assert_eq!(serial, run(&rows, 4)?);
    Ok(())
}

#[test]
fn log_ratio_handles_extremes_zeros_and_neighbors() {
    assert_eq!(log_ratio(0., 0.), None);
    assert_eq!(log_ratio(0., 1.), None);
    assert_eq!(log_ratio(1., 0.), None);
    assert_eq!(log_ratio(1., 1.), Some(0.));
    assert_eq!(log_ratio(2., 1.), Some(std::f64::consts::LN_2));
    assert_eq!(log_ratio(1., 2.), Some(-std::f64::consts::LN_2));
    assert_eq!(log_ratio(1f64.next_up(), 1.), Some(f64::EPSILON.ln_1p()));
    assert!(log_ratio(f64::MAX, f64::from_bits(1)).unwrap().is_finite());
}

#[test]
fn undefined_log_is_null_without_changing_status() -> Result<()> {
    let rows = [segment("p", "R1", Ohms(1.))];
    let mut before = two_port();
    before.g.add(0, 1, -8.);
    let mut after = two_port();
    after.g.add(0, 0, 1.);
    let report = Budget::solve("Vprobe", 0., &before, &after, &rows, 4)?;
    for (passed, status) in [(true, "PASS"), (false, "FAIL")] {
        let doc = report.json(&[1; 32], &[2; 32], passed);
        let root: BTreeMap<_, _> = fields(&doc).into_iter().collect();
        let body: BTreeMap<_, _> = fields(root["payload"]).into_iter().collect();
        assert_eq!(root["status"], quote(status));
        assert_eq!(body["k_log"], "null");
    }
    Ok(())
}

#[test]
fn nonfinite_data_and_ambiguous_names_cannot_reach_the_writers() {
    let mut rows = [
        segment("p", "C1", Farads(1.)),
        segment("p", "c1", Farads(2.)),
    ];
    assert!(solve(&rows, 1).is_err());
    rows[1].id = "C2";
    rows[1].sites = [Some([0., 1.]), Some([f64::INFINITY, 0.])];
    assert!(solve(&rows, 4).is_err());
    rows[1].sites = [None, None];
    rows[1].value = Farads(f64::NAN);
    assert!(solve(&rows, 4).is_err());
}

// Validate the emitted element-only XML subset in Rust. No layout tool or
// network access is needed for either the hierarchy or the marker grammar.
fn validate_lyrdb(xml: &str) -> Vec<&str> {
    let xml = xml
        .strip_prefix("<?xml version=\"1.0\" encoding=\"utf-8\"?>\n")
        .unwrap();
    let mut stack = Vec::new();
    let mut paths = BTreeMap::<String, Vec<&str>>::new();
    let mut rest = xml.trim();
    while !rest.is_empty() {
        let (tag, tail) = rest.strip_prefix('<').unwrap().split_once('>').unwrap();
        if let Some(close) = tag.strip_prefix('/') {
            assert_eq!(stack.pop(), Some(close));
        } else if !tag.ends_with('/') {
            stack.push(tag);
            let text = tail.split_once('<').unwrap().0.trim();
            for entity in text.split('&').skip(1) {
                assert!(["amp;", "quot;", "lt;", "gt;", "apos;"]
                    .iter()
                    .any(|e| entity.starts_with(e)));
            }
            assert!(!text.contains(['>', '"']));
            paths.entry(stack.join("/")).or_default().push(text);
        }
        rest = tail.trim_start_matches(|c| c != '<');
    }
    assert!(stack.is_empty());
    assert_eq!(paths["report-database"], [""]);
    assert_eq!(paths["report-database/categories/category/name"], ["PEX"]);
    let cell = &paths["report-database/cells/cell/name"];
    assert_eq!(cell, &paths["report-database/top-cell"]);
    let count = paths["report-database/items/item"].len();
    for (field, value) in [
        ("category", "PEX"),
        ("cell", cell[0]),
        ("multiplicity", "1"),
        ("visited", "false"),
    ] {
        assert_eq!(
            paths[&format!("report-database/items/item/{field}")],
            vec![value; count]
        );
    }
    assert_eq!(paths["report-database/items/item/values"].len(), count);
    paths
        .remove("report-database/items/item/values/value")
        .unwrap()
}

#[test]
fn markers_follow_rank_escape_xml_and_preserve_missing_sites() -> Result<()> {
    let mut rows = [
        segment("A&<>\"'µ", r"C\3", Farads(0.125)),
        segment("b", "C2", Farads(0.25)),
        segment("c", "C1", Farads(0.5)),
    ];
    rows[2].sites = [Some([-1.25, 4.]), Some([1.5, 8.])];
    rows[1].sites[1] = Some([2., 3.]);
    let budget = solve(&rows, 4)?;
    let xml = budget.lyrdb("DUT & <\"Ω\">")?;
    let values = validate_lyrdb(&xml);
    assert_eq!(values.len(), 5);
    assert!(values[0].starts_with("text: '#1 net=c "));
    assert_eq!(values[1], "edge: (-1.25,4;1.5,8)");
    assert!(values[2].starts_with("text: '#2 net=b "));
    assert_eq!(values[3], "box: (2,3;2,3)");
    assert!(values[4].starts_with(r"text: '#3 net=A&amp;&lt;&gt;&quot;\&apos;µ C_gnd=C\\3 "));
    assert!(xml.contains("<name>DUT &amp; &lt;&quot;Ω&quot;&gt;</name>"));
    assert!(budget.lyrdb("bad\u{0003}").is_err());
    Ok(())
}

#[test]
fn framed_wire_names_keep_parallel_segments_and_sites_distinct() -> Result<()> {
    // Without the net length these two SPEF identities have the same key.
    let mut rows = [
        segment("n:C_gnd:x", "y", Farads(0.125)),
        segment("n", "x:C_gnd:y", Farads(0.5)),
    ];
    rows[0].sites[0] = Some([1., 2.]);
    rows[1].sites[0] = Some([3., 4.]);
    let budget = solve(&rows, 1)?;
    let mut xml = Vec::new();
    budget.write_lyrdb("TOP", &mut xml)?;
    let text = std::str::from_utf8(&xml)?;
    let values = validate_lyrdb(text);
    assert!(values[0].starts_with("text: '#1 net=n C_gnd=x:C_gnd:y "));
    assert_eq!(values[1], "box: (3,4;3,4)");
    assert!(values[2].starts_with("text: '#2 net=n:C_gnd:x C_gnd=y "));
    assert_eq!(values[3], "box: (1,2;1,2)");
    rows.reverse();
    let reversed = solve(&rows, 4)?;
    assert_eq!(reversed.lyrdb("TOP")?, text);
    // A short write partway through a marker must reach the publisher.
    let mut short = vec![0; xml.len() - 50];
    assert!(reversed.write_lyrdb("TOP", short.as_mut_slice()).is_err());
    Ok(())
}
