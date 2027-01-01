//! Exercise the CLI, actual Icarus exchanges and the portable CKP5 framing.

use crate::wave_a::{json, Bench};
use std::{fs, io::Cursor, ops::Range, process::Output};
use zams_cli::{
    pdk_install::{hex, sha256_bytes},
    zwf,
};

fn digest(bytes: &[u8]) -> String {
    hex(&sha256_bytes(bytes))
}

fn pins(fields: &str) -> String {
    format!(r#"{{"schema_version":3,"structure":{{"ports":{{{fields}}}}}}}"#)
}

#[test]
fn report_bytes_and_order_match_v0410_for_both_formats() {
    let b = Bench::new();
    let cards = r#"{"views":{"top.z":"rtl","top.A":"osdi"},"ie_cards":{"top.z":{"rhi":65},"*":{"rz":"inf","low_ratio":0.2,"high_ratio":0.8,"vsup":1.2,"tr_ps":2}}}"#;
    let mut groups = [
        r#""a2d_real":[{"port":"adc","node":"m","delta_rel":0.1,"levels":[-0.2,0.5],"direction":"rise"}]"#,
        r#""d2a":[{"port":"q","nodes":["z","a"]}]"#,
        r#""d2a_real":[{"port":"dac","node":"m","r_ohm":20,"dc_v":1}]"#,
    ];
    // Hashes of the complete stdout at 405dff43, including the final LF.
    for (format, config_hash, map_hash) in [
        (
            "table",
            "acf3187da2af6017ccd4cab25a97fa202a259f19fd19699c18fe87665b229513",
            "a1b83aff481e9703750f8b251added1bb36e492a8bccf4e7e2e831b35d2636a1",
        ),
        (
            "json",
            "aecd1648c1830af3a1df24e6018c07877acfe597b8d878a5e7faa15c7760ebab",
            "34e9a3ee9b5fba557adb5484d72d270b74e23ff971243c92de92e4a477e5db24",
        ),
    ] {
        let report = |source: &[&str]| {
            b.run(
                &[
                    &["cosim", "--ie-report"][..],
                    source,
                    if format == "json" {
                        &["--json"]
                    } else {
                        &["--format", "table"]
                    },
                ]
                .concat(),
                0,
            )
            .stdout
        };
        b.put("views.json", cards);
        let config = report(&["views.json"]);
        assert_eq!(digest(&crate::wave_a::ie_bytes(&config)), config_hash);
        b.put(
            "views.json",
            &cards.replace(
                r#""top.z":"rtl","top.A":"osdi""#,
                r#""top.A":"osdi","top.z":"rtl""#,
            ),
        );
        assert_eq!(report(&["views.json"]), config);
        b.put("pins.json", &pins(&groups.join(",")));
        let map = report(&["--connect", "pins.json"]);
        assert_eq!(digest(&crate::wave_a::ie_bytes(&map)), map_hash);
        groups.reverse();
        b.put("pins.json", &pins(&groups.join(",")));
        assert_eq!(report(&["--connect", "pins.json"]), map);
        if format == "json" {
            let config = json::parse(std::str::from_utf8(&config).unwrap());
            let rows = config["summary"]["instances"].array();
            assert_eq!(
                rows.iter()
                    .map(|r| r["instance"].string())
                    .collect::<Vec<_>>(),
                ["*", "top.A", "top.z"]
            );
            assert_eq!(rows[2]["rz"].string(), "inf");
            let map = json::parse(std::str::from_utf8(&map).unwrap());
            let rows = map["summary"]["boundaries"].array();
            assert_eq!(
                rows.iter().map(|r| r["port"].string()).collect::<Vec<_>>(),
                ["q[0]", "q[1]", "dac", "adc"]
            );
        }
    }
}

#[test]
fn invalid_cards_and_crossings_fail_before_writing_a_header() {
    let b = Bench::new();
    let reject = |args: &[&str]| {
        for format in ["table", "json"] {
            let out = b.run(
                &[
                    &["cosim", "--ie-report"][..],
                    args,
                    if format == "json" {
                        &["--json"]
                    } else {
                        &["--format", "table"]
                    },
                ]
                .concat(),
                3,
            );
            assert_eq!(out.stdout.is_empty(), format == "table", "{out:?}");
        }
    };
    for bad in [
        "",
        r#"{"ie_cards":{"":{}}}"#,
        r#"{"ie_cards":{"q":{},"\u0071":{}}}"#,
        r#"{"ie_cards":{"*":{"rhi":1e309}}}"#,
        r#"{"ie_cards":{"*":{"rz":"NaN"}}}"#,
        r#"{"ie_cards":{"q":{"rlo":1e-320}}}"#,
        r#"{"ie_cards":{"q":{"r_off":0}}}"#,
        r#"{"ie_cards":{"q":{"high_ratio":1e309}}}"#,
        r#"{"ie_cards":{"*":{"high_ratio":0.6},"q":{"low_ratio":0.6}}}"#,
        r#"{"ie_cards":{"q":{"tx_ps":NaN}}}"#,
    ] {
        b.put("bad.json", bad);
        reject(&["bad.json"]);
    }
    for bad in [
        r#""a2d":[]"#,
        r#""a2d":[{"port":"r","nodes":[]}]"#,
        r#""a2d":[{"port":"r","node":"n"},{"port":"r","node":"m"}]"#,
        r#""a2d":[{"port":"r","node":"n","vdd":"g","vss":"g"}]"#,
        r#""a2d":[{"port":"r","node":"n","vdiff_low":0,"vdiff_high":1,"ref_node":" "}]"#,
        r#""a2d_real":[{"port":"r","node":"n","ref_node":""}]"#,
        r#""a2d_real":[{"port":"r","node":"n","levels":[0,1e999]}]"#,
        r#""a2d_real":[{"port":"r","node":"n","levels":[0.5,0.5]}]"#,
        r#""a2d_real":[{"port":"r","node":"n","slope":-1e999}]"#,
        r#""a2d_real":[{"port":"r","node":"n","delta_rel":1e999}]"#,
        r#""d2a_real":[{"port":"d","node":"n","return":"","r_ohm":1}]"#,
        r#""d2a_real":[{"port":"d","node":"n","r_ohm":1e-308,"dc_v":1e308}]"#,
    ] {
        b.put("bad.json", &pins(bad));
        reject(&["--connect", "bad.json"]);
    }
    let shared =
        r#""d2a":[{"port":"q","node":"p","c_pad_f":1e-14}],"a2d":[{"port":"a","node":"p"}]"#;
    b.put(
        "bad.json",
        &pins(&shared.replace(r#""port":"a""#, r#""port":"a","pull_up_ohm":20"#)),
    );
    reject(&["--connect", "bad.json"]);
    b.put("bad.json", &pins(shared));
    reject(&["--connect", "bad.json", "--top", "dut\ninstance=fake"]);
    b.run(
        &[
            "cosim",
            "--ie-report",
            "--connect",
            "bad.json",
            "--top",
            "dut.io",
        ],
        0,
    );
    b.run(
        &[
            "cosim",
            "--ie-report",
            "--connect",
            "bad.json",
            "--format",
            "csv",
        ],
        3,
    );
}

const MAP: &str = include_str!("../cosim/map.json");
const DECK: &str = include_str!("../cosim/sar.cir");
const DUT: &str = include_str!("../cosim/sar.sv");
const MAGIC: &[u8] = b"ZAMSCOSIMCKP5";

fn fixture() -> Bench {
    let b = Bench::new();
    b.put("sar.cir", DECK);
    b.put("sar.sv", DUT);
    b.put("map.json", MAP);
    b
}

fn simulate(b: &Bench, workers: &str, extra: &[&str], code: i32) -> Output {
    let args = [
        "cosim",
        "sar.cir",
        "sar.sv",
        "--connect",
        "map.json",
        "--top",
        "sar",
        "--digital-backend",
        "icarus",
        "--threads",
        workers,
    ];
    b.run(&[args.as_slice(), extra].concat(), code)
}

fn recordings(b: &Bench) -> [Vec<u8>; 2] {
    ["cosim.zwf", "cosim.events"].map(|p| b.read(p))
}

#[test]
fn same_cut_is_byte_stable_and_one_and_four_workers_agree() {
    let b = fixture();
    let run = |t| {
        let original = format!("t{t}.ckp");
        let copy = format!("again{t}.ckp");
        let cold = simulate(&b, t, &[], 0).stdout;
        let reference = recordings(&b);
        let saved = simulate(&b, t, &["--save-at", "20ps", "--save-state", &original], 0).stdout;
        assert_eq!(recordings(&b), reference);
        let resumed = simulate(
            &b,
            t,
            &[
                "--restart",
                &original,
                "--save-at",
                "20ps",
                "--save-state",
                &copy,
            ],
            0,
        )
        .stdout;
        assert_eq!(recordings(&b), reference);
        // The configuration digest and branch metadata bind the worker budget.
        // Compare whole checkpoint images at the same budget.
        let image = b.read(&original);
        assert!(image.starts_with(MAGIC));
        assert_eq!(image, b.read(&copy));
        (cold, saved, resumed, reference)
    };
    assert_eq!(run("1"), run("4"));
    simulate(&b, "4", &["--restart", "t1.ckp"], 3);
}

#[test]
fn uniform_off_grid_cut_and_changed_no_wave_probes_still_resume() {
    let b = fixture();
    b.put(
        "map.json",
        &MAP.replace(r#""settings":"#, r#""sample_ps":7,"settings":"#),
    );
    let run = |args: &[&str]| {
        simulate(
            &b,
            "1",
            &[&["--wave-grid", "uniform"][..], args].concat(),
            0,
        )
    };
    run(&["--save-at", "20ps", "--save-state", "image"]);
    let reference = recordings(&b);
    run(&["--restart", "image"]);
    assert_eq!(recordings(&b), reference);
    b.put("map.json", MAP);
    simulate(
        &b,
        "1",
        &["--save-at", "20ps", "--save-state", "adaptive"],
        0,
    );
    b.put(
        "map.json",
        &MAP.replacen('{', r#"{"observe":{"probes":["in"]},"#, 1),
    );
    simulate(&b, "1", &["--restart", "adaptive"], 3);
    simulate(&b, "1", &["--restart", "adaptive", "--no-wave"], 0);
}

fn save_image(b: &Bench, cut: &str) -> Vec<u8> {
    simulate(
        b,
        "1",
        &[
            "--save-at",
            &format!("{}ps", cut),
            "--save-state",
            "image",
            "--wave-out",
            "valid.zwf",
            "--event-log",
            "valid.events",
        ],
        0,
    );
    let bytes = b.read("image");
    let (body, checksum) = bytes.split_at(bytes.len() - 64);
    assert_eq!(digest(body).as_bytes(), checksum);
    bytes
}

// The SV fixture uses CKP5 with a 64-byte config key and six framed sections.
fn sections(bytes: &[u8]) -> [Range<usize>; 6] {
    assert!(bytes.starts_with(MAGIC));
    let mut pos = MAGIC.len() + 64;
    let ranges = std::array::from_fn(|_| {
        let n = u64::from_le_bytes(bytes[pos..pos + 8].try_into().unwrap()) as usize;
        let start = pos + 8;
        pos = start + n;
        start..pos
    });
    assert_eq!(pos + 128, bytes.len());
    ranges
}

// Framing and identity errors precede execution. Host/bridge and wave
// installation occur only after the digital peer reaches the verified cut.
const INPUT: i32 = 3;
const REPLAY: i32 = 4;

fn reject_image(b: &Bench, extra: &[&str], phase: i32, reason: &str) {
    let out = simulate(b, "1", &[&["--restart", "bad"][..], extra].concat(), phase);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("COSIM-RESTORE-DIVERGED") && err.contains(reason),
        "{err}"
    );
    for name in ["cosim.zwf", "cosim.events"] {
        assert!(!b.0.join(name).exists());
    }
}

// Recompute the outer checksum so malformed inner sections exercise the
// decoder and replay checks instead of stopping at the first digest.
fn reject_edit(b: &Bench, mut bytes: Vec<u8>, extra: &[&str], phase: i32, reason: &str) {
    let end = bytes.len() - 64;
    let hash = digest(&bytes[..end]);
    bytes[end..].copy_from_slice(hash.as_bytes());
    fs::write(b.0.join("bad"), bytes).unwrap();
    reject_image(b, extra, phase, reason);
}

#[test]
fn truncated_corrupt_and_oversized_images_never_publish() {
    let b = fixture();
    let image = save_image(&b, "20");
    let bad = b.0.join("bad");
    for n in [0, MAGIC.len(), 64, image.len() - 1]
        .into_iter()
        .chain(sections(&image).map(|s| s.start))
    {
        fs::write(&bad, &image[..n]).unwrap();
        reject_image(&b, &[], INPUT, "");
    }
    let mut corrupt = image.clone();
    corrupt[100] ^= 1;
    fs::write(&bad, corrupt).unwrap();
    reject_image(&b, &[], INPUT, "checksum");
    fs::File::create(&bad)
        .unwrap()
        .set_len((1 << 30) + 1)
        .unwrap();
    for sync in ["auto", "sv"] {
        reject_image(&b, &["--sync", sync], INPUT, "exceeds 1 GiB");
    }
    for section in sections(&image) {
        let mut corrupt = image.clone();
        corrupt[section.start - 8..section.start].copy_from_slice(&u64::MAX.to_le_bytes());
        reject_edit(&b, corrupt, &[], INPUT, "section length");
    }
    assert_eq!(image, b.read("image"));
}

#[test]
fn a_single_oversized_event_cannot_consume_the_image_budget() {
    use std::io::{Seek, SeekFrom, Write};
    let b = fixture();
    let image = save_image(&b, "20");
    let events = &sections(&image)[3];
    let path = b.0.join("bad");
    // Leave a sparse, unterminated event instead of allocating it in the test.
    let mut file = fs::File::create(&path).unwrap();
    let len = (64_u64 << 20) + 1;
    file.write_all(&image[..events.start - 8]).unwrap();
    file.write_all(&len.to_le_bytes()).unwrap();
    file.seek(SeekFrom::Current(len as i64)).unwrap();
    file.write_all(&image[events.end..image.len() - 64])
        .unwrap();
    let hash = zams_cli::pdk_install::sha256_file(&path).unwrap();
    file.write_all(hash.as_bytes()).unwrap();
    drop(file);
    reject_image(&b, &[], INPUT, "oversized checkpoint journal record");
}

#[test]
fn nested_schemas_and_measurement_lengths_are_checked() {
    let b = fixture();
    b.put(
        "sar.cir",
        &DECK.replace(".end", ".meas tran high MAX v(cmp)\n.end"),
    );
    let image = save_image(&b, "20");
    let [host, bridge, _, _, wire, branch] = sections(&image);
    let meas = host.start + 1 + 4 * 8 + 5; // flags, tick_fs/tick/generation/hash, five logic latches
    assert!(image[meas + 8..].starts_with(b"ZAMSMEAS"));
    let mut huge = image.clone();
    huge[meas..meas + 8].copy_from_slice(&u64::MAX.to_le_bytes());
    reject_edit(&b, huge, &[], REPLAY, "nested checkpoint length");
    for (offset, phase, reason) in [
        (MAGIC.len() - 1, INPUT, "CKP5"),
        (bridge.start + 9, REPLAY, "bridge checkpoint header"),
        (meas + 8, REPLAY, "incompatible checkpoint .meas version"),
        (wire.start, INPUT, "digital checkpoint"),
        (wire.start + 4, INPUT, "digital checkpoint header"),
        (wire.start + 8, INPUT, "digital checkpoint header"),
        (
            wire.start + 4 + zams_solve::incremental_cache::DigitalCheckpointEnvelope::HEADER_LEN
                - 1,
            INPUT,
            "digital checkpoint header",
        ),
        (wire.end - 1, INPUT, "inconsistent digital checkpoint"),
        (branch.start, INPUT, "branch"),
    ] {
        let mut changed = image.clone();
        changed[offset] ^= 1;
        reject_edit(&b, changed, &[], phase, reason);
    }
    let mut changed = image.clone();
    changed[branch.end] = b'?';
    reject_edit(&b, changed, &["--no-wave"], INPUT, "identity digest");
    let mut changed = image.clone();
    assert!(changed[branch.clone()].ends_with(b"osdi_workers=1\n"));
    changed[branch.end - 2] = b'0';
    reject_edit(&b, changed, &[], INPUT, "worker count");
    let mut changed = image;
    changed[meas - 1] = b'0'; // ready was high at the cut
    reject_edit(&b, changed, &[], REPLAY, "logic latches differ from wave");
}

#[test]
fn valid_xwf2_with_wrong_schema_or_samples_fails_even_without_output() {
    let b = fixture();
    let original = save_image(&b, "0");
    let wave = sections(&original)[2].clone();
    let mut reader = zwf::Reader::open(Cursor::new(&original[wave.clone()])).unwrap();
    assert_eq!(reader.rows(), 1);
    let labels = reader.labels().to_vec();
    let row: Vec<_> = (0..labels.len())
        .map(|i| reader.samples(i, 0..1).unwrap()[0])
        .collect();
    for (index, value, reason) in [
        (0, None, "wave schema"),
        (row.len() - 1, None, "wave schema"),
        (1, Some(f64::NAN), "wave sample"),
        (1, Some(f64::INFINITY), "wave sample"),
        (row.len() - 1, Some(4.), "wave sample"),
    ] {
        let mut names = labels.clone();
        let mut samples = row.clone();
        if let Some(value) = value {
            samples[index] = value;
        } else {
            names[index] = "d(wrong_pin)".into();
        }
        let mut bytes = vec![];
        let mut writer = zwf::Writer::new(&mut bytes, &names).unwrap();
        writer.row(&samples).unwrap();
        writer.finish().unwrap();
        let mut image = original.clone();
        image[wave.start - 8..wave.start].copy_from_slice(&(bytes.len() as u64).to_le_bytes());
        image.splice(wave.clone(), bytes);
        reject_edit(&b, image, &["--no-wave"], REPLAY, reason);
    }
}

#[test]
fn save_never_clobbers_an_existing_or_concurrently_created_checkpoint() {
    let b = fixture();
    let original = save_image(&b, "20");
    simulate(&b, "1", &["--save-at", "10ps", "--save-state", "image"], 2);
    assert_eq!(b.read("image"), original);
    // The DUT creates the file after destination preflight and before the cut.
    b.put(
        "sar.sv",
        &DUT.replace(
            "initial begin",
            r#"initial begin : opening
        integer fd;
        fd = $fopen("winner.ckpt","w");
        $fwrite(fd,"retained");
        $fclose(fd);"#,
        ),
    );
    simulate(
        &b,
        "1",
        &["--save-at", "20ps", "--save-state", "winner.ckpt"],
        6,
    );
    assert_eq!(b.read("winner.ckpt"), b"retained");
    assert_eq!(b.read("image"), original);
}

#[cfg(unix)]
#[test]
fn only_the_leaf_must_be_link_free_for_save_and_restore() {
    use std::os::unix::fs::symlink;
    let b = fixture();
    fs::create_dir(b.0.join("real")).unwrap();
    symlink("real", b.0.join("alias")).unwrap();
    simulate(
        &b,
        "1",
        &["--save-at", "20ps", "--save-state", "alias/image"],
        0,
    );
    let original = b.read("real/image");
    let reference = recordings(&b);
    simulate(&b, "1", &["--restart", "alias/image"], 0);
    assert_eq!(reference, recordings(&b));
    for name in ["image", "absent"] {
        let path = format!("alias/link-{name}");
        symlink(name, b.0.join(&path)).unwrap();
        simulate(&b, "1", &["--save-at", "10ps", "--save-state", &path], 2);
        for sync in ["auto", "sv"] {
            let out = simulate(&b, "1", &["--sync", sync, "--restart", &path], 3);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                err.contains("COSIM-RESTORE-IO") && err.contains("symlink"),
                "{err}"
            );
        }
        assert_eq!(
            fs::read_link(b.0.join(&path)).unwrap(),
            std::path::Path::new(name)
        );
    }
    assert!(!b.0.join("real/absent").exists());
    assert_eq!(original, b.read("real/image"));
    assert_eq!(reference, recordings(&b));
}
