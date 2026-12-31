//! Exercise the v12 card cache and the real CLI hierarchy resolver in isolated homes.
#![forbid(unsafe_code)]

use crate::cold_cli::Bench;
use std::{
    fs,
    path::{Path, PathBuf},
    time::{Duration, SystemTime},
};
use zams_cli::pdk_install::{hex, sha256_bytes};

const EDGE: &str = ".include cell.inc";
const CELL: &str = "R1 in m 1k\nC1 m 0 2p\nR2 m out 1k\n";
const SWEEP: &[u8] = b"k,v(out)\n1,0.5\n2,1\n3,1.5\n4,2\n";

fn fixture() -> Bench {
    let b = Bench::new();
    b.deck(".include kit.inc\nV1 in 0 {k}\nRload out 0 2k\n.step param k list 1 2 3 4");
    fs::write(b.0.join("kit.inc"), format!("{EDGE}\n* comment\n")).unwrap();
    fs::write(b.0.join("cell.inc"), CELL).unwrap();
    b
}

fn directory(b: &Bench) -> PathBuf {
    b.0.join("cache/zams/osdi/spice-cards")
}

fn entries(b: &Bench) -> [PathBuf; 2] {
    let paths: Vec<_> = fs::read_dir(directory(b))
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    assert_eq!(paths.len(), 2, "{paths:?}");
    ["tree", "deps"].map(|ext| {
        paths
            .iter()
            .find(|p| p.extension().unwrap() == ext)
            .unwrap()
            .clone()
    })
}

fn dc(b: &Bench, file: &str, probes: &str, threads: &str) -> (Vec<u8>, Vec<u8>) {
    let out = b.run(
        &[
            "dc",
            "--netlist",
            file,
            "--probe",
            probes,
            "--threads",
            threads,
        ],
        true,
    );
    (out.stdout, out.stderr)
}

fn sweep(b: &Bench, threads: &str) -> (Vec<u8>, Vec<u8>) {
    let result = dc(b, "case.sp", "v(out)", threads);
    assert_eq!(result.0, SWEEP);
    result
}

// Keep the outer checksum valid so malformed fields reach the decoder.
fn seal(bytes: &mut [u8]) {
    let (payload, checksum) = bytes.split_at_mut(bytes.len() - 64);
    checksum.copy_from_slice(hex(&sha256_bytes(payload)).as_bytes());
}

fn assert_repaired(path: &Path, expected: &[u8]) {
    // Keep a failure on the sparse oversized fixture cheap to report.
    assert_eq!(
        path.metadata().unwrap().len(),
        expected.len() as u64,
        "{path:?}"
    );
    assert!(
        fs::read(path).unwrap() == expected,
        "wrong bytes in {path:?}"
    );
}

fn age(path: &Path) -> SystemTime {
    let time = SystemTime::UNIX_EPOCH + Duration::from_secs(1_000_000_000);
    fs::File::options()
        .write(true)
        .open(path)
        .unwrap()
        .set_modified(time)
        .unwrap();
    time
}

#[test]
fn include_cache_preserves_each_invocations_parse_in_both_orders() {
    let check = |body: &str, include: &str, commands: [&[&str]; 2]| {
        let b = Bench::new();
        b.deck(body);
        fs::write(b.0.join("cell.inc"), include).unwrap();
        let run = |i: usize, cache: &str| {
            let out = b
                .command(commands[i])
                .env("ZAMS_CACHE_DIR", b.0.join(cache))
                .output()
                .unwrap();
            (
                out.status.code(),
                String::from_utf8(out.stdout).unwrap(),
                String::from_utf8(out.stderr).unwrap(),
            )
        };
        let cold = [run(0, "first"), run(1, "second")];
        assert_eq!(cold[0].0, Some(0), "{cold:?}");
        for (i, cache) in [(0, "forward"), (1, "reverse")] {
            assert_eq!(run(i, cache), cold[i]);
            assert_eq!(run(1 - i, cache), cold[1 - i], "{:?}", commands[1 - i]);
        }
    };
    let transient = "V1 in 0 1
R1 in out 1k tc1=0.01
.include cell.inc
.tran 1n 5n
.meas tran vout find v(out) at=4n";
    let modes: [&[&str]; 2] = [&["case.sp"], &["sim", "case.sp"]];
    check(
        transient,
        "** sch_path: dut.sch
**** begin user architecture code
.param rl=1k
.end
**** end user architecture code
R2 out 0 {rl}
",
        modes,
    );
    check(transient, "R2 out 0 1k\n.opton temp=127\n", modes);
    check(
        "V1 in 0 1\nX1 in out rr\nR2 out 0 1k\n.include cell.inc\n.op",
        ".subckt rr a b\nR1 a b 1k\n.probe v(b)\n.ends\n",
        [&["op", "case.sp"], &["compat", "case.sp"]],
    );
}

#[test]
fn corrupt_truncated_and_oversized_entries_rebuild_byte_for_byte() {
    let b = fixture();
    let cold = sweep(&b, "1");
    let paths = entries(&b);
    for path in &paths {
        let original = fs::read(path).unwrap();
        let repair = |bytes: &[u8]| {
            fs::write(path, bytes).unwrap();
            assert_eq!(sweep(&b, "4"), cold);
            assert_repaired(path, &original);
        };
        for n in [0, 63, 127, original.len() - 1] {
            repair(&original[..n]);
        }
        let mut damaged = original.clone();
        damaged[64] ^= 1;
        repair(&damaged);
        let mut stale = original.clone();
        stale[..3].copy_from_slice(b"old");
        seal(&mut stale);
        repair(&stale);

        // Empty first-section name, line count, geometry count, action
        // count, then one include. The manifest is a stream of edges with
        // a parent index, line number and two length-prefixed strings.
        let offsets = if path == &paths[0] {
            vec![64, 72, 80, 88, 96, 120, 128 + EDGE.len() + 8]
        } else {
            vec![64, 72, 80, 88 + EDGE.len()]
        };
        for offset in offsets {
            let mut excessive = original.clone();
            excessive[offset..offset + 8].copy_from_slice(&u64::MAX.to_le_bytes());
            seal(&mut excessive);
            repair(&excessive);
        }
        fs::File::options()
            .write(true)
            .open(path)
            .unwrap()
            .set_len((256 << 20) + 1)
            .unwrap();
        assert_eq!(sweep(&b, "4"), cold);
        assert_repaired(path, &original);
    }

    // A cold reparse on every invocation would also produce identical bytes.
    let stamps = paths.each_ref().map(|p| age(p));
    assert_eq!(sweep(&b, "4"), cold);
    assert_eq!(
        paths
            .each_ref()
            .map(|p| p.metadata().unwrap().modified().unwrap()),
        stamps
    );
    assert_eq!(entries(&b), paths);
}

#[test]
fn checksummed_rc_spans_cannot_drop_or_replay_cards() {
    let b = fixture();
    let cold = sweep(&b, "1");
    let [tree, _] = entries(&b);
    let original = fs::read(&tree).unwrap();
    // The second section ends in one RcRun (index, tag, line, start, end).
    let run = original.len() - 64 - 40;
    assert_eq!(&original[run + 8..run + 16], &3u64.to_le_bytes());
    let mut empty = original.clone();
    empty[run + 32..run + 40].fill(0);
    let mut partial = original.clone();
    partial[run + 32] -= 1;
    let mut repeated = original.clone();
    repeated[run - 8..run].copy_from_slice(&2u64.to_le_bytes());
    repeated.splice(run..run, original[run..run + 40].iter().copied());
    for mut bad in [empty, partial, repeated] {
        seal(&mut bad);
        fs::write(&tree, bad).unwrap();
        assert_eq!(sweep(&b, "4"), cold);
        assert_repaired(&tree, &original);
    }
}

#[test]
fn typed_tables_reject_excessive_counts_and_reused_backing_data() {
    for card in [
        format!(".param a=1 {}=2", "z".repeat(4096)),
        ".model n.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u vth0=.4
.model n.2 nmos level=54 lmin=0 lmax=2u wmin=2u wmax=4u vth0=.6"
            .to_owned(),
    ] {
        let b = Bench::new();
        b.deck(".include kit.inc\nV1 out 0 1");
        fs::write(b.0.join("kit.inc"), &card).unwrap();
        let cold = dc(&b, "case.sp", "v(out)", "1");
        let [tree, _] = entries(&b);
        let original = fs::read(&tree).unwrap();
        // The last table holds two literal triples or two bin indices
        // and two permutations. Literals precede an empty geometry table.
        let literals = card.starts_with(".param");
        let trailer = if literals { 16 } else { 8 }; // empty tables and actions
        let first = original.len() - 64 - trailer - 6 * 8;
        let mut reused = original.clone();
        if literals {
            reused.copy_within(first + 24..first + 40, first);
        } else {
            reused.copy_within(first..first + 8, first + 8);
        }
        assert_eq!(&original[first - 8..first], &2u64.to_le_bytes());
        let mut excessive = original.clone();
        excessive[first - 8..first].fill(0xff);
        for mut bad in [reused, excessive] {
            seal(&mut bad);
            fs::write(&tree, bad).unwrap();
            assert_eq!(dc(&b, "case.sp", "v(out)", "4"), cold);
            assert_repaired(&tree, &original);
        }
    }
}

#[test]
fn include_cannot_move_across_an_assignment_on_replay() {
    let b = Bench::new();
    b.deck(".include kit.inc\nV1 out 0 {bias}");
    let param = ".param bias=1";
    fs::write(b.0.join("kit.inc"), format!("{param}\n{EDGE}")).unwrap();
    fs::write(b.0.join("cell.inc"), ".param bias=2").unwrap();
    let cold = dc(&b, "case.sp", "v(out)", "1");
    assert_eq!(cold.0, b"v(out)\n2\n");
    let [tree, _] = entries(&b);
    let original = fs::read(&tree).unwrap();
    let mut altered = original.clone();
    // The include action follows the plain line and the two table counts.
    let index = 64 + 7 * 8 + param.len();
    assert_eq!(&original[index..index + 8], &1u64.to_le_bytes());
    altered[index..index + 8].fill(0);
    seal(&mut altered);
    fs::write(&tree, altered).unwrap();
    assert_eq!(dc(&b, "case.sp", "v(out)", "4"), cold);
    assert_repaired(&tree, &original);
}

#[test]
fn matching_tree_and_manifest_must_still_name_a_real_source_edge() {
    let b = fixture();
    let cold = sweep(&b, "1");
    let [tree, deps] = entries(&b);
    let original = fs::read(&deps).unwrap();
    // Move the eager include onto a comment in both entries and relink
    // the tree under the new manifest checksum.
    let mut manifest = original.clone();
    manifest[72..80].copy_from_slice(&2u64.to_le_bytes());
    seal(&mut manifest);
    let key = &manifest[manifest.len() - 64..];
    let mut payload = fs::read(&tree).unwrap();
    payload[..64].copy_from_slice(key);
    payload[112..120].copy_from_slice(&2u64.to_le_bytes());
    seal(&mut payload);
    let name = format!("{}.tree", std::str::from_utf8(key).unwrap());
    fs::write(tree.with_file_name(name), payload).unwrap();
    fs::write(&deps, &manifest).unwrap();
    assert_eq!(sweep(&b, "4"), cold);
    assert_repaired(&deps, &original);
}

#[cfg(unix)]
#[test]
fn cache_follows_ancestors_but_leaves_links_and_their_targets_alone() {
    use std::os::unix::fs::symlink;
    let b = fixture();
    let cache = b.0.join("cache");
    let real = b.0.join("redirected");
    fs::rename(&cache, &real).unwrap();
    symlink(&real, &cache).unwrap();
    let cold = sweep(&b, "1");
    let paths = entries(&b);
    assert!(zams_api::clean_canonicalize(&paths[0])
        .unwrap()
        .starts_with(zams_api::clean_canonicalize(&real).unwrap()));
    let stamp = age(&paths[0]);
    assert_eq!(sweep(&b, "4"), cold);
    assert_eq!(paths[0].metadata().unwrap().modified().unwrap(), stamp);

    for path in &paths {
        let outside = b.0.join("outside");
        let mut bytes = fs::read(path).unwrap();
        if path == &paths[0] {
            // A linked tree would change the divider if it were consumed.
            let load = b"R2 m out 1k";
            let at = bytes.windows(load.len()).position(|s| s == load).unwrap();
            bytes[at + load.len() - 2] = b'2';
            seal(&mut bytes);
        }
        fs::write(&outside, &bytes).unwrap();
        fs::remove_file(path).unwrap();
        symlink(&outside, path).unwrap();
        assert_eq!(sweep(&b, "4"), cold);
        assert_eq!(fs::read_link(path).unwrap(), outside);
        assert_eq!(fs::read(&outside).unwrap(), bytes);
        if path == &paths[1] {
            // A linked manifest is a miss even when the bytes are genuine.
            assert_ne!(paths[0].metadata().unwrap().modified().unwrap(), stamp);
        }
        fs::remove_file(path).unwrap();
        assert_eq!(sweep(&b, "1"), cold);
        assert!(path.is_file());
        age(&paths[0]);
    }
    let redirected = b.0.join("elsewhere");
    fs::create_dir(&redirected).unwrap();
    fs::rename(directory(&b), b.0.join("saved")).unwrap();
    symlink(&redirected, directory(&b)).unwrap();
    assert_eq!(sweep(&b, "4"), cold);
    assert_eq!(fs::read_dir(redirected).unwrap().count(), 0);
}

const SPICE: &str = ".subckt cell p
R1 p 0 1k
.ends
.subckt cell__rtl p
R1 p 0 2k
.ends
X1 out cell
I1 0 out 1m
.tran 1n 2n";

fn rejected(deck: &str, config: &str) -> String {
    let b = Bench::new();
    b.deck(deck);
    fs::write(b.0.join("views.cfg"), config).unwrap();
    fs::write(
        b.0.join("map.json"),
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"q","node":"out"}]}}}"#,
    )
    .unwrap();
    let args = [
        "cosim",
        "--ie-report",
        "--connect",
        "map.json",
        "--netlist",
        "case.sp",
        "--config",
        "views.cfg",
    ];
    let out = b.run(&args, false);
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    assert!(out.stdout.is_empty(), "{out:?}");
    String::from_utf8(out.stderr).unwrap()
}

#[test]
fn malformed_or_ambiguous_bindings_never_select_a_default() {
    for (config, reason) in [
        ("  \n", "expected a native JSON object"),
        (r#"{"views":{"X1":{}}}"#, "missing view"),
        (
            r#"{"views":{"X1":{"view":"","fallback":"spice"}}}"#,
            "unknown view",
        ),
        (
            r#"{"views":{"X1":"rtl","top.X1":"spice"}}"#,
            "duplicate view",
        ),
        (
            "amsd { config inst=X1..u view=rtl }",
            "invalid instance path",
        ),
        (
            "config c; design chip; instance chip liblist ; endconfig",
            "empty liblist",
        ),
        (
            "amsd { config inst=X1.missing.deep view=rtl fallback=spice }",
            r#"at "missing""#,
        ),
    ] {
        let err = rejected(SPICE, config);
        assert!(err.contains(reason), "{config}: {err}");
    }
    let duplicate = format!("{SPICE}\nX1 other cell");
    let err = rejected(&duplicate, "amsd { config inst=X1 view=rtl }");
    assert!(
        err.contains("ambiguous instance path") && err.contains("first call at"),
        "{err}"
    );
    let deep = format!("amsd {{ config inst={}X1 view=spice }}", "X1.".repeat(2048));
    let err = rejected(SPICE, &deep);
    assert!(err.contains("instance depth exceeds"), "{err}");
}

#[test]
fn liblist_cycle_names_selected_implementations_across_sibling_calls() {
    let deck =
        SPICE.replace("R1 p 0 2k", "Xmid p wrapper") + "\n.subckt wrapper p\nXback p cell\n.ends";
    let err = rejected(
        &deck,
        "config c; design chip; default liblist rtl spice; endconfig",
    );
    assert!(
        err.contains("recursive subcircuit cycle: cell__rtl -> wrapper -> cell__rtl"),
        "{err}"
    );
}

#[test]
fn nested_views_are_byte_identical_across_rule_order_and_workers() {
    let b = Bench::new();
    let run = |first, second, threads| {
        fs::write(
            b.0.join("case.scs"),
            format!(
                "simulator lang=spectre
parameters k=1
subckt cell (p)
R1 (p 0) resistor r=1
ends cell
subckt cell__rtl (p)
R2 (p 0) resistor r=2
ends cell__rtl
subckt core (p)
Xleaf (p) cell
ends core
Xb (b) core
Xa (a) core
I1 (0 a) isource dc=k
I2 (0 b) isource dc=k
amsd {{ {first}; {second} }}
simulator lang=spice
.step param k list 1 2 3 4\n"
            ),
        )
        .unwrap();
        dc(&b, "case.scs", "v(a),v(b)", threads)
    };
    let a = "config inst=Xa.Xleaf view=rtl";
    let b = "config inst=top.Xb.Xleaf view=spice";
    let serial = run(a, b, "1");
    assert_eq!(serial.0, b"k,v(a),v(b)\n1,2,1\n2,4,2\n3,6,3\n4,8,4\n");
    assert_eq!(run(a, b, "4"), serial);
    assert_eq!(run(b, a, "4"), serial);
}
