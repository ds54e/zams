//! Exercise AHDL through the public Spectre reader and offline loader.
use crate::cold_cli::Bench;
use std::fs;

const DC: &[&str] = &["dc", "--netlist", "deck/top.scs", "--probe", "v(out)"];
const MODEL: &str = "module resistor(inout electrical p,n);
parameter real R=1k;
parameter integer scale=1;
analog I(p,n) <+ scale*V(p,n)/R;
endmodule";
const DECK: &str = "simulator lang=spectre
bias (0 out) isource dc=1m
load (out 0) resistor
ahdl_include \"models/root.va\"
run dc
";

fn fixture() -> Bench {
    let b = Bench::new();
    fs::create_dir_all(b.0.join("deck/models/parts")).unwrap();
    fs::write(b.0.join("deck/top.scs"), DECK).unwrap();
    fs::write(
        b.0.join("deck/models/root.va"),
        "`include \"disciplines.vams\"\n`include \"parts/body\"\n",
    )
    .unwrap();
    fs::write(b.0.join("deck/models/parts/body"), "`include \"load.va\"\n").unwrap();
    fs::write(b.0.join("deck/models/parts/load.va"), MODEL).unwrap();
    b
}

fn miss(b: &Bench) -> String {
    let err = b.error(DC).replace('\\', "/");
    assert!(
        err.contains("top.scs:4: ahdl_include \"models/root.va\": offline AHDL cache miss:"),
        "{err}"
    );
    let key = err
        .split("ahdl/")
        .nth(1)
        .unwrap()
        .split_once("/model.osdi")
        .unwrap()
        .0;
    assert_eq!(key.len(), 64, "{err}");
    assert!(key.bytes().all(|c| c.is_ascii_hexdigit()));
    key.to_owned()
}

#[test]
fn spectre_ahdl_miss_names_the_same_key_until_a_transitive_file_changes() {
    let b = fixture();
    let first = miss(&b);
    assert_eq!(first, miss(&b));
    assert!(!b.0.join("cache/zams/osdi/ahdl").exists());
    fs::write(
        b.0.join("deck/models/parts/load.va"),
        format!("{MODEL}\n// changed"),
    )
    .unwrap();
    assert_ne!(miss(&b), first);
}

#[test]
fn spectre_ahdl_checks_unused_cells_altergroups_and_selected_sections() {
    let b = fixture();
    let deck = b.0.join("deck/top.scs");
    let bad = "ahdl_include \"../missing.va\"";
    for body in [
        format!("subckt unused (p)\n{bad}\nends"),
        format!("change altergroup {{\n{bad}\n}}"),
        format!("subckt unused (p)\nif (p) {{ {bad} }}\nends"),
    ] {
        fs::write(&deck, format!("simulator lang=spectre\nrun dc\n{body}")).unwrap();
        let err = b.error(DC);
        assert!(
            err.contains(&format!("top.scs:4: {bad}: parent component")),
            "{err}"
        );
    }
    fs::write(b.0.join("deck/models/lib.scs"),
        "section on\nahdl_include \"root.va\"\nendsection\nsection off\nahdl_include \"../bad.va\"\nendsection").unwrap();
    fs::write(
        deck,
        "simulator lang=spectre\ninclude \"models/lib.scs\" section=on\nrun dc",
    )
    .unwrap();
    let err = b.error(DC);
    assert!(
        err.contains("lib.scs:2: ahdl_include \"root.va\": offline AHDL cache miss"),
        "{err}"
    );
}

#[test]
fn spectre_ahdl_never_falls_back_to_the_continuous_backend() {
    let b = fixture();
    for (body, reason) in [
        ("@(timer(0,1n)) x=1;", "VamsEventDriven"),
        ("@(timer(0,1n)) x=unknown(V(p));", "Unsupported"),
    ] {
        fs::write(
            b.0.join("deck/models/parts/load.va"),
            format!("module sample(inout electrical p); real x; analog begin {body} end endmodule"),
        )
        .unwrap();
        let err = b.error(DC);
        assert!(err.contains(reason) && !err.contains("cache miss"), "{err}");
    }
}

#[cfg(unix)]
#[test]
fn spectre_ahdl_rejects_transitive_links_while_plain_includes_follow_them() {
    use std::os::unix::fs::symlink;
    let b = fixture();
    let models = b.0.join("deck/models");
    fs::rename(models.join("parts"), models.join("actual")).unwrap();
    symlink("actual", models.join("parts")).unwrap();
    let err = b.error(DC);
    assert!(
        err.contains("symlink") && err.contains("parts/body"),
        "{err}"
    );
    fs::write(models.join("actual/pdk.scs"), "v (out 0) vsource dc=1").unwrap();
    fs::write(
        b.0.join("deck/top.scs"),
        "simulator lang=spectre\ninclude \"models/parts/pdk.scs\"\nrun dc",
    )
    .unwrap();
    assert_eq!(b.ok(DC), "v(out)\n1\n");
}

#[cfg(unix)]
fn cached_fixture() -> (Bench, std::path::PathBuf) {
    use std::{path::Path, process::Command};
    let b = fixture();
    let key = miss(&b);
    let cache = b.0.join("cache/zams/osdi/ahdl").join(key);
    fs::create_dir_all(&cache).unwrap();
    let path = cache.join("model.osdi");
    let mock =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC"])
        .arg(mock)
        .args(["-lm", "-o"])
        .arg(&path)
        .status()
        .unwrap()
        .success());
    fs::write(
        cache.join("model.osdi.sha256"),
        zams_cli::pdk_install::sha256_file(&path).unwrap(),
    )
    .unwrap();
    (b, path)
}

#[cfg(unix)]
#[test]
fn spectre_ahdl_uses_only_the_verified_prebuilt_artifact() {
    use std::os::unix::fs::symlink;
    let (b, path) = cached_fixture();
    assert_eq!(b.ok(DC), "v(out)\n1\n");
    let series = DECK.replace(
        "load (out 0) resistor",
        "first (out mid) resistor R=2k\nsecond (mid 0) resistor R=3k",
    );
    fs::write(b.0.join("deck/top.scs"), series).unwrap();
    let result = b.ok(DC);
    let volts: f64 = result.lines().nth(1).unwrap().parse().unwrap();
    assert!((volts - 5.).abs() < 1e-10, "{result}");
    let deck_binary = b.0.join("deck/library.so");
    fs::write(&deck_binary, "untrusted").unwrap();
    fs::write(
        b.0.join("deck/top.scs"),
        format!("{DECK}simulator lang=spice\npre_osdi library.so\n"),
    )
    .unwrap();
    let err = b.error(DC);
    assert!(err.contains("deck-supplied libraries"), "{err}");
    fs::write(b.0.join("deck/top.scs"), DECK).unwrap();
    fs::write(path.with_added_extension("sha256"), "0".repeat(64)).unwrap();
    let err = b.error(DC);
    assert!(err.contains("SHA-256 mismatch"), "{err}");
    fs::remove_file(&path).unwrap();
    symlink(&deck_binary, &path).unwrap();
    let err = b.error(DC);
    assert!(err.contains("symlink"), "{err}");
}

#[cfg(unix)]
#[test]
fn spectre_ahdl_bare_deck_binds_local_model_parameters_per_cell_instance() {
    let (b, _) = cached_fixture();
    let deck = b.0.join("deck");
    fs::write(
        deck.join("top.scs"),
        r#"simulator lang=spectre
subckt cell (p n)
parameters ohms=2k
load (p n) resistor R=ohms
ahdl_include "models/root.va"
ends cell
bias (0 out) isource dc=1m
first (out mid) cell
second (mid 0) cell ohms=5k
run dc"#,
    )
    .unwrap();
    let output = b
        .command(&["dc", "--netlist", "top.scs", "--probe", "v(out)"])
        .current_dir(deck)
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let result = String::from_utf8(output.stdout).unwrap();
    let volts: f64 = result.lines().nth(1).unwrap().parse().unwrap();
    assert!((volts - 7.).abs() < 1e-10, "{result}");
}

#[cfg(unix)]
#[test]
fn spectre_ahdl_private_model_inherits_alters_except_for_instance_overrides() {
    let (b, _) = cached_fixture();
    let series = DECK.replace(
        "load (out 0) resistor",
        "first (out mid) resistor R=3k\nsecond (mid 0) resistor",
    );
    fs::write(
        b.0.join("deck/top.scs"),
        format!(
            "{series}raise alter mod=resistor param=R value=5k\n\
             scaleup alter mod=resistor param=scale value=2\n"
        ),
    )
    .unwrap();
    let result = b.ok(DC);
    let rows: Vec<_> = result.lines().skip(1).collect();
    assert_eq!(rows.len(), 3, "{result}");
    for (row, expected) in rows.iter().zip([4., 8., 4.]) {
        let volts: f64 = row.split_once(',').unwrap().1.parse().unwrap();
        assert!((volts - expected).abs() < 1e-10, "{result}");
    }
}

#[test]
fn spectre_ahdl_replays_validate_newly_selected_sources() {
    let b = fixture();
    let top = b.0.join("deck/top.scs");
    fs::write(
        &top,
        r#"simulator lang=spectre
parameters active=0
v (out 0) vsource dc=1
if (active) { ahdl_include "../bad.va" }
grid sweep param=active values=[0 1] {
op dc
}"#,
    )
    .unwrap();
    let err = b.error(DC);
    assert!(
        err.contains("top.scs:4: ahdl_include \"../bad.va\": parent component"),
        "{err}"
    );
    fs::write(
        b.0.join("deck/models/local.scs"),
        "ahdl_include \"root.va\"",
    )
    .unwrap();
    fs::write(
        &top,
        r#"simulator lang=spectre
subckt cell (p)
if (1) { include "models/local.scs" }
drive (p 0) vsource dc=1
ends
dut (out) cell
run dc"#,
    )
    .unwrap();
    let err = b.error(DC);
    assert!(
        err.contains("local.scs:1: ahdl_include \"root.va\": offline AHDL cache miss"),
        "{err}"
    );
}

#[test]
fn spectre_include_depth_is_bounded_before_entering_verilog_a() {
    let b = fixture();
    let root = b.0.join("deck");
    fs::write(
        root.join("top.scs"),
        "simulator lang=spectre\ninclude \"1.scs\"\nrun dc",
    )
    .unwrap();
    for i in 1..127 {
        fs::write(
            root.join(format!("{i}.scs")),
            format!("include \"{}.scs\"", i + 1),
        )
        .unwrap();
    }
    fs::write(root.join("127.scs"), "ahdl_include \"models/root.va\"").unwrap();
    let err = b.error(DC);
    assert!(err.contains("127.scs:1: ahdl_include"), "{err}");
    fs::write(root.join("127.scs"), "include \"128.scs\"").unwrap();
    fs::write(root.join("128.scs"), "ahdl_include \"models/root.va\"").unwrap();
    let err = b.error(DC);
    assert!(err.contains("include depth exceeds 128"), "{err}");
}

#[test]
fn spectre_ahdl_charges_all_roots_before_an_early_cache_miss() {
    let b = fixture();
    let dir = b.0.join("deck");
    fs::write(dir.join("one.va"), MODEL).unwrap();
    fs::File::create(dir.join("two.va"))
        .unwrap()
        .set_len(64 * 1024 * 1024 - MODEL.len() as u64 + 1)
        .unwrap();
    fs::write(dir.join("top.scs"), "simulator lang=spectre\nahdl_include \"one.va\"\nsubckt unused (p)\nahdl_include \"two.va\"\nends\nrun dc").unwrap();
    let err = b.error(DC);
    assert!(
        err.contains("top.scs:4: ahdl_include \"two.va\"") && err.contains("64 MiB cumulative"),
        "{err}"
    );
}

#[test]
fn spectre_ahdl_rejects_a_native_cache_under_the_deck_root() {
    let b = fixture();
    let key = miss(&b);
    let home = b.0.join("deck/cache");
    let dir = home.join("zams/osdi/ahdl").join(key);
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("model.osdi"), "untrusted").unwrap();
    let output = b.command(DC).env("XDG_CACHE_HOME", home).output().unwrap();
    let err = String::from_utf8(output.stderr).unwrap();
    assert!(
        err.contains("untrusted AHDL cache inside deck root"),
        "{err}"
    );
}
