use super::*;
use crate::Scratch;
use std::fs;

const MODEL: &str = "module load(inout electrical p,n); analog I(p,n) <+ V(p,n)/1k; endmodule";

fn load(dir: &Path, file: &str) -> Result<Arc<Unit>> {
    let deck = dir.join("deck.scs");
    let mut sources = Sources::default();
    sources.set_deck(&deck, dir);
    sources.load(&deck, file, &mut BTreeSet::new(), None)
}

fn reject(dir: &Path, file: &str, expected: &str) {
    let err = load(dir, file)
        .err()
        .expect("expected rejection")
        .to_string();
    assert!(err.contains(expected), "{file}: {err}");
}

#[test]
fn bare_deck_filename_uses_the_current_directory() {
    let deck = Path::new("top.scs");
    let mut sources = Sources::default();
    sources.set_deck(deck, deck.parent().unwrap());
    assert_eq!(sources.dir, Path::new("."));
}

#[test]
fn unsupported_directives_and_user_macros_name_the_physical_source_line() -> Result<()> {
    let dir = Scratch::new()?;
    fs::write(dir.0.join("root.va"), "`include \"body.vams\"\n")?;
    for (directive, name) in [
        ("`define GAIN 2", "define"),
        ("`ifdef ENABLE", "ifdef"),
        ("`ifndef ENABLE", "ifndef"),
        ("`else", "else"),
        ("`endif", "endif"),
        ("`undef GAIN", "undef"),
        ("`FOO", "FOO"),
        ("`define LOAD `include \"hidden.va\"\n`LOAD", "define"),
        ("`WRAP(`include \"hidden.va\")", "WRAP"),
    ] {
        fs::write(
            dir.0.join("body.vams"),
            format!("// `ignored\n\n{directive}\n{MODEL}"),
        )?;
        reject(
            &dir.0,
            "root.va",
            &format!("root.va:1: body.vams:3: unsupported Verilog-A directive or macro `{name}"),
        );
    }
    Ok(())
}

#[test]
fn rejects_parent_absolute_nul_and_non_regular_inputs() -> Result<()> {
    let dir = Scratch::new()?;
    fs::create_dir(dir.0.join("directory.va"))?;
    for (file, msg) in [
        ("../load.va", ".."),
        ("sub/../load.va", ".."),
        (r"sub\..\load.va", ".."),
        ("/load.va", "absolute"),
        (r"C:\load.va", "absolute"),
        (r"\\server\load.va", "absolute"),
        ("a\0b.va", "NUL"),
        ("directory.va", "regular"),
        ("\"a.va\" extra", "one Verilog-A"),
        ("model.so", ".va"),
    ] {
        reject(&dir.0, file, msg);
    }
    for (file, msg) in [("../bad", ".."), ("/bad", "absolute"), ("a\0b", "NUL")] {
        fs::write(
            dir.0.join("top.va"),
            format!("`include \"{file}\"\n{MODEL}"),
        )?;
        reject(&dir.0, "top.va", msg);
    }
    Ok(())
}

#[cfg(unix)]
#[test]
fn pins_the_root_and_rejects_even_in_tree_file_and_directory_links() -> Result<()> {
    use std::os::unix::fs::symlink;
    let dir = Scratch::new()?;
    let root = dir.0.join("real");
    fs::create_dir_all(root.join("sub"))?;
    fs::write(root.join("sub/load.va"), MODEL)?;
    symlink("real", dir.0.join("alias"))?;
    symlink("sub/load.va", root.join("alias.va"))?;
    symlink("sub", root.join("parent"))?;
    let alias = dir.0.join("alias");
    let deck = alias.join("deck.scs");
    let mut sources = Sources::default();
    sources.set_deck(&deck, &alias);
    let read = |file| sources.load(&deck, file, &mut BTreeSet::new(), None);
    assert_eq!(read("sub/load.va")?.deck_root, root);
    for file in ["alias.va", "parent/load.va"] {
        reject(&alias, file, "symlink");
        fs::write(root.join("top.va"), format!("`include \"{file}\"\n"))?;
        reject(&alias, "top.va", "symlink");
    }
    fs::rename(&alias, dir.0.join("old"))?;
    symlink("elsewhere", &alias)?;
    fs::write(root.join("other.va"), MODEL)?;
    assert_eq!(read("other.va")?.deck_root, root);
    Ok(())
}

#[test]
fn closure_counts_distinct_files_and_charges_the_shared_byte_budget() -> Result<()> {
    let dir = Scratch::new()?;
    let mut headers = String::new();
    for i in 0..=255 {
        fs::write(dir.0.join(format!("h{i}")), "")?;
        headers.push_str(&format!("`include \"h{i}\"\n"));
        if i == 254 {
            fs::write(
                dir.0.join("ok.va"),
                format!("{headers}`include \"h0\"\n{MODEL}"),
            )?;
            assert_eq!(load(&dir.0, "ok.va")?.dependencies.len(), 256);
        }
    }
    fs::write(dir.0.join("bad.va"), format!("{headers}{MODEL}"))?;
    reject(&dir.0, "bad.va", "exceeds 256");

    // Both files individually fit. The second exceeds the remaining budget
    // by one byte and must be rejected before attempting to parse its contents.
    let mut files = Files::default();
    files.root = dir.0.clone();
    fs::File::create(dir.0.join("a"))?.set_len(1024)?;
    fs::File::create(dir.0.join("b"))?.set_len((MAX_BYTES - 1023) as u64)?;
    files.read("a", false, None)?;
    files.read("a", false, None)?;
    let err = files.read("b", false, None).unwrap_err().to_string();
    assert!(err.contains("64 MiB cumulative"), "{err}");
    Ok(())
}

#[test]
fn include_depth_is_bounded_even_for_virtual_headers_and_cycles_are_located() -> Result<()> {
    let dir = Scratch::new()?;
    for i in 0..32 {
        fs::write(
            dir.0.join(format!("{i}.va")),
            format!("`include \"{}.va\"\n", i + 1),
        )?;
    }
    fs::write(dir.0.join("32.va"), MODEL)?;
    load(&dir.0, "0.va")?;
    fs::write(dir.0.join("32.va"), "`include \"constants.vams\"")?;
    reject(&dir.0, "0.va", "depth exceeds 32");
    fs::write(dir.0.join("32.va"), "`include \"33.va\"")?;
    reject(&dir.0, "0.va", "depth exceeds 32");
    fs::write(dir.0.join("1.va"), "// loop\n`include \"./0.va\"")?;
    reject(&dir.0, "0.va", "1.va:2: cyclic");
    Ok(())
}

#[test]
fn virtual_headers_win_and_only_identical_local_copies_are_allowed() -> Result<()> {
    for (header, bytes, _) in HEADERS {
        let dir = Scratch::new()?;
        fs::create_dir(dir.0.join("sub"))?;
        let source = "`include /* standard */ \"constants.vams\"\n`include \"disciplines.vams\"\nmodule m(inout electrical p); analog I(p) <+ `M_PI * `P_K * V(p); endmodule";
        fs::write(dir.0.join("sub/m.va"), source)?;
        let key = load(&dir.0, "sub/m.va")?.key.clone();
        let shadow = dir.0.join(header);
        fs::write(&shadow, "changed")?;
        reject(
            &dir.0,
            "sub/m.va",
            &format!("shadowed {header} SHA-256 mismatch"),
        );
        fs::write(&shadow, bytes.replace("\r\n", "\n"))?;
        assert_eq!(load(&dir.0, "sub/m.va")?.key, key);
        fs::write(dir.0.join("sub").join(header), "changed")?;
        reject(&dir.0, "sub/m.va", "SHA-256 mismatch");
    }
    Ok(())
}

#[test]
fn key_covers_unmodified_transitive_bytes_and_each_build_field() -> Result<()> {
    let dir = Scratch::new()?;
    fs::create_dir(dir.0.join("parts"))?;
    fs::write(
        dir.0.join("root.va"),
        "/* `include \"absent\" */\n`include \"parts/one\"\n",
    )?;
    fs::write(dir.0.join("parts/one"), "`include \"./leaf\"\n")?;
    let leaf = dir.0.join("parts/leaf");
    fs::write(&leaf, MODEL)?;
    let deck = dir.0.join("top.scs");
    let mut sources = Sources::default();
    sources.set_deck(&deck, &dir.0);
    let mut inputs = BTreeSet::new();
    let unit = sources.load(&deck, "./root.va", &mut inputs, None)?;
    assert!(inputs.contains(&leaf));
    assert_eq!(inputs.len(), 3);
    fs::write(&leaf, format!("{MODEL}\r\n"))?;
    let replay = sources.load(&deck, "root.va", &mut inputs, None)?;
    assert!(Arc::ptr_eq(&unit, &replay));
    assert_ne!(load(&dir.0, "root.va")?.key, unit.key);
    let state = sources.state.lock().unwrap();
    let closure = &state.files.snapshots;
    assert_eq!(cache::key("root.va", closure, cache::RECIPE)?, unit.key);
    for i in 0..3 {
        let mut recipe = cache::RECIPE;
        recipe[i] = "different";
        assert_ne!(cache::key("root.va", closure, recipe)?, unit.key);
    }
    Ok(())
}

#[test]
fn classifier_checks_nested_expressions_and_prioritizes_unsupported_over_events() {
    let classify_body = |body: &str| {
        let ast = zams_vams::parse_vams(&format!(
            "module m(inout electrical p); real x; analog begin {body} end endmodule"
        ))
        .unwrap();
        classify(&ast)
    };
    let event = "@(cross(V(p),1)) x=1;";
    let continuous = "I(p) <+ sin(V(p)) + ddt(V(p));";
    let unsupported = "if (x) I(p) <+ sqrt(unknown(V(p)));";
    assert_eq!(classify_body(continuous), Class::OsdiCompatible);
    assert_eq!(
        classify_body(&format!("{continuous} {event}")),
        Class::VamsEventDriven
    );
    assert_eq!(
        classify_body("V(p) <+ transition(x,0,1n);"),
        Class::VamsEventDriven
    );
    for body in [
        format!("{event} {unsupported}"),
        format!("{unsupported} {event}"),
        "@(timer(0,1n)) begin $discontinuity(1); end".into(),
        "@(cross(unknown(V(p)))) x=1;".into(),
    ] {
        assert_eq!(classify_body(&body), Class::Unsupported, "{body}");
    }
    assert_eq!(classify(&Default::default()), Class::Unsupported);
}
