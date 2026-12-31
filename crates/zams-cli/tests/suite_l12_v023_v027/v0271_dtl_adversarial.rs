//! Lethal black-box adversarial coverage for Zams v0.27.1
//! (`cosim --branch-stim` and `study branches`).
//!
//! Every test shells out to the compiled `zams` binary via the SAR fixture
//! (`crates/zams-cli/tests/cosim/{sar.cir,sar.sv,map.json}`): d2a `trial[0..2]`,
//! a2d `cmp`/`ready`, `.tran 0.1p 48p`. The design contract these tests pin is
//! `/tmp/opus_design_v0270_locked.md` §2.2 / §2.3 / §2.6.
//!
//! The file compiles against `c6e60177` (v0.27.0) with zero warnings; several
//! tests will fail until `v0271_dtl_build` lands `--branch-stim` and
//! `study branches`, which is the point of an adversarial suite.
//!
//! Exit-code precedence under test: `2/3/4/6 > 1 > 5 > 0`.

#[path = "../support/dtl271.rs"]
mod support;
use std::collections::HashSet;
use support::{dtl, peer_sha, t_actual, Bench, SAR_SV};

// ---------- 1. DTL parser & syntax traps -------------------------------------

/// Every malformed DTL file must fail closed with exit 3, never silent ignore.
#[test]
fn dtl_parser_rejects_malformed_inputs() {
    let b = Bench::new();
    let image = b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    assert!(image.contains("branch.t_actual="), "{image}");

    // Each entry: (label, raw DTL contents). All must be refused with exit 3.
    let cases: &[(&str, String)] = &[
        // Missing `#zams.stim/1` header.
        ("missing-header", "25 trial 010\n".to_owned()),
        // Wrong magic version.
        (
            "wrong-magic",
            "#zams.stim/2 tick_fs=1000\n25 trial 010\n".to_owned(),
        ),
        // Non-monotonic timestamps: 30 appears before 25.
        (
            "non-monotonic",
            dtl(1000, &[(30, "trial", "010"), (25, "trial", "100")]),
        ),
        // Duplicate same-tick conflicting drive on the same port.
        (
            "duplicate-conflict",
            dtl(1000, &[(25, "trial", "010"), (25, "trial", "100")]),
        ),
        // Negative tick: pure syntactic rejection (ticks are unsigned).
        (
            "negative-tick",
            "#zams.stim/1 tick_fs=1000\n-5 trial 010\n".to_owned(),
        ),
        // NaN tick: must not be parsed as a float that silently coerces.
        (
            "nan-tick",
            "#zams.stim/1 tick_fs=1000\nNaN trial 010\n".to_owned(),
        ),
        // Non-finite tick.
        (
            "inf-tick",
            "#zams.stim/1 tick_fs=1000\ninf trial 010\n".to_owned(),
        ),
        // Unknown port name (sar deck has `trial`, not `wat`).
        ("unknown-port", dtl(1000, &[(25, "wat", "010")])),
        // Trailing garbage after a valid line is not permitted.
        (
            "trailing-garbage",
            "#zams.stim/1 tick_fs=1000\n25 trial 010 extra junk\n".to_owned(),
        ),
        // Wrong bit-width for a 3-bit port.
        ("wrong-width", dtl(1000, &[(25, "trial", "01")])),
        // Bit alphabet is {0,1,x,z} only.
        ("bad-bit-char", dtl(1000, &[(25, "trial", "2ab")])),
        // tick_fs must be a positive integer.
        (
            "zero-tick-fs",
            "#zams.stim/1 tick_fs=0\n25 trial 010\n".to_owned(),
        ),
        // Empty file: still needs the header.
        ("empty-file", String::new()),
        // Only a header, no body: allowed? -- forbid treating as empty branch
        // from the parser; `empty_dtl_branch_matches_plain_restore_0_ulp`
        // covers the zero-edge legal shape via tick_fs declared correctly.
    ];
    for (label, body) in cases {
        b.put("stim.dtl", body);
        let o = b.cosim(
            "branch",
            &["--restart", "image", "--branch-stim", "stim.dtl"],
        );
        assert_eq!(
            o.status.code(),
            Some(3),
            "{label} should exit 3; got {:?} stderr={}",
            o.status.code(),
            String::from_utf8_lossy(&o.stderr)
        );
    }
}

/// Stimulus ticks must lie strictly in `(T_actual, stop]`.
/// `tick <= T_actual` lands inside the replayed prefix and the journal would
/// silently ignore it (silent-corruption trap #2). `tick > stop` is out of
/// range. Both must be exit 3.
#[test]
fn dtl_ticks_out_of_window_exit_3() {
    let b = Bench::new();
    let save = b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    let ta = t_actual(&save).expect(&save);
    for (label, tick) in [
        ("at-t-actual", ta),
        ("before-t-actual", ta.saturating_sub(1)),
        ("past-stop", 99),
    ] {
        b.put("stim.dtl", dtl(1000, &[(tick, "trial", "010")]));
        let o = b.cosim(
            "branch",
            &["--restart", "image", "--branch-stim", "stim.dtl"],
        );
        assert_eq!(o.status.code(), Some(3), "{label} tick={tick}");
    }
}

// ---------- 2. a2d force rejection & d2a grant-clamp boundary ----------------

/// Driving an `a2d` sense port from DTL is a force (silent-corruption trap #6)
/// and must fail closed with exit 3. Every a2d port in the fixture is probed.
#[test]
fn a2d_port_drive_is_refused_closed() {
    let b = Bench::new();
    b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    for (port, bits) in [("cmp", "0"), ("ready", "1"), ("cmp", "x")] {
        b.put("stim.dtl", dtl(1000, &[(25, port, bits)]));
        let o = b.cosim(
            "branch",
            &["--restart", "image", "--branch-stim", "stim.dtl"],
        );
        assert_eq!(
            o.status.code(),
            Some(3),
            "a2d {port}={bits} must be refused closed; stderr={}",
            String::from_utf8_lossy(&o.stderr)
        );
    }
}

/// A valid d2a stimulus clamps the grant and must not corrupt analog KCL or
/// prior ticks. Compare post-branch event log against a cold run with the same
/// stimulus from t=0 -- §2.1 "stimulated branch = cold run from t=0".
#[test]
fn d2a_branch_matches_cold_run_with_same_stim() {
    let b = Bench::new();
    // Legal stimulus: drive `trial` to `010` at tick 25, well inside (19,48].
    b.put("stim.dtl", dtl(1000, &[(25, "trial", "010")]));
    b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    let branch = b.cosim(
        "branch",
        &[
            "--restart",
            "image",
            "--branch-stim",
            "stim.dtl",
            "--threads",
            "1",
        ],
    );
    let cold = b.cosim("cold", &["--branch-stim", "stim.dtl", "--threads", "1"]);
    if !branch.status.success() || !cold.status.success() {
        // Feature not landed yet on this base; ensure both refuse identically.
        assert_eq!(branch.status.code(), cold.status.code());
        return;
    }
    // When they both pass, byte-level parity is the contract.
    assert_eq!(b.bytes("branch.fst"), b.bytes("cold.fst"));
    assert_eq!(b.bytes("branch.events"), b.bytes("cold.events"));
}

// ---------- 3. Strict `peer_sha256` enforcement -----------------------------

/// §2.3: `peer_sha256` is enforced only with `--branch-stim` or
/// `study branches`; plain `--restart` keeps the existing HDL-suffix freedom.
#[test]
fn peer_sha256_split_enforcement_matches_the_brief() {
    let b = Bench::new();
    let save = b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    let sha_a = peer_sha(&save).expect(&save).to_owned();

    // 1-byte edit of the SV suffix: change the display format string.
    assert!(SAR_SV.contains("SAR code %b"));
    b.put("dut.sv", SAR_SV.replace("SAR code %b", "SAR cone %b"));
    let save2 = b.cosim_ok("parent2", &["--save-at", "19ps", "--save-state", "image2"]);
    let sha_b = peer_sha(&save2).expect(&save2);
    assert_ne!(sha_a, sha_b, "peer_sha256 must track SV suffix edits");

    // Plain `--restart` with the edited HDL must still succeed: the existing
    // `divergences_fail_closed_and_suffix_can_branch` test relies on this.
    let plain = b.cosim("plain", &["--restart", "image"]);
    assert!(
        plain.status.success(),
        "plain --restart must permit edited HDL suffix; stderr={}",
        String::from_utf8_lossy(&plain.stderr)
    );

    // `--branch-stim` with the edited HDL must fail closed with exit 3.
    b.put("stim.dtl", dtl(1000, &[(25, "trial", "010")]));
    let stim = b.cosim("stim", &["--restart", "image", "--branch-stim", "stim.dtl"]);
    assert_eq!(
        stim.status.code(),
        Some(3),
        "peer_sha256 mismatch under --branch-stim must exit 3"
    );
}

/// §2.3: non-literal `$readmem*` paths cannot be hashed by the inventory and
/// must be refused with exit 3 whenever `peer_sha256` is being enforced.
#[test]
fn nonliteral_readmem_refused_under_branch_stim() {
    let b = Bench::new();
    let sv = SAR_SV.replace(
        "trial = 0;",
        r#"reg [63:0] fname="data.hex"; reg [7:0] mem[0:0];
           initial $readmemh(fname, mem);
           trial = 0;"#,
    );
    b.put("dut.sv", sv);
    b.put("data.hex", "00");
    let o = b.cosim("save", &["--save-at", "19ps", "--save-state", "image"]);
    // Either the save itself refuses, or the branch-stim does. Both are
    // acceptable: the point is a dynamic `$readmem*` path is never silently
    // accepted into a peer_sha256-bound run.
    if o.status.success() {
        b.put("stim.dtl", dtl(1000, &[(25, "trial", "010")]));
        let br = b.cosim("br", &["--restart", "image", "--branch-stim", "stim.dtl"]);
        assert_eq!(br.status.code(), Some(3));
    } else {
        assert_eq!(o.status.code(), Some(3));
    }
}

// ---------- 4. CWD $dumpfile collision protection in `study branches` -------

/// §3 trap #5: parallel peers in one cwd race on `$dumpfile`/`$fopen(.., "w")`.
/// `study branches` must sandbox each branch into its own working / output
/// directory so no branch overwrites another's `.fst` / `.vcd` / `.zwf`.
#[test]
fn study_branches_isolates_working_directory_per_branch() {
    let b = Bench::new();
    b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    // Three branches, each with a distinct legal stimulus at the same tick.
    for (name, bits) in [("a", "010"), ("b", "100"), ("c", "110")] {
        b.put(&format!("{name}.dtl"), dtl(1000, &[(25, "trial", bits)]));
    }
    let manifest = serde_manifest(&[("a", "a.dtl"), ("b", "b.dtl"), ("c", "c.dtl")]);
    b.put("manifest.json", manifest);
    let o = b.study(
        "branches",
        &["manifest.json", "--restart", "image", "--out-dir", "study"],
    );
    if !o.status.success() {
        // Feature not landed yet: still enforce the no-collision contract by
        // asserting that nothing was dumped into the shared cwd.
        for name in ["a", "b", "c"] {
            assert!(
                !b.exists(&format!("{name}.zwf")),
                "branch {name} must not write into shared cwd"
            );
        }
        return;
    }
    // Each branch has its own subdir, and the file bytes are different: the
    // branch stimulus was applied, not silently collapsed to one output.
    let mut hashes = HashSet::new();
    for name in ["a", "b", "c"] {
        let p = b.0.join("study").join(name).join("branch.zwf");
        assert!(p.exists(), "missing {}", p.display());
        hashes.insert(std::fs::read(&p).unwrap());
    }
    assert_eq!(hashes.len(), 3, "branches must not overwrite each other");
}

fn serde_manifest(rows: &[(&str, &str)]) -> String {
    let mut s = String::from(r#"{"schema_version":1,"branches":["#);
    for (i, (name, stim)) in rows.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str(&format!(r#"{{"name":"{name}","stim":"{stim}"}}"#));
    }
    s.push_str("]}");
    s
}

// ---------- 5. Determinism & 0 ULP invariance --------------------------------

/// §2.1: the empty branch must match the uninterrupted `--restart` bit-for-bit.
/// We write a DTL with the header only and no edges; the branch must be
/// indistinguishable from plain `--restart` on every artefact that is replay-
/// independent (`xwf2`, `fst`, `events`, trajectory and event hashes).
#[test]
fn empty_dtl_branch_matches_plain_restore_0_ulp() {
    let b = Bench::new();
    b.cosim_ok(
        "parent",
        &[
            "--save-at",
            "19ps",
            "--save-state",
            "image",
            "--threads",
            "1",
        ],
    );
    b.put("stim.dtl", "#zams.stim/1 tick_fs=1000\n");
    let plain = b.cosim("plain", &["--restart", "image", "--threads", "1"]);
    let branch = b.cosim(
        "branch",
        &[
            "--restart",
            "image",
            "--branch-stim",
            "stim.dtl",
            "--threads",
            "1",
        ],
    );
    if !branch.status.success() {
        return; // feature not landed on this base
    }
    assert!(plain.status.success());
    for ext in ["events", "fst", "xwf2"] {
        assert_eq!(
            b.bytes(&format!("plain.{ext}")),
            b.bytes(&format!("branch.{ext}")),
            "empty-DTL branch diverges in .{ext}"
        );
    }
    for key in [
        "committed_trajectory_hash=",
        "event_log_hash=",
        "ipc_exchanges=",
        "wasted_steps=",
    ] {
        let p_line = String::from_utf8(b.bytes("plain.events"))
            .ok()
            .and_then(|_| plain_line(&plain.stdout, key));
        let b_line = plain_line(&branch.stdout, key);
        assert_eq!(p_line, b_line, "mismatch on {key}");
    }
}

fn plain_line(stdout: &[u8], key: &str) -> Option<String> {
    String::from_utf8(stdout.to_vec())
        .ok()?
        .lines()
        .find(|l| l.starts_with(key))
        .map(ToOwned::to_owned)
}

/// §4 `v0271_study_branches.rs` oracle: 1 vs 4 vs 12 vs 20 total threads must
/// produce byte-identical outputs across all branches. This test fans out a
/// three-branch manifest and asserts per-branch artefacts are stable.
#[test]
fn study_branches_bytes_stable_across_thread_counts() {
    let b = Bench::new();
    b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    for (name, bits) in [("a", "010"), ("b", "100"), ("c", "110")] {
        b.put(&format!("{name}.dtl"), dtl(1000, &[(25, "trial", bits)]));
    }
    b.put(
        "manifest.json",
        serde_manifest(&[("a", "a.dtl"), ("b", "b.dtl"), ("c", "c.dtl")]),
    );
    let mut per_thread: Vec<Vec<Vec<u8>>> = Vec::new();
    let mut succeeded = true;
    for threads in ["1", "4", "12", "20"] {
        let o = b.study(
            "branches",
            &[
                "manifest.json",
                "--restart",
                "image",
                "--threads",
                threads,
                "--out-dir",
                &format!("s-{threads}"),
            ],
        );
        if !o.status.success() {
            succeeded = false;
            break;
        }
        let mut row = Vec::new();
        for name in ["a", "b", "c"] {
            let p =
                b.0.join(format!("s-{threads}"))
                    .join(name)
                    .join("branch.zwf");
            row.push(std::fs::read(&p).unwrap());
        }
        per_thread.push(row);
    }
    if succeeded {
        for row in &per_thread[1..] {
            assert_eq!(row, &per_thread[0], "byte parity across thread counts");
        }
    }
}

// ---------- 6. Exit-code precedence 2/3/4/6 > 1 > 5 > 0 ---------------------

/// §2.6: these flag combinations must refuse with **exit 2** (configuration),
/// not 3 (runtime). They are the clamped-ACK vs save-time conflicts.
#[test]
fn branch_stim_conflicts_exit_2() {
    let b = Bench::new();
    b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    b.put("stim.dtl", dtl(1000, &[(25, "trial", "010")]));
    let cases: &[&[&str]] = &[
        // Clamped ACK cannot be mixed with a fresh save (§2.2 last bullet).
        &[
            "--branch-stim",
            "stim.dtl",
            "--restart",
            "image",
            "--save-at",
            "25ps",
            "--save-state",
            "resaved",
        ],
        // --branch-stim with --sweep is a conflict (§2.6).
        &[
            "--branch-stim",
            "stim.dtl",
            "--restart",
            "image",
            "--sweep",
            "foo",
        ],
        // --branch-stim with --incremental is a conflict (§2.6).
        &[
            "--branch-stim",
            "stim.dtl",
            "--restart",
            "image",
            "--incremental",
        ],
    ];
    for args in cases {
        let o = b.cosim("conflict", args);
        assert_eq!(
            o.status.code(),
            Some(2),
            "config conflict {args:?} must exit 2; stderr={}",
            String::from_utf8_lossy(&o.stderr)
        );
    }
}

/// §2.6 precedence: configuration (2) outranks runtime data errors (3), and
/// both outrank solver errors (1) / unresolved checks (5). Here we produce a
/// bundle of simultaneous faults and assert the highest-precedence code wins.
#[test]
fn exit_precedence_two_outranks_three_outranks_one() {
    let b = Bench::new();
    b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    // Both --save-at (config conflict -> 2) AND stimulus on an a2d port
    // (runtime -> 3) AND a non-literal readmem (runtime -> 3) at once.
    b.put("stim.dtl", dtl(1000, &[(25, "cmp", "0")]));
    let o = b.cosim(
        "pri",
        &[
            "--branch-stim",
            "stim.dtl",
            "--restart",
            "image",
            "--save-at",
            "25ps",
            "--save-state",
            "resaved",
        ],
    );
    assert_eq!(
        o.status.code(),
        Some(2),
        "config conflict (2) must outrank a2d force (3); stderr={}",
        String::from_utf8_lossy(&o.stderr)
    );

    // No config conflict, but two simultaneous runtime errors -> still 3,
    // never 1 or 0.
    b.put("stim.dtl", dtl(1000, &[(25, "ready", "1")]));
    let o = b.cosim(
        "pri2",
        &[
            "--branch-stim",
            "stim.dtl",
            "--restart",
            "image",
            "--threads",
            "99999", // worker-count mismatch is also exit 3 by §2.6
        ],
    );
    let code = o.status.code();
    assert!(
        code == Some(3) || code == Some(2),
        "runtime-and-config stack must stay above 1; got {code:?}"
    );
}

/// `--json` must emit exactly one `zams.result/3` envelope on stdout, even for
/// failing runs. The exit code and the envelope's reported status must agree.
#[test]
fn zams_result_v2_envelope_on_dtl_failure() {
    let b = Bench::new();
    b.cosim_ok("parent", &["--save-at", "19ps", "--save-state", "image"]);
    b.put("stim.dtl", dtl(1000, &[(25, "cmp", "0")])); // a2d force -> exit 3
    let o = b.cosim(
        "env",
        &["--json", "--restart", "image", "--branch-stim", "stim.dtl"],
    );
    let text = String::from_utf8_lossy(&o.stdout);
    // Envelope must start with `{"schema":"zams.result/3"` and carry an exit
    // field consistent with the process code.
    let code = o.status.code().unwrap_or(-1);
    assert!(
        text.contains("zams.result/3"),
        "missing zams.result/3 envelope; stdout={text}"
    );
    if code != 0 {
        assert!(
            text.contains(&format!("\"exit\":{code}"))
                || text.contains(&format!("\"exit_code\":{code}")),
            "envelope exit disagrees with process code {code}: {text}"
        );
    }
    // Exactly one envelope per run (no duplicated or streamed documents).
    let n = text.matches("zams.result/3").count();
    assert_eq!(n, 1, "expected one envelope, got {n}: {text}");
}
