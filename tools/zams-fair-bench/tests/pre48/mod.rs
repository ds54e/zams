use super::*;
use zams_fair_bench::{
    pex_mesh::{generate, Tier, DEFAULT_SEED},
    Plan,
};

const SHA: &str = "0123456789abcdef0123456789abcdef01234567";

#[test]
fn seeded_tiers_are_reproducible_in_the_public_api() {
    for tier in [Tier::Schematic, Tier::Medium, Tier::Large] {
        let deck = generate(tier, DEFAULT_SEED);
        assert_eq!(deck.as_bytes(), generate(tier, DEFAULT_SEED).as_bytes());
        assert_eq!(deck.lines().next(), Some(tier.id()));
        assert!(deck.contains(".options reltol=1e-5 abstol=1e-13"));
        assert!(deck.ends_with(".tran 1p 2e-9 0 1p\n.end\n"));
    }
}

#[test]
fn reject_ambiguous_mesh_configuration_and_unpinned_engines() {
    let parse = |extra: &[&str]| {
        ["--suite", "pex_mesh", "--zams", "sim", "--threads", "16"]
            .iter()
            .chain(extra)
            .map(|s| s.to_string())
            .collect::<Vec<_>>()
    };
    for bad in [
        &["--mesh-tiers", "large,large"][..],
        &["--mesh-tiers", "tiny"],
        &["--reltol", "0"],
        &["--abstol", "NaN"],
        &["--seed", "-1"],
        &["--ngspice-pre48", "ng"],
        &["--ngspice-pre48-commit", SHA],
        &[
            "--ngspice-pre48",
            "ng",
            "--ngspice-pre48-commit",
            "deadbeef",
        ],
        &["--ngspice-pre48-patch", "c.patch"],
        &["--published", "gpu", "large", "-", "-", "source", "note"],
        &["--published", "gpu", "large", "NaN", "1", "source", "note"],
        &["--published", "gpu", "large", "0", "1", "source", "note"],
        &["--published", "gpu", "large", "1", "-", " ", "note"],
    ] {
        assert!(Plan::parse(parse(bad)).is_err(), "{bad:?}");
    }
    assert!(Plan::parse(parse(&[
        "--ngspice-pre48",
        "ng",
        "--ngspice-pre48-commit",
        SHA
    ]))
    .is_ok());
}

#[test]
fn published_timings_are_citations_only_and_never_graded() {
    let f = Fixture::new();
    let quote = [
        "--published",
        "GPU",
        "large",
        "0.001",
        "-",
        "paper | 1",
        "GPU-only\nquoted",
    ];
    let (a, md) = success(f.imports().args(BUDGET).args(quote));
    let (header, results) = a.split_once(r#""results":["#).unwrap();
    assert!(header.contains(
        r#""published_quotes":[{"name":"GPU","workload":"large","solve_only_s":0.001,"e2e_s":null"#
    ));
    assert!(header.contains(r#""kind":"published_quoted","label":"published, not measured""#));
    assert!(!results.contains("GPU"));
    assert_eq!(
        results
            .matches(r#""solve_only_s":null,"e2e_s":null"#)
            .count(),
        2
    );
    assert!(md.contains("solve_only_s | e2e_s"));
    assert!(md.contains(
        r#"| GPU | large | 0.001 | — | published, not measured | paper \| 1 | GPU-only quoted |"#
    ));
    f.write("previous.json", a);
    let (b, _) = success(
        f.imports()
            .args(BUDGET)
            .args(["--baseline-json", "previous.json"]),
    );
    assert_eq!(b.matches("rms_mv_delta").count(), 2);
    assert!(!b.contains("GPU"));
    failure(
        f.imports().args(quote).args([
            "--baseline-json",
            "previous.json",
            "--max-regression-pct",
            "0",
        ]),
        "requires a timed case",
    );
    failure(
        f.cli()
            .args([
                "--csv",
                "a",
                "1",
                "gold",
                "--csv",
                "b",
                "1",
                "gold",
                "--reference",
                "GPU",
            ])
            .args(quote),
        "unknown reference",
    );
}

#[cfg(unix)]
mod native {
    use super::*;
    use std::fmt::Write;
    use zams_fair_bench::PatchProvenance;

    // Analytic waves have the same endpoints and one rising crossing. A
    // constant offset gives a known time-weighted RMS on the whole interval.
    fn trace(offset: f64) -> String {
        let mut csv = String::from("time,v(out)\n");
        for i in 0..=200 {
            let time = f64::from(i) * 1e-11;
            let v = ((f64::from(i) - 20.) / 45.).clamp(0., 1.) + offset;
            writeln!(csv, "{time},{v}").unwrap();
        }
        csv
    }

    const SIM: &str = r#"
if [ "$1" = --version ]; then echo 'zams test'; exit; fi
[ "$1" = sim ]
shift
profile=no
while [ "$#" -gt 0 ]; do
  case "$1" in
    --netlist) deck=$2 ;;
    --raw-out) out=$2 ;;
    --preset) preset=$2 ;;
    --threads) threads=$2 ;;
    --reltol) reltol=$2 ;;
    --profile) profile=yes; shift; continue ;;
    --probe|--wave-grid) ;;
    *) exit 99 ;;
  esac
  shift 2
done
[ "$OMP_NUM_THREADS" = "$threads" ]
case "$deck" in
    */tight-cx.sp)
        [ "$preset $threads $reltol" = 'cx 1 1e-7' ]
        grep -F '.options reltol=1e-7 abstol=1e-15' "$deck" >/dev/null
        grep -Fx '.tran 0.5p 2e-9 0 0.5p' "$deck" >/dev/null
        cat tight > "$out" ;;
    *)
        [ "$preset $threads $reltol" = 'mx 16 2e-5' ]
        grep -F '.options reltol=2e-5 abstol=3e-13' "$deck" >/dev/null
        cp "$deck" seen.sp
        cat timed > "$out" ;;
esac
echo "$preset $threads" >> calls
if [ "$profile" = yes ]; then
    echo 'startup_timings={"parse_ns":150,"osdi_load_ns":0,"qualify_ns":0,"build_ns":100,"solve_ns":60000}' >&2
fi
"#;

    const NG: &str = r#"
if [ "$2" = --version ]; then echo '** VERSION : Test simulator'; exit; fi
[ "$1 $2 $3" = "-n -b -r" ]
[ "$OMP_NUM_THREADS" = 16 ]
grep -Fx 'set num_threads=16' "$5" >/dev/null
grep -Fx 'rusage trantime' "$5" >/dev/null
grep -F '.options reltol=2e-5 abstol=3e-13' "$5" >/dev/null
echo 'Using KLU as Direct Linear Solver'
echo 'Total analysis time (seconds) = 0.1'
echo 'Transient solve time = 0.0000001'
echo 'Transient analysis time = PHASE'
cat "${0%/*}/WAVE" > "$4"
"#;

    fn fixture() -> Fixture {
        let f = Fixture::new();
        f.program("sim", SIM);
        f.write("tight", trace(0.));
        f.write("timed", trace(5e-6));
        f.write("other", trace(10e-6));
        f.program(
            "ng47",
            &NG.replace("VERSION", "ngspice-47")
                .replace("PHASE", "0.00001")
                .replace("WAVE", "timed"),
        );
        f.program(
            "pre48",
            &NG.replace("VERSION", "ngspice pre-master-48")
                .replace("PHASE", "0.000002")
                .replace("WAVE", "other"),
        );
        f
    }

    fn run(f: &Fixture, tier: &str) -> Command {
        let mut cmd = f.cli();
        cmd.args(["--suite", "pex_mesh", "--mesh-tiers", tier, "--runs", "1"])
            .args([
                "--zams",
                "./sim",
                "--presets",
                "mx",
                "--threads",
                "16",
                "--reference",
                "mx-16t",
            ])
            .args(["--reltol", "2e-5", "--abstol", "3e-13"])
            .args(["--ngspice-47", "./ng47", "--ngspice-modes", "klu"])
            .args(["--ngspice-pre48", "./pre48", "--ngspice-pre48-commit", SHA]);
        cmd
    }

    #[test]
    fn smoke_separates_measured_phases_and_hashes_five_declared_patches() {
        let f = fixture();
        let mut cmd = run(&f, "smoke");
        let mut patches = vec![];
        for i in 1..=5 {
            let name = format!("patch {i}.diff");
            f.write(
                &name,
                format!("diff --git a/src/c.c b/src/c.c\n+int x{i};\n"),
            );
            cmd.args(["--ngspice-pre48-patch", &name]);
            patches.push(PatchProvenance::from_file(&f.0.join(name)).unwrap());
        }
        let (json, md) = success(cmd.arg("--profile"));
        assert_eq!(
            patches[0].sha256,
            "8c9bbf1bc5efefe5efd3c05556828e797c2c779f344bf1cfa6fa3c807d435751"
        );
        let deck =
            generate(Tier::Smoke, DEFAULT_SEED).replace("1e-5 abstol=1e-13", "2e-5 abstol=3e-13");
        assert_eq!(fs::read_to_string(f.0.join("seen.sp")).unwrap(), deck);
        assert_eq!(
            fs::read_to_string(f.0.join("calls")).unwrap(),
            "cx 1\nmx 16\nmx 16\n"
        );
        assert!(json.contains(
            r#""order":[["mx-16t","ngspice-47-klu-16t"],["mx-16t","ngspice-pre48-klu-16t"]]"#
        ));
        assert_eq!(
            json.matches(r#""origin":{"kind":"measured_local"}"#)
                .count(),
            3
        );
        assert_eq!(
            json.matches(r#""accuracy_reference":{"preset":"cx","threads":1"#)
                .count(),
            3
        );
        assert!(json.contains(r#""solve_only_s":0.00006,"e2e_s":"#));
        assert!(json.contains(r#""solve_only_s":0.00001,"e2e_s":"#));
        assert!(json.contains(r#""solve_only_s":0.000002,"e2e_s":"#));
        assert!(json.contains(r#""cpu_regime_gates":[]"#));
        assert!(md.contains("solve_only_s | e2e_s") && md.contains("tight cx (1T)"));
        let (legacy, upstream) = json.split_once(r#""adapter":"ngspice-pre48""#).unwrap();
        assert!(!legacy.contains(SHA));
        assert!(upstream.contains(SHA) && md.contains(SHA));
        assert!(upstream.contains("ngspice pre-master-48"));
        let mut remaining = upstream;
        for patch in patches {
            assert!(md.contains(&patch.sha256));
            assert!(!legacy.contains(&patch.sha256));
            remaining = remaining.split_once(&patch.sha256).unwrap().1;
        }
        // A mutated quote cannot be reused as a regression sample.
        f.write("baseline", json.replacen(r#"{"kind":"measured_local"}"#, r#"{"kind":"published_quoted","label":"published, not measured","source":"paper","note":"gpu"}"#, 1));
        failure(
            cmd.args(["--baseline-json", "baseline"]),
            "published quotes cannot be baseline",
        );
        f.write("baseline", &json);
        success(&mut cmd);
        failure(cmd.args(["--seed", "99"]), "deck SHA-256 mismatch");
    }

    #[test]
    fn only_large_local_16t_pairs_with_matched_rms_get_each_available_verdict() {
        let f = fixture();
        let mut cmd = run(&f, "large");
        cmd.arg("--profile").args([
            "--published",
            "GPU",
            "pex_mesh_large",
            "0.000001",
            "0.001",
            "paper",
            "source only",
        ]);
        let (json, md) = success(&mut cmd);
        assert!(md.contains("published, not measured"));
        let gates = json
            .split_once(r#""cpu_regime_gates":["#)
            .unwrap()
            .1
            .split_once(']')
            .unwrap()
            .0;
        assert_eq!(gates.matches("verdict").count(), 4);
        assert!(!gates.contains("GPU"));
        assert!(md.contains(
            "| ngspice-47-klu-16t | solve_only_s | 6.0000 | 5.0000 | SOLVER_TRACK_RESPONSE |"
        ));
        assert!(md.contains("| ngspice-pre48-klu-16t | solve_only_s | 30.0000 | 10.0000 | DOCUMENTED_NON_GOAL_QUOTED_BASIS |"));
        f.write("other", trace(20e-6));
        failure(&mut cmd, "RMS mV");
        let (json, md) = success(cmd.args(["--rms-mv", "1"]));
        assert_eq!(json.matches(r#""verdict":null"#).count(), 2);
        assert_eq!(md.matches("withheld (RMS above 17 µV)").count(), 2);
        // The performance reference itself must be checked against tight cx.
        f.write("timed", trace(20e-6));
        let (json, _) = success(&mut cmd);
        assert_eq!(json.matches(r#""verdict":null"#).count(), 4);
    }

    #[test]
    fn absent_phases_remain_null_and_wrong_banners_are_rejected() {
        let f = fixture();
        f.program("pre48", &NG.replace("VERSION", "ngspice-47"));
        failure(&mut run(&f, "smoke"), "expected ngspice pre-master-48");
        f.program(
            "pre48",
            &NG.replace("VERSION", "ngspice pre-master-48")
                .replace("echo 'Transient analysis time = PHASE'", "")
                .replace("WAVE", "other"),
        );
        let (json, _) = success(&mut run(&f, "smoke"));
        assert_eq!(json.matches(r#""solve_only_s":null,"e2e_s":"#).count(), 2);
        assert!(number(&json, "e2e_s") > 0.);
        assert_eq!(json.matches(r#""solve_only_samples_s":[null"#).count(), 2);
        failure(
            run(&f, "smoke").args(["--ngspice-pre48-patch", "missing"]),
            "reading patch",
        );
        failure(
            run(&f, "smoke").args(["--ngspice", "./pre48"]),
            "use --ngspice-pre48",
        );
        f.program("sim", &format!("{SIM}\nif [ \"$preset\" = mx ]; then echo 'profile dt_min=1e-14 reltol=2.5e-4' >&2; fi"));
        failure(
            run(&f, "smoke").arg("--profile"),
            "Zams reported a different reltol",
        );
    }

    #[test]
    fn local_wrappers_need_complete_phase_evidence_for_a_median() {
        let f = Fixture::new();
        let mut cmd = f.cli();
        cmd.args(["--netlist", "deck.sp", "--runs", "2", "--reference", "ref"])
            .args([
                "--csv",
                "ref",
                "1",
                "gold",
                "--command",
                "gpu",
                "16",
                "./gpu",
            ]);
        let partial = r#"
cat gold > "$2"
if [ ! -f once ]; then
    echo 'solve_only_s=0.00001' >&2
    touch once
fi"#;
        f.program("gpu", partial);
        let (json, _) = success(&mut cmd);
        assert!(json.contains(r#""solve_only_samples_s":[0.00001,null]"#));
        assert_eq!(json.matches(r#""solve_only_s":null"#).count(), 2);
        assert!(json.contains(r#""kind":"measured_local""#));
        assert!(number(&json, "e2e_s") > 0.);
        f.program("gpu", r#"cat gold > "$2"; echo 'solve_only_s=0.00001' >&2"#);
        let (json, _) = success(&mut cmd);
        assert_eq!(number(&json, "solve_only_s"), 0.00001);
        for invalid in ["NaN", "-1", "1e999", "0.001\nsolve_only_s=0.002"] {
            f.program(
                "gpu",
                &format!(r#"cat gold > "$2"; echo 'solve_only_s={invalid}' >&2"#),
            );
            failure(&mut cmd, "invalid or ambiguous");
        }
    }
}
