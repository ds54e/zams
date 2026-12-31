//! Exercise the public CLI with private decks and no installed model kit.
#![forbid(unsafe_code)]

use crate::cold_cli::Bench;

fn reject(b: &Bench, analysis: &str, body: &str, reason: &str) {
    b.deck(body);
    let result = b
        .command(&[analysis, "--netlist", "case.sp", "--probe", "v(out)"])
        .output()
        .unwrap();
    let error = String::from_utf8(result.stderr).unwrap();
    assert_eq!(result.status.code(), Some(3), "{body}\n{error}");
    assert!(result.stdout.is_empty(), "{body} emitted a partial result");
    assert!(
        error.contains("case.sp:") && error.contains(reason),
        "{body}\nexpected {reason:?} in {error}"
    );
}

fn output(b: &Bench, analysis: &str, body: &str, probe: &str, threads: &str) -> String {
    b.deck(body);
    b.ok(&[
        analysis,
        "--netlist",
        "case.sp",
        "--probe",
        probe,
        "--threads",
        threads,
    ])
}

#[test]
fn cycles_report_the_closing_call_only_when_reachable() {
    let b = Bench::new();
    reject(
        &b,
        "dc",
        ".subckt Cell p\nXself p CELL\n.ends\nXtop out cell",
        "case.sp:3: xself: recursive subcircuit cycle: cell -> cell",
    );
    let guarded = ".subckt wrapper p enable=0
Xa p A
.ends
.subckt a p
Xb p B
.ends
.subckt b p
.if enable
Xback p a
.endif
.ends
V1 out 0 1
Xoff out wrapper";
    assert_eq!(output(&b, "dc", guarded, "v(out)", "1"), "v(out)\n1\n");
    reject(
        &b,
        "dc",
        &format!("{guarded}\nXon out wrapper enable=1"),
        "xback: recursive subcircuit cycle: a -> b -> a",
    );
}

#[test]
fn port_mismatch_precedes_descendant_errors_and_checks_repeated_calls() {
    let b = Bench::new();
    for (pins, count, body) in [
        ("()", 0, "Xleaf p n missing"),
        ("out", 1, "Xleaf p n missing"),
        ("(out,0,x)", 3, "R1 p n {gain}"),
    ] {
        let earlier = if count == 3 { "Xok out 0 cell" } else { "" };
        reject(
            &b,
            "dc",
            &format!(
                ".subckt cell(p,n) params: gain=2\n{body}\n.ends\n{earlier}\nXbad {pins} Cell params: gain=3"
            ),
            &format!("xbad: port count mismatch for cell: expected 2, got {count}"),
        );
    }
}

#[test]
fn caller_overrides_shadow_globals_and_rebind_nested_defaults_per_instance() {
    let b = Bench::new();
    let deck = ".option parhier=local
.param gain=90
.subckt leaf p gain=9
Vg p 0 {gain}
.ends
.subckt bank a b gain=3
.subckt leaf(p) params: gain=2 offset={gain+1}
Vleaf p 0 {gain*10+offset}
.ends
Xpass a leaf gain={gain+1}
Xdefault b leaf
.ends
Xfirst a b bank gain=5
Xsecond c d bank
Xglobal e leaf
Vglobal f 0 {gain}";
    let probes = "v(a),v(b),v(c),v(d),v(e),v(f)";
    assert_eq!(
        output(&b, "dc", deck, probes, "1"),
        format!("{probes}\n67,23,45,23,9,90\n")
    );
}

const GRID: &str = ".option scale=1u
.model core.4 nmos level=1 lmin=220n lmax=1u wmin=1u wmax=2u vto=.4 kp=100u
.model core.1 nmos level=1 lmin=100n lmax=220n wmin=.5u wmax=1u vto=.1 kp=100u
.model core.3 nmos level=1 lmin=220n lmax=1u wmin=.5u wmax=1u vto=.3 kp=100u
.model core.2 nmos level=1 lmin=100n lmax=220n wmin=1u wmax=2u vto=.2 kp=100u
Vbias out 0 1
.dc Vbias .5 1 .25";

#[test]
fn scaled_shared_edges_and_outer_corner_match_named_models() {
    let b = Bench::new();
    for (length, width, bin) in [
        (".1", ".5", 1),
        (".219999999", ".999999999", 1),
        (".219999999", "1", 2),
        (".22", ".999999999", 3),
        (".22", "1", 4),
        ("1", "2", 4),
    ] {
        let run = |model: &str| {
            let deck = format!("{GRID}\nM1 out out 0 0 {model} l={length} w={width}");
            output(&b, "dc", &deck, "i(vbias)", "1")
        };
        let selected = run("CORE");
        assert_eq!(selected.lines().count(), 4);
        assert_eq!(
            selected,
            run(&format!("core.{bin}")),
            "L={length} W={width}"
        );
    }
}

#[test]
fn cached_bounds_distinguish_operands_and_comments_from_assignments() {
    let b = Bench::new();
    let model = GRID.replace("vto=.4 kp=100u", "vto={lmax} kp=100u ; lmin=2");
    std::fs::write(b.0.join("core.inc"), model).unwrap();
    let device = "M1 out out 0 0 core l=.22 w=1";
    let expected = output(&b, "dc", &format!("{GRID}\n{device}"), "i(vbias)", "1");
    let deck = format!(".param lmax=.4\n.include core.inc\n{device}");
    for threads in ["1", "4"] {
        assert_eq!(output(&b, "dc", &deck, "i(vbias)", threads), expected);
    }
}

#[test]
fn missing_overlapping_and_ambiguous_bins_fail_closed() {
    let b = Bench::new();
    for (geometry, reason) in [
        ("l=.22", "missing w for bin family core"),
        ("w=1", "missing l for bin family core"),
        ("l=1 w=2.000001", "bin gap for core"),
        ("l=.099 w=1", "bin gap for core"),
    ] {
        reject(
            &b,
            "dc",
            &format!("{GRID}\nM1 out out 0 0 core {geometry}"),
            reason,
        );
    }
    let device = "M1 out out 0 0 core l=.22 w=1";
    for (field, invalid, reason) in [
        ("lmin=220n", "lmin=1u", "invalid bin bounds"),
        ("wmin=.5u", "wmin=1u", "invalid bin bounds"),
        ("wmax=2u", "", "requires LMIN, LMAX, WMIN and WMAX"),
        ("lmax=1u", "lmax=1e500", "non-finite"),
    ] {
        let models = GRID.replace(field, invalid);
        reject(&b, "dc", &format!("{models}\n{device}"), reason);
    }
    let extra = ".model core.10 nmos level=1 lmin=.1u lmax=1u wmin=.5u wmax=2u";
    for models in [format!("{extra}\n{GRID}"), format!("{GRID}\n{extra}")] {
        reject(
            &b,
            "dc",
            &format!("{models}\n{device}"),
            "core.10 and core.4",
        );
    }
    // The first LMAX excludes this card. Its continuation makes the
    // declaration ambiguous even if no device needs its model coefficients.
    let duplicate = GRID.replace("vto=.2 kp=100u", "vto=.2 kp=100u\n+ LMAX=1u");
    reject(
        &b,
        "dc",
        &format!("{duplicate}\n{device}"),
        "duplicate model parameter lmax",
    );
}

#[test]
fn bsim4_uses_per_finger_width_and_rebinds_shadowed_bins() {
    let b = Bench::new();
    let body = ".option scale=1u
.model nch.1 nmos level=54 lmin=100n lmax=1u wmin=.4u wmax=1u vth0=.2 k1=.53 k2=-.0186
.model nch.2 nmos level=54 lmin=100n lmax=1u wmin=1u wmax=2u vth0=.4 k1=.53 k2=-.0186
.subckt stage p edge=1u
.model nch.2 nmos level=54 lmin=100n lmax=1u wmin={edge} wmax=2u vth0=.6 k1=.53 k2=-.0186
M1 p p 0 0 nch l=.15 w=2 nf=2
.ends
X1 a stage
X2 b stage
V1 a 0 1
V2 b 0 1
V3 out 0 1
Mtop out out 0 0 nch l=.15 w=2 nf=2";
    let currents = |deck: &str| output(&b, "dc", deck, "i(v1),i(v2),i(v3)", "1");
    fn values(csv: &str) -> Vec<&str> {
        csv.lines().nth(1).unwrap().split(',').collect()
    }
    let selected = currents(body);
    assert_eq!(selected, currents(&body.replace("nch l=", "nch.2 l=")));
    let row = values(&selected);
    assert_eq!(row[0], row[1]);
    assert_ne!(row[0], row[2]);
    // At 1.5 um total, W/NF and W select different bins.
    for (flag, bin) in [(1, "nch.1"), (0, "nch.2")] {
        let deck = body.replace("w=2 nf=2", &format!("w=1.5 nf=2 wnflag={flag}"));
        let named = deck.replace("nch l=", &format!("{bin} l="));
        assert_eq!(currents(&deck), currents(&named));
    }
    // The local nch.2 still hides the global nch.2 when its width moves.
    // X2 alone falls back to nch.1 at its upper edge. At 1.05 um per
    // finger X2 lies strictly inside the gap.
    let moved = body.replace("X2 b stage", "X2 b stage edge=1.1u");
    let lower = currents(&body.replace("nch l=", "nch.1 l="));
    assert_eq!(
        values(&currents(&moved)),
        [row[0], values(&lower)[1], row[2]]
    );
    reject(
        &b,
        "dc",
        &moved.replace("w=2 nf=2", "w=2.1 nf=2"),
        "bin gap for nch",
    );
}

#[test]
fn invalid_bsim4_geometry_fails_before_model_setup() {
    let b = Bench::new();
    for (args, reason) in [
        ("l=.22 w=1 nf=1.5", "expected integer nf"),
        ("l=.22 w=1 nf=1.5 wnflag=0", "expected integer nf"),
        ("l=.22 w=1 nf=0", "positive finger count"),
        ("l=0 w=1", "expected positive L and W"),
        ("l=.22 w=0", "expected positive L and W"),
        ("l=1e-320 w=1", "invalid scaled l"),
        ("l=.22 w=1e-320", "invalid scaled w"),
    ] {
        reject(&b, "dc", &format!(
            ".option scale=1u\n.model n.1 nmos level=54 lmin=0 lmax=1u wmin=0 wmax=2u\nM1 out out 0 0 n {args}"
        ), reason);
    }
}

#[test]
fn issue_977_omitted_independent_source_bias_defaults_to_zero() {
    let b = Bench::new();
    let divider = |source| format!("V1 in 0 2\nR1 in a 1k\n{source}\nR2 b 0 1k\n.op");
    for (device, expected) in [("Vm", "1,1"), ("Im", "2,0")] {
        for suffix in ["", " dC", " AC"] {
            let deck = divider(format!("{device} a b{suffix}"));
            assert_eq!(
                output(&b, "dc", &deck, "v(a),v(b)", "1"),
                format!("v(a),v(b)\n{expected}\n")
            );
        }
    }
    let stepped = |bias| format!("V1 out 0 {bias}\nR1 out 0 1k\n.step V1 list 1 2");
    assert_eq!(
        output(&b, "dc", &stepped("DC"), "v(out)", "1"),
        output(&b, "dc", &stepped("0"), "v(out)", "1")
    );
    reject(&b, "dc", "V1 out 0 DC=", "missing DC source value");
}

#[test]
fn malformed_independent_sources_never_emit_samples() {
    let b = Bench::new();
    for (rhs, reason) in [
        ("DC NaN", "non-finite"),
        ("DC 1 AC=", "missing AC magnitude"),
        ("AC= PULSE(0 1)", "missing AC magnitude"),
        ("PWL(0 0 2n 1 1n 2)", "nondecreasing at pair 3"),
        ("PWL(0 0 1n 1 2n)", "complete PWL time/value pairs"),
        ("PWL(0 1 Inf 2)", "time at pair 2"),
        ("PWL(0 NaN 1n 1)", "value at pair 1"),
        ("PWL (0,0) (1n,,2)", "empty waveform field"),
        ("PWL((0,0),(1n, ,2))", "empty waveform field"),
        ("PULSE(0V,1V, ,1n,1n,2n,4n)", "empty waveform field"),
        ("PULSE(0,1,)", "empty waveform field"),
        ("PULSE(0 1 0 0 0 1n 0)", "period (PER) must be positive"),
        ("PULSE(0 1 0 -1n)", "rise time (TR)"),
        ("PULSE(0 1 0 1n -1n)", "fall time (TF)"),
        ("SIN(0,,1k)", "empty waveform field"),
        ("SIN(,0,1k)", "empty waveform field"),
        ("SIN(0 1 -2)", "invalid SIN frequency"),
        ("SIN(0 1 1k -1n)", "invalid source delays"),
        ("SIN(0 1 NaN)", "non-finite"),
        ("EXP(0 1 2n 1n 1n)", "invalid source delays"),
        ("EXP(0 1 1n 1n 2n -1n)", "fall time constant"),
        ("SFFM(0 1 2 1 1 -1)", "invalid source delays"),
        ("SFFM(0 1 2 inf 1)", "non-finite"),
        ("AM(0 1 1 2 -1)", "invalid modulation or carrier frequency"),
    ] {
        reject(
            &b,
            "sim",
            &format!("Vdrive out 0 {rhs}\nR1 out 0 1k\n.tran 1n 5n"),
            reason,
        );
    }
}

#[test]
fn selecting_a_dc_bias_cannot_mask_malformed_literal_waveforms() {
    let b = Bench::new();
    for (wave, reason) in [
        ("PWL(0 1 4n 2 3n 3)", "nondecreasing at pair 3"),
        ("PWL(0 1 4n 2) R=2n", "must match a time point"),
        ("PULSE(0 1 0 0 0 1n 0)", "period (PER) must be positive"),
        ("SIN(0 1 -1)", "invalid SIN frequency"),
        ("EXP(0 1 2n 1n 1n)", "invalid source delays"),
        ("SFFM(0 1 1 2 Inf)", "non-finite"),
        ("PULSE(0 1) PULSE(0 2)", "multiple waveforms"),
        ("PULSE(0 1) DC 2", "duplicate DC bias"),
    ] {
        reject(
            &b,
            "dc",
            &format!("I1 0 out DC 1m AC 2 {wave}\nR1 out 0 1k"),
            reason,
        );
    }
    for wave in [
        "PWL (0,1) (1n,2) (1n,3) (4n,0) R=1n TD=1n",
        "PWL((0,1),(1n,2))",
        "PULSE(0,1,0,0,0,2n,4n)",
        "PULSE (0) 1 0 0 0 2n 4n",
        "SIN(0 -1)",
        "EXP(0 1 0 0 .1p)",
        "EXP(0 1 0 1n .1p)",
        "SFFM(0 1 1Meg 2 10k)",
    ] {
        let deck = format!("V1 out 0 AC 2 {wave} DC 4");
        assert_eq!(output(&b, "dc", &deck, "v(out)", "1"), "v(out)\n4\n");
    }
    let deck = ".param am=2\nV1 out 0 DC 4 PULSE 0 am 0 0 0 1n 4n";
    assert_eq!(output(&b, "dc", deck, "v(out)", "1"), "v(out)\n4\n");
}

#[test]
fn invalid_overrides_and_stepped_bias_retain_source_diagnostics() {
    let b = Bench::new();
    reject(
        &b,
        "sim",
        ".subckt driver p per=4n
Ip 0 p PULSE(0 1m 0 0 0 1n {per})
.ends
Xok out driver
Xbad out driver per=0
R1 out 0 1k
.tran 1n 5n",
        "case.sp:3: invalid independent source xbad.ip (PULSE): period",
    );
    for (bias, reason) in [
        ("DC=", "missing DC source value"),
        ("-Inf", "non-finite DC value"),
    ] {
        reject(
            &b,
            "dc",
            &format!("V1 out 0 {bias}\n.step V1 list 1 2"),
            reason,
        );
    }
}

#[test]
fn repeating_pwl_prints_the_incoming_knot_and_launches_the_outgoing_ramp() {
    let b = Bench::new();
    for (repeat, edge) in [(" R=0", 1.), ("", 2.)] {
        let deck = format!(
            "V1 in 0 PWL(0 0 1 1 1 2 2 0){repeat}
R1 in out 1k
R2 out 0 1k
.tran .25 4"
        );
        let csv = output(&b, "sim", &deck, "v(in),v(out)", "1");
        let at = |index| {
            let row = csv.lines().nth(index).unwrap();
            let mut fields = row.split(',').map(|s| s.parse::<f64>().unwrap());
            (
                fields.next().unwrap(),
                fields.next().unwrap(),
                fields.next().unwrap(),
            )
        };
        assert_eq!(at(4), (1., edge, edge / 2.));
        assert_eq!(at(5), (1.25, 1.5, 0.75));
        if !repeat.is_empty() {
            assert_eq!(at(12), (3., edge, edge / 2.));
            assert_eq!(at(13), (3.25, 1.5, 0.75));
        }
    }
}

#[test]
fn mixed_hierarchy_is_byte_identical_across_thread_counts_and_default_edges() {
    let b = Bench::new();
    let body = ".option scale=1u parhier=local
.param edge=.22 amp=1
.subckt stage d g size=1
.model nch.2 nmos level=1 lmin={edge*1u} lmax=1u wmin=1u wmax=2u vto=.4 kp=100u
.model nch.1 nmos level=1 lmin=.1u lmax={edge*1u} wmin=1u wmax=2u vto=.2 kp=100u
M1 d g 0 0 nch l={size} w=1
.ends
Xfirst out gate stage size={edge}
Xlast out gate stage size=.18
Vdd rail 0 1.8
R1 rail out 1k
C1 out 0 1p
Vp gate 0 DC 0 AC 1 PULSE(0 {amp} 0 0 0 1n 3n)
Vpw n 0 PWL(0 0 1n 1 1n 2 3n 0) r=0
Vs s 0 SIN(0 1 100meg)
Ve e 0 EXP(0 1 1n 0 2n 0)
Vfm f 0 SFFM(0 1 200meg .25 10meg)
.step param amp list .75 1 1.25 1.5
.tran .25n 6n";
    let probes = "v(out),v(gate),v(n),v(s),v(e),v(f)";
    let single = output(&b, "sim", body, probes, "1");
    let rows: Vec<_> = single.lines().skip(1).collect();
    assert_eq!(rows.len(), 4 * 24);
    for (run, amp) in rows.as_chunks::<24>().0.iter().zip([0.75, 1., 1.25, 1.5]) {
        for cycle in run.as_chunks::<12>().0 {
            // The incoming 1 V knot owns the endpoint. The ramp down
            // starts from the outgoing 2 V level.
            let fields: Vec<f64> = cycle[3].split(',').map(|s| s.parse().unwrap()).collect();
            assert!(fields.iter().all(|v| v.is_finite()));
            assert_eq!((fields[0], fields[3], fields[4]), (amp, amp, 1.));
            for (index, expected) in [(2, 0.75), (4, 1.75)] {
                let level: f64 = cycle[index].split(',').nth(4).unwrap().parse().unwrap();
                assert!((level - expected).abs() < 1e-12, "{}", cycle[index]);
            }
        }
    }
    assert_eq!(single, output(&b, "sim", body, probes, "4"));
    let explicit = body
        .replace("{amp} 0 0 0", "{amp} 0 .25n .25n")
        .replace("1n 0 2n 0", "1n .25n 2n .25n");
    assert_eq!(single, output(&b, "sim", &explicit, probes, "1"));
}
