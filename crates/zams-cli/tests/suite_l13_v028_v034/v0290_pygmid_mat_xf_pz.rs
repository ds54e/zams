#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/variation.rs"]
mod support;
#[path = "../../../zams-solve/tests/support/tier2.rs"]
mod tier2;
use support::{
    json::{parse, Json},
    Fixture,
};

const MOS: &str = "MOS grid
.param len=1u body=0
VD d 0 1
VG g 0 1
VB 0 b {body}
.model dut nmos level=1 vto=0.55 kp=100u cgso=2.3e-10 cgdo=1.1e-10 cgbo=0
M1 d g 0 b dut w=2u l={len}
.dc VG 0.6 1.2 0.3 VD 0.4 0.8 0.4
.end";

fn word(data: &[u8]) -> usize {
    u32::from_le_bytes(data[..4].try_into().unwrap()) as usize
}
fn element<'a>(src: &mut &'a [u8], kind: usize) -> &'a [u8] {
    assert_eq!(word(src), kind);
    let len = word(&src[4..]);
    let (frame, rest) = src.split_at(8 + len.next_multiple_of(8));
    *src = rest;
    assert!(frame[8 + len..].iter().all(|&b| b == 0));
    &frame[8..8 + len]
}
fn header(src: &mut &[u8], class: u8, dims: &[usize], name: &str) {
    assert_eq!(element(src, 6), [class, 0, 0, 0, 0, 0, 0, 0]);
    assert_eq!(
        element(src, 5)
            .as_chunks::<4>()
            .0
            .iter()
            .copied()
            .map(u32::from_le_bytes)
            .map(|d| d as usize)
            .collect::<Vec<_>>(),
        dims
    );
    assert_eq!(element(src, 1), name.as_bytes());
}
fn numbers(bytes: &[u8]) -> Vec<f64> {
    assert_eq!(bytes.len() % 8, 0);
    bytes
        .as_chunks::<8>()
        .0
        .iter()
        .copied()
        .map(f64::from_le_bytes)
        .collect()
}
fn threaded(f: &Fixture, threads: &str, args: &[&str]) -> String {
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .env("RAYON_NUM_THREADS", threads)
        .args(args)
        .args(["--threads", threads])
        .output()
        .unwrap();
    assert!(output.status.success(), "{args:?} {output:?}");
    String::from_utf8(output.stdout).unwrap()
}

fn checked_output(f: &Fixture, args: &[&str]) -> String {
    let serial = threaded(f, "1", args);
    assert_eq!(serial, threaded(f, "4", args));
    serial
}

fn csv_row(output: &str) -> Vec<f64> {
    output
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect()
}

fn export(f: &Fixture, file: &str, t: &str, instance: &str) {
    export_lengths(f, file, t, instance, "len=1u,500n");
}

fn export_lengths(f: &Fixture, file: &str, t: &str, instance: &str, lengths: &str) {
    threaded(
        f,
        t,
        &[
            "dc",
            "--gm-id",
            "--netlist",
            "test.sp",
            "--set",
            lengths,
            "--set",
            "body=0.2,0",
            "--instance",
            instance,
            "--lut-axes",
            "L=len,VGS=VG,VDS=VD,VSB=body",
            "-o",
            file,
        ],
    );
}

fn numpy_grid(deck: &str) -> (f64, Vec<f64>) {
    instance_grid(deck, "M1")
}

fn instance_grid(deck: &str, instance: &str) -> (f64, Vec<f64>) {
    let f = Fixture::new(deck);
    export(&f, "grid.npy", "1", instance);
    read_grid(&f)
}

fn read_grid(f: &Fixture) -> (f64, Vec<f64>) {
    let meta = parse(&String::from_utf8(f.bytes("grid.axes.json")).unwrap());
    let np = f.bytes("grid.npy");
    let start = 10 + u16::from_le_bytes([np[8], np[9]]) as usize;
    (meta["W"].number(), numbers(&np[start..]))
}

fn checked_grid(f: &Fixture, instance: &str, lengths: &str) -> Vec<f64> {
    export_lengths(f, "serial.npy", "1", instance, lengths);
    export_lengths(f, "grid.npy", "4", instance, lengths);
    assert_eq!(f.bytes("serial.npy"), f.bytes("grid.npy"));
    assert_eq!(f.bytes("serial.axes.json"), f.bytes("grid.axes.json"));
    let (_, values) = read_grid(f);
    assert_eq!(values.len(), 16 * 9);
    for row in values.as_chunks::<9>().0 {
        assert_eq!(row[8], row[1] / (std::f64::consts::TAU * row[3]));
    }
    values
}

// A unit gate excitation measures both the conductance and capacitance
// seen by the voltage source, including any external node shunts.
fn gate_input(f: &Fixture) -> (f64, f64) {
    let ac = checked_output(f, &["ac", "test.sp", "--probe", "i(vg)", "--start", "1meg"]);
    let row = csv_row(&ac);
    (-row[1], -row[2] / (std::f64::consts::TAU * row[0]))
}

fn model_available(lib: &std::path::Path) -> bool {
    if lib.is_file() {
        return true;
    }
    assert!(!tier2::required(), "missing {}", lib.display());
    eprintln!("skipping optional model {}", lib.display());
    false
}

#[test]
fn gm_id_psp103_counts_overlap_fringe_and_copies_once() {
    for (library, model) in [
        ("psp103", "psp103va"),
        ("psp103_nqs", "pspnqs103va swnqs=1"),
    ] {
        let lib = osdi_dir::osdi_dir().join(format!("osdi/{library}.osdi"));
        if !model_available(&lib) {
            continue;
        }
        let f = Fixture::new(&format!(
            r#"PSP103 overlap
pre_osdi "{}"
.param len=0.13u body=0
VD d 0 0.3
VG g 0 0.45 AC 1
VB 0 b {{body}}
.model dut {model} lov=20n cfrw=3e-16
N1 d g 0 b dut w=4u l={{len}} m=2
.dc VG 0.45 0.85 0.4 VD 0.3 0.9 0.6
.end"#,
            lib.display()
        ));
        let grid = checked_grid(&f, "n1", "len=0.13u,0.5u");
        let op = parse(&checked_output(&f, &["op", "test.sp", "--info", "oppoint"]));
        let row = &op["rows"].array()[0];
        assert!((grid[3] / row["cgg_F"].number() - 1.).abs() < 1e-10);
        assert!((grid[8] / row["ft"].number() - 1.).abs() < 1e-10);
        assert!((grid[3] / gate_input(&f).1 - 1.).abs() < 1e-8);
        assert!(String::from_utf8(f.bytes("grid.axes.json"))
            .unwrap()
            .contains("CGG overlap: included"));
        eprintln!("checked LUT, oppoint and AC for {}", lib.display());
    }
}

#[test]
fn sg13g2_psp103_lut_matches_ac_gate_current_and_current_gain() {
    let root = osdi_dir::osdi_dir();
    let lib = root.join("osdi/psp103.osdi");
    let corner = root.join("ihp_sg13g2/models/cornerMOSlv.lib");
    if !model_available(&lib) || !model_available(&corner) {
        return;
    }
    let device = |length, gate, drain| {
        Fixture::new(&format!(
            r#"SG13G2 LV NMOS
pre_osdi "{}"
.lib "{}" mos_tt
.param len={length}u body=0
VG g 0 {gate} AC 1
VD d 0 {drain}
VB 0 b {{body}}
X1 d g 0 b sg13_lv_nmos w=4u l={{len}}
.dc VG 0.45 0.85 0.4 VD 0.3 0.9 0.6
.end"#,
            lib.display(),
            corner.display()
        ))
    };
    let grid = checked_grid(
        &device(0.13, 0.45, 0.3),
        "x1.nsg13_lv_nmos",
        "len=0.13u,0.5u",
    );
    // With VSB=0, L varies fastest, followed by VGS and VDS.
    for (slot, length, gate, drain) in [
        (0, 0.13, 0.45, 0.3),
        (4, 0.13, 0.45, 0.9),
        (6, 0.13, 0.85, 0.9),
        (7, 0.50, 0.85, 0.9),
    ] {
        let ac = csv_row(&checked_output(
            &device(length, gate, drain),
            &["ac", "test.sp", "--start", "1meg", "--probe", "i(vg),i(vd)"],
        ));
        let cgg = -ac[2] / (std::f64::consts::TAU * ac[0]);
        // The 1 MHz current gain also sees gate leakage and drain displacement
        // current. Allow 10 ppm for those terms in the fT estimate.
        let ft = ac[0] * ac[7] / ac[3];
        let row = &grid[slot * 9..];
        assert!((row[3] / cgg - 1.).abs() < 1e-8, "CGG slot {slot}");
        assert!((row[8] / ft - 1.).abs() < 1e-5, "FT slot {slot}");
    }
}

#[test]
fn mos1_pin_currents_include_bulk_diodes_once_and_gds_is_channel_only() {
    // ngspice-47 at 27 C. At VD=60 mV both junctions conduct.
    for (vd, id, is, ib, gds) in [
        (
            1.,
            1.0500000041e-4,
            -2.237196295587072e-4,
            1.1871962914870724e-4,
            5e-6,
        ),
        (
            0.06,
            1.0957695013941312e-5,
            -1.413473095587072e-4,
            1.303896145447659e-4,
            3.54184e-4,
        ),
    ] {
        for caps in ["", "cbd=3p cbs=4p"] {
            let f = Fixture::new(&format!(
                "MOS1 forward bulk
VD d 0 {vd}
VG g 0 0.9
VB b 0 0.6
M1 d g 0 b dut w=4u l=1u
.model dut nmos(level=1 vto=0.4 kp=200u lambda=0.05 is=1e-14 {caps})
.save @m1[id] @m1[is] @m1[ib] @m1[gds] i(vd) i(vb)
.op
.end"
            ));
            let row = csv_row(&checked_output(&f, &["op", "test.sp"]));
            for (got, reference) in row.iter().zip([id, is, ib, gds]) {
                assert!((got / reference - 1.).abs() < 1e-10, "{row:?}");
            }
            assert!((row[0] + row[4]).abs() < 1e-15);
            assert!((row[2] + row[5]).abs() < 1e-15);
            assert!((row[0] + row[1] + row[2]).abs() < 1e-15);
        }
    }
}

const MEYER: &str = "Meyer gate
.param len=1u body=0.2
VG g 0 0.45 AC 1
VD d 0 0.3
VB 0 b {body}
M1 d g 0 b n1 w=4u l={len}
.model n1 nmos(level=1 vto=0.4 kp=200u gamma=0.4 phi=0.7 lambda=0.05 tox=5n cgso=0.3n cgdo=0.3n)
.save @m1[cgg]
.dc VG 0.45 0.85 0.4 VD 0.3 0.9 0.6
.end";

#[test]
fn gm_id_mos1_tox_and_saved_cgg_match_meyer_ac() {
    let f = Fixture::new(MEYER);
    let grid = checked_grid(&f, "m1", "len=1u,2u");
    // ngspice-47, -Im(I(VG))/(2πf) at 1 MHz. L varies fastest.
    for (slot, ff) in [
        (8, 20.81676693),
        (2, 27.72305453),
        (10, 26.84361868),
        (6, 20.81676693),
    ] {
        assert!((grid[9 * slot + 3] * 1e15 - ff).abs() < 1e-7);
    }
    for (slot, row) in grid.as_chunks::<9>().0.iter().enumerate() {
        let oxide = 3.9 * 8.854214871e-12 / 5e-9 * 4e-6 * [1e-6, 2e-6][slot % 2];
        assert!(row[3] <= oxide + 2.4e-15);
    }
    let saved = checked_output(&f, &["op", "test.sp"]);
    assert!((csv_row(&saved)[0] / gate_input(&f).1 - 1.).abs() < 1e-8);
}

#[test]
fn mos1_meyer_gate_ramp_agrees_with_saved_and_exported_cgg() {
    let bias = Fixture::new(MEYER);
    let grid = checked_grid(&bias, "m1", "len=1u,2u");
    let saved = csv_row(&checked_output(&bias, &["op", "test.sp"]));
    // At 1 ns the ramp reaches the same VGS=.45, VDS=.3, VSB=.2
    // as the operating point and slot 8 (L=1 um, last body slice).
    let ramp = MEYER
        .replace("0.45 AC 1", "PWL(0 0.44 2n 0.46)")
        .replace(".dc VG 0.45 0.85 0.4 VD 0.3 0.9 0.6", ".tran 1n 2n 0 10p");
    let tran = csv_row(&checked_output(
        &Fixture::new(&ramp),
        &["sim", "test.sp", "--probe", "v(g),i(vg)"],
    ));
    assert!((tran[1] - 0.45).abs() < 1e-12);
    let cgg = -tran[2] / (0.02 / 2e-9);
    for value in [saved[0], grid[8 * 9 + 3]] {
        assert!((value / cgg - 1.).abs() < 1e-8, "{value} vs {cgg}");
    }
}

#[test]
fn gm_id_mos1_series_lut_and_oppoint_match_terminal_ac() {
    let series = MEYER
        .replace("tox=5n", "tox=5n rd=400 rs=400")
        .replace("0.45 AC", "0.85 AC")
        .replace("VG 0.45 0.85 0.4", "VG 0.85 0.95 0.1");
    let f = Fixture::new(&series);
    let grid = checked_grid(&f, "m1", "len=1u,2u");
    // L=1 um, VGS=.85, VDS=.3, VSB=.2 (last, slowest axis).
    let row = &grid[8 * 9..];
    let op = parse(&checked_output(&f, &["op", "test.sp", "--info", "oppoint"]));
    let info = &op["rows"].array()[0];
    let saved = checked_output(&f, &["op", "test.sp"]);
    assert!((csv_row(&saved)[0] / gate_input(&f).1 - 1.).abs() < 1e-8);
    let ac = |source| {
        csv_row(&checked_output(
            &f,
            &[
                "ac",
                "test.sp",
                "--source",
                source,
                "--probe",
                "i(vd),i(vg)",
                "--start",
                "1k",
            ],
        ))
    };
    let gate = ac("vg");
    let drain = ac("vd");
    let ft = gate[0] * gate[3] / gate[7];
    let cgg = -gate[6] / (std::f64::consts::TAU * gate[0]);
    for (field, col, expected) in [
        ("gm", 1, -gate[1]),
        ("gds", 2, -drain[1]),
        ("cgg_F", 3, cgg),
    ] {
        for value in [row[col], info[field].number()] {
            assert!(
                (value / expected - 1.).abs() < 1e-8,
                "{field}: {value} vs {expected}"
            );
        }
    }
    // LUT FT is the terminal ratio. The oppoint estimate uses the intrinsic
    // pair, so moving RD/RS outside the model must leave it unchanged.
    let terminal_ft = info["gm"].number() / (std::f64::consts::TAU * info["cgg_F"].number());
    for value in [row[8], terminal_ft] {
        assert!((value / ft - 1.).abs() < 1e-8);
    }
    let external = series
        .replace(" rd=400 rs=400", "")
        .replace("M1 d g 0 b", "Rd d di 400\nRs si 0 400\nM1 di g si b");
    let op = parse(&checked_output(
        &Fixture::new(&external),
        &["op", "test.sp", "--info", "oppoint"],
    ));
    assert!((info["ft"].number() / op["rows"].array()[0]["ft"].number() - 1.).abs() < 1e-8);
}

#[test]
fn gm_id_mos1_multiplier_doubles_terminal_derivatives_and_preserves_ft() {
    // GMIN is a single shunt per junction, independent of the copy count.
    let deck = MEYER.replace("level=1", "level=1 gmin=0");
    let grid = |deck| checked_grid(&Fixture::new(deck), "m1", "len=1u,2u");
    let single = grid(&deck);
    let parallel = grid(&deck.replace("w=4u", "w=4u m=2"));
    for (a, b) in single
        .as_chunks::<9>()
        .0
        .iter()
        .zip(parallel.as_chunks::<9>().0)
    {
        for field in [1, 2, 3] {
            assert_eq!(b[field], 2. * a[field]);
        }
        assert_eq!(b[8], a[8]);
    }
}

#[test]
fn gm_id_mos1_shunts_stay_out_of_saved_and_exported_device_values() {
    let sample = |options: &str| {
        let f = Fixture::new(&format!(
            "node shunts
.param len=2u body=0
VD d 0 1.5
VG g 0 1.2 AC 1
VB 0 b {{body}}
M1 d g 0 b nm w=20u l={{len}}
.model nm nmos(level=1 vto=0.5 kp=200u lambda=0.02 tox=10n)
{options}
.save @m1[cgg] @m1[gds] @m1[ig] @m1[id]
.dc VG 1.2 1.3 0.1 VD 1.5 1.6 0.1
.end"
        ));
        let saved = checked_output(&f, &["op", "test.sp"]);
        let grid = checked_grid(&f, "m1", "len=2u,3u");
        let (g, c) = gate_input(&f);
        assert_eq!(g, if options.contains("rshunt") { 1e-6 } else { 0. });
        let shunt = if options.contains("cshunt") {
            1e-12
        } else {
            0.
        };
        assert!((c - grid[3] - shunt).abs() < 1e-26);
        (saved, grid)
    };
    let baseline = sample("");
    let saved = csv_row(&baseline.0);
    let grid = &baseline.1;
    // Only the terminal derivative includes the drain junction's GMIN.
    assert_eq!(
        [saved[0], saved[1] + 1e-12, saved[2], saved[3]],
        [grid[3], grid[2], 0., grid[0]]
    );
    assert!((grid[3] * 1e15 - 92.08383466).abs() < 1e-7);
    assert!((grid[2] * 1e6 - 9.8).abs() < 2e-6);
    assert!((grid[0] * 1e6 - 504.7).abs() < 2e-6);
    for options in [
        ".options cshunt=1p",
        ".options rshunt=1meg",
        ".options cshunt=1p rshunt=1meg",
    ] {
        assert_eq!(sample(options), baseline, "{options}");
    }
}

#[test]
fn mos1_shunt_changes_gate_bias_without_becoming_device_current() {
    let f = Fixture::new(
        "shunted gate divider
.options rshunt=1meg cshunt=1p
VD d 0 1.5
VG in 0 2.4
Rgate in g 1meg
M1 d g 0 0 nm w=20u l=2u
.model nm nmos(level=1 vto=0.5 kp=200u lambda=0.02 tox=10n)
.save v(g) @m1[ig] @m1[id] i(vd) @m1[gds] @m1[cgg]
.op
.end",
    );
    let saved = csv_row(&checked_output(&f, &["op", "test.sp"]));
    let [vg, ig, id, supply, gds, cgg] = saved[..] else {
        panic!("unexpected saved fields: {saved:?}");
    };
    // Rgate and the gate shunt halve the drive. The drain supply feeds
    // both M1 and the 1.5 uA drain shunt, while the gate pin draws no DC.
    assert!((vg - 1.2).abs() < 1e-12);
    assert_eq!(ig, 0.);
    assert!((id + supply + 1.5e-6).abs() < 1e-15);
    assert!((gds - 9.8e-6).abs() < 1e-15);
    assert!((cgg * 1e15 - 92.08383466).abs() < 1e-7);
}

#[test]
fn lut_reports_the_selected_device_temperature_in_kelvin() {
    let grid = |deck: &str| {
        let f = Fixture::new(deck);
        export(&f, "grid.npy", "1", "m1");
        let meta = parse(&String::from_utf8(f.bytes("grid.axes.json")).unwrap());
        assert_eq!(meta["TEMP"].number(), 400.15);
        read_grid(&f).1
    };
    let reference = grid(&MOS.replace(".dc", ".temp 127\n.dc"));
    for local in ["temp=127", "dtemp=100", "temp=127 dtemp=10"] {
        let deck = MOS.replace("l={len}", &format!("l={{len}} {local}"));
        assert_eq!(grid(&deck), reference, "{local}");
    }
    let lib = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if model_available(&lib) {
        let deck = MOS
            .replace(
                "MOS grid",
                &format!("MOS grid\npre_osdi \"{}\"", lib.display()),
            )
            .replace(
                ".model dut nmos level=1 vto=0.55 kp=100u cgso=2.3e-10 cgdo=1.1e-10 cgbo=0",
                ".model dut nmos level=54",
            );
        assert_eq!(
            grid(&deck.replace("l={len}", "l={len} temp=127")),
            grid(&deck.replace(".dc", ".temp 127\n.dc"))
        );
    }
}

#[test]
fn lut_rejects_temperature_changes_across_body_slices() {
    let f = Fixture::new(&MOS.replace("l={len}", "l={len} dtemp={body}"));
    f.run(
        &[
            "dc",
            "--gm-id",
            "--netlist",
            "test.sp",
            "--set",
            "len=1u,500n",
            "--set",
            "body=0,0.2",
            "--lut-axes",
            "len,vg,vd,body",
            "-o",
            "grid.npy",
        ],
        3,
    );
    assert!(!f.0.join("grid.axes.json").exists());
    assert!(!f.0.join("grid.npy").exists());
}

#[test]
fn pmos_vsb_tracks_terminal_bias_and_reorders_the_curves() {
    let nmos = MOS.replace("vto=0.55", "vto=0.4 gamma=0.4 phi=0.7");
    let pmos = nmos
        .replace("nmos level=1 vto=0.4", "pmos level=1 vto=-0.4")
        .replace(
            "0.6 1.2 0.3 VD 0.4 0.8 0.4",
            "-1.2 -0.6 0.3 VD -0.8 -0.4 0.4",
        );
    let (_, reference) = numpy_grid(&nmos);
    for (deck, expected) in [
        (pmos.clone(), [-0.2, 0.]),
        (pmos.replace("VB 0 b", "VB b 0"), [0., 0.2]),
        (pmos.replace("{body}", "{-body}"), [0., 0.2]),
    ] {
        let f = Fixture::new(&deck);
        export(&f, "grid.npy", "1", "m1");
        let meta = parse(&String::from_utf8(f.bytes("grid.axes.json")).unwrap());
        let (_, data) = read_grid(&f);
        for (i, bias) in expected.into_iter().enumerate() {
            assert_eq!(meta["VSB"].array()[i].number(), bias);
            // Highest VGS and VDS, shortest L, 12 rows per body bias.
            let row = &data[9 * (12 * i + 10)..];
            if bias < 0. {
                assert!(row[4] < 0.4 && row[0] > reference[90]);
            } else {
                let mirror = &reference[9 * if bias == 0. { 10 } else { 22 }..];
                assert!((row[4] - mirror[4]).abs() < 1e-12);
                assert!((row[0] - mirror[0]).abs() < 1e-14);
            }
        }
    }
}

#[test]
fn depletion_threshold_and_reverse_current_keep_their_signs() {
    let deck = MOS
        .replace("vto=0.55", "vto=-0.12")
        .replace("VD 0.4 0.8 0.4", "VD -0.1 0.1 0.2");
    let (_, samples) = numpy_grid(&deck);
    assert_eq!(samples.len(), 24 * 9);
    for (i, row) in samples.as_chunks::<9>().0.iter().enumerate() {
        let [id, _, _, _, vt, vth, _, jd, _] = *row;
        assert_eq!(vt, -0.12);
        assert_eq!(vth, vt);
        // L and VGS vary faster than VDS.
        if (i / 6) % 2 == 0 {
            assert!(id < 0.);
        } else {
            assert!(id > 0.);
        }
        assert_eq!(jd, id / 2.);
    }
}

#[test]
fn multiplier_scales_width_and_preserves_per_width_quantities() {
    // The junction GMIN shunt is per instance, independent of the multiplier.
    let deck = MOS
        .replace("w=2u", "w=3u")
        .replace("level=1", "level=1 gmin=0");
    let (w, single) = numpy_grid(&deck);
    let (wm, parallel) = numpy_grid(&deck.replace("w=3u", "w=3u m=2"));
    assert_eq!((w, wm), (3., 6.));
    assert_eq!(single.len(), parallel.len());
    for (a, b) in single
        .as_chunks::<9>()
        .0
        .iter()
        .zip(parallel.as_chunks::<9>().0)
    {
        assert_eq!(a[7], b[7]);
        assert_eq!(b[7], b[0] / wm);
        assert_eq!(a[0] / w, b[0] / wm);
        assert_eq!(a[3] / w, b[3] / wm);
    }
}

#[test]
fn lut_length_axis_accepts_drawn_units_and_metres_with_scale() {
    let plain = Fixture::new(MOS);
    for file in ["grid.npy", "grid.mat"] {
        export(&plain, file, "1", "m1");
    }
    let scaled = MOS
        .replace(".param len=1u", ".options scale=1u\n.param len=1")
        .replace("w=2u", "w=2");
    for (deck, lengths) in [
        (scaled.clone(), "len=1,0.5"),
        (scaled.replace("{len}", "{len*1e6}"), "len=1u,500n"),
        (
            scaled
                .replace("scale=1u", "scale=0.5u")
                .replace("w=2", "w=4"),
            "len=2,1",
        ),
    ] {
        let f = Fixture::new(&deck);
        for file in ["grid.npy", "grid.mat"] {
            export_lengths(&f, file, "4", "m1", lengths);
            assert_eq!(f.bytes(file), plain.bytes(file));
        }
        assert_eq!(f.bytes("grid.axes.json"), plain.bytes("grid.axes.json"));
    }

    // A fixed length matches just the first slice. Reject the whole table.
    let f = Fixture::new(&scaled.replace("{len}", "1"));
    f.run(
        &[
            "dc",
            "--gm-id",
            "--netlist",
            "test.sp",
            "--set",
            "len=1,0.5",
            "--set",
            "body=0,0.2",
            "--lut-axes",
            "len,vg,vd,body",
            "-o",
            "grid.npy",
        ],
        3,
    );
    assert!(!f.0.join("grid.npy").exists());
    assert!(!f.0.join("grid.axes.json").exists());
}

#[test]
fn lut_includes_nested_and_inherited_copies_in_width() {
    let root = osdi_dir::osdi_dir().join("osdi");
    for (model, card) in [
        ("mos1", "level=1 gmin=0 vto=.55 kp=100u cgso=2.3e-10"),
        ("bsim4_ecl", "level=54"),
        ("psp103", "level=103.6"),
        ("bsimbulk", "level=77"),
    ] {
        let lib = root.join(format!("{model}.osdi"));
        let load = if model == "mos1" {
            String::new()
        } else if model_available(&lib) {
            format!("pre_osdi \"{}\"", lib.display())
        } else {
            continue;
        };
        let grid = |device: &str, instance| {
            instance_grid(
                &format!(
                    "hierarchy\n{load}
.param len=1u body=0
VD d 0 0
VG g 0 0
VB 0 b {{body}}
.model dut nmos {card}
{device}
.dc VG 1.1 1.2 0.1 VD 0.4 0.8 0.4
.end"
                ),
                instance,
            )
        };
        let mos = "M1 d g 0 b dut w=3u l={len}";
        let (w, single) = grid(mos, "m1");
        assert_eq!(w, 3.);
        for (copies, local, outer, path) in [
            (4., "", "X1 d g b cell m=4", "x1.m1"),
            (
                6.,
                "",
                ".subckt pair d g b\nX1 d g b cell m=2\n.ends\nX2 d g b pair m=3",
                "x2.x1.m1",
            ),
            (
                6.,
                if model == "psp103" { "mult=2" } else { "m=2" },
                "X1 d g b cell m=3",
                "x1.m1",
            ),
        ] {
            let body = format!(".subckt cell d g b\n{mos} {local}\n.ends\n{outer}");
            let (width, parallel) = grid(&body, path);
            assert_eq!(width, w * copies, "{model} {body}");
            assert_eq!(single.len(), parallel.len());
            for (a, b) in single
                .as_chunks::<9>()
                .0
                .iter()
                .zip(parallel.as_chunks::<9>().0)
            {
                for j in [0, 1, 2, 3, 7, 8] {
                    let expected = if j < 4 { a[j] * copies } else { a[j] };
                    assert!(
                        (b[j] - expected).abs() <= 1e-8 * expected.abs(),
                        "{model} {body} field {j}: {} vs {expected}",
                        b[j]
                    );
                }
            }
        }
    }
}

#[test]
fn native_luts_preserve_polarity_and_scale_parallel_devices() {
    let root = osdi_dir::osdi_dir().join("osdi");
    for (model, level) in [
        ("bsim4_ecl", "54"),
        ("psp103", "103.6"),
        ("bsimbulk", "77"),
        ("bsimsoi", "70"),
    ] {
        let lib = root.join(format!("{model}.osdi"));
        if !model_available(&lib) {
            continue;
        }
        for (kind, body, sweep) in [
            ("nmos", "0 b", "1.1 1.2 0.1 VD -0.4 0.4 0.8"),
            ("pmos", "b 0", "-1.1 -1.2 -0.1 VD 0.4 -0.4 -0.8"),
        ] {
            let deck = format!(
                "native {model} {kind}
pre_osdi \"{}\"
.param len=1u body=0
VD d 0 0
VG g 0 0
VB {body} {{body}}
.model dut {kind} level={level}
M1 d g 0 b dut w=3u l={{len}} m=1
.dc VG {sweep}
.end",
                lib.display()
            );
            let (w, single) = numpy_grid(&deck);
            let (wm, parallel) = numpy_grid(&deck.replace("m=1", "m=2"));
            assert_eq!((w, wm), (3., 6.));
            assert_eq!(single.len(), 16 * 9);
            assert_eq!(single.len(), parallel.len());
            for (i, (a, b)) in single
                .as_chunks::<9>()
                .0
                .iter()
                .zip(parallel.as_chunks::<9>().0)
                .enumerate()
            {
                let context = format!("{model} {kind} sample {i}");
                let reverse = (i / 4) % 2 == 0;
                assert_eq!(a[0].is_sign_negative(), reverse, "{context}");
                assert!(a[4] > 0. && a[4] == a[5] && a[6] > 0., "{context}");
                for j in 0..4 {
                    let expected = 2. * a[j];
                    assert!(
                        (b[j] - expected).abs() <= 1e-9 * expected.abs(),
                        "{context} field {j}: {} vs {expected}",
                        b[j]
                    );
                }
                assert_eq!(b[7], b[0] / wm);
            }
        }
    }
}

#[test]
fn matlab_struct_name_uses_a_valid_identifier() {
    let f = Fixture::new(MOS);
    for (file, name) in [
        ("nch-1.mat", "nch_1"),
        ("1st.mat", "x1st"),
        ("end.mat", "xend"),
    ] {
        export(&f, file, "1", "M1");
        let mat = f.bytes(file);
        let mut record = element(&mut &mat[128..], 14);
        header(&mut record, 2, &[1, 1], name);
    }
}

#[test]
fn mat5_elements_and_fortran_order_match_numpy() {
    let f = Fixture::new(MOS);
    export(&f, "nch.mat", "1", "M1");
    let mat = f.bytes("nch.mat");
    for t in ["4", "8", "12", "20"] {
        export(&f, "nch.mat", t, "M1");
        assert_eq!(mat, f.bytes("nch.mat"));
    }
    export(&f, "nch.npy", "1", "M1");
    let np = f.bytes("nch.npy");
    assert_eq!(&np[..8], b"\x93NUMPY\x01\x00");
    let raw = numbers(&np[10 + u16::from_le_bytes([np[8], np[9]]) as usize..]);
    assert_eq!(raw.len(), 24 * 9);
    assert_eq!(
        parse(&String::from_utf8(f.bytes("nch.axes.json")).unwrap())["W"].number(),
        2.
    );
    assert_eq!(&mat[116..128], b"\0\0\0\0\0\0\0\0\0\x01IM");
    let mut body = &mat[128..];
    let mut record = element(&mut body, 14);
    assert!(body.is_empty());
    header(&mut record, 2, &[1, 1], "nch");
    assert_eq!(&record[..8], &[5, 0, 4, 0, 32, 0, 0, 0]);
    record = &record[8..];
    let names = element(&mut record, 1);
    let expected = [
        "INFO", "CORNER", "TEMP", "NFING", "W", "L", "VGS", "VDS", "VSB", "ID", "GM", "GDS", "CGG",
        "VT", "VTH", "VDSAT", "JD", "FT",
    ];
    assert_eq!(names.len(), 32 * expected.len());
    for (i, key) in expected.iter().enumerate() {
        let mut name = [0u8; 32];
        name[..key.len()].copy_from_slice(key.as_bytes());
        assert_eq!(&names[32 * i..32 * i + 32], name);
        let mut field = element(&mut record, 14);
        if i < 2 {
            let n = word(&field[28..]);
            header(&mut field, 4, &[1, n], "");
            assert_eq!(element(&mut field, 4).len(), n * 2);
        } else {
            let dims: &[usize] = match i {
                2..=4 => &[1, 1],
                6 => &[1, 3],
                5 | 7 | 8 => &[1, 2],
                _ => &[2, 3, 2, 2],
            };
            header(&mut field, 6, dims, "");
            let values = numbers(element(&mut field, 9));
            assert_eq!(values.len(), dims.iter().product::<usize>());
            match i {
                2 => assert_eq!(values, [300.15]),
                5 => assert_eq!(values, [0.5, 1.]),
                8 => assert_eq!(values, [0., 0.2]),
                9.. => {
                    for (j, v) in values.iter().enumerate() {
                        assert_eq!(v.to_bits(), raw[j * 9 + i - 9].to_bits())
                    }
                }
                _ => (),
            }
        }
        assert!(field.is_empty());
    }
    assert!(record.is_empty());
    for row in raw.as_chunks::<9>().0 {
        assert_eq!(row[8], row[1] / (std::f64::consts::TAU * row[3]));
        assert_eq!(row[7], row[0] / 2.);
    }
    assert!(raw[0] > raw[9] && raw[18] > raw[0]);
}
#[test]
fn reject_singleton_before_publication() {
    let f = Fixture::new(MOS);
    f.run(
        &[
            "dc",
            "--gm-id",
            "--netlist",
            "test.sp",
            "--set",
            "len=500n,1u",
            "--set",
            "body=0",
            "--lut-axes",
            "len,vg,vd,body",
            "-o",
            "n.mat",
        ],
        2,
    );
    assert!(!f.0.join("n.mat").exists());
}
#[test]
fn xf_ratios_and_exact_cancellation() {
    let f=Fixture::new("xf\nVp p 0 0\nVn n 0 0\nVdd dd 0 0\nE1 a 0 p n 10\nE2 out a dd 0 0.1\n.xf V(out) lin 2 0 1k\n.end");
    let run = |flag, drivers| {
        parse(&f.run(
            &[
                "ac",
                "--xf",
                "--netlist",
                "test.sp",
                flag,
                drivers,
                "--json",
            ],
            0,
        ))
    };
    let ps = run("--psrr", "Vdd,Vp,Vn");
    assert_eq!(ps["summary"]["psrr"].array()[0]["dc_db"].number(), 40.);
    let cm = run("--cmrr", "Vp,Vn");
    assert!(matches!(
        cm["summary"]["cmrr"].array()[0]["worst_db"],
        Json::Null
    ));
}
#[test]
fn doublet_residue_and_tolerance() {
    let f = Fixture::new(
        "doublet\nV1 in 0 1\nR1 in out 1k\nC1 in out 1u\nR2 out 0 10k\n.pz V(out) V1\n.end",
    );
    let run = |tol| {
        parse(&f.run(
            &[
                "ac",
                "--pz",
                "--netlist",
                "test.sp",
                "--doublet-tol",
                tol,
                "--json",
            ],
            0,
        ))
    };
    let doc = run("0.2");
    let pair = &doc["summary"]["doublets"].array()[0]["pairs"].array()[0];
    assert!((pair["separation"].number() - 1. / 11.).abs() < 1e-13);
    assert!((pair["relative_step_residue"].number() - 0.1).abs() < 1e-13);
    assert!(run("0.08")["summary"]["doublets"].array()[0]["pairs"]
        .array()
        .is_empty());
}

#[test]
fn pmos_corner_files_are_positive_and_published_only_after_validation() {
    let f = Fixture::new(
        &MOS.replace("nmos level=1 vto=0.55", "pmos level=1 vto=-0.55")
            .replace("VB 0 b", "VB b 0")
            .replace(
                "0.6 1.2 0.3 VD 0.4 0.8 0.4",
                "-0.6 -1.2 -0.3 VD -0.4 -0.8 -0.4",
            ),
    );
    let cmd = [
        "dc",
        "--gm-id",
        "--netlist",
        "test.sp",
        "--set",
        "len=500n,1u",
        "--set",
        "body=0,0.2",
        "--lut-axes",
        "len,vg,vd,body",
        "--corner",
        "tt=tt.sp",
        "--corner",
        "ss=ss.sp",
        "-o",
        "pch.npy",
    ];
    std::fs::write(f.0.join("tt.sp"), "* typical\n").unwrap();
    f.run(&cmd, 3);
    assert!(!f.0.join("pch.npy").exists());
    std::fs::write(f.0.join("ss.sp"), "* slow\n").unwrap();
    f.run(&cmd, 0);
    let bytes = f.bytes("pch_ss.npy");
    assert_eq!(bytes, f.bytes("pch.npy"));
    let start = 10 + u16::from_le_bytes([bytes[8], bytes[9]]) as usize;
    assert!(numbers(&bytes[start..])
        .iter()
        .all(|v| v.is_finite() && *v >= 0.));
    let meta = parse(&String::from_utf8(f.bytes("pch_ss.axes.json")).unwrap());
    assert_eq!(meta["CORNER"].string(), "ss");
    assert_eq!(meta["VGS"].array()[0].number(), 0.6);
}

#[test]
fn issue_2183_bsim4_gate_resistance_preserves_terminal_cgg_and_ft() {
    let lib = osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !model_available(&lib) {
        return;
    }
    for mode in 0..=3 {
        let f = Fixture::new(&format!(
            r#"BSIM4 gate capacitance
pre_osdi "{}"
.param len=0.2u body=0
VD d 0 1
VG g 0 0.8 AC 1
VB 0 b {{body}}
.model n nmos level=54 vth0=.45 toxe=4n cgso=3e-10 cgdo=3e-10 cgbo=1e-11 rgatemod={mode} rshg=10
M1 d g 0 b n w=10u l={{len}} m=2
.dc VG 0.8 0.9 0.1 VD 1 1.5 0.5
.end"#,
            lib.display()
        ));
        let grid = checked_grid(&f, "m1", "len=0.2u,1u");
        let info = parse(&checked_output(&f, &["op", "test.sp", "--info", "oppoint"]));
        let row = &info["rows"].array()[0];
        let ac = gate_input(&f).1;
        assert!((ac / 39.908e-15 - 1.).abs() < 1e-4);
        for cgg in [grid[3], row["cgg_F"].number()] {
            assert!((cgg / ac - 1.).abs() < 1e-8, "rgatemod={mode}");
        }
        assert!((grid[8] / row["ft"].number() - 1.).abs() < 1e-10);
        for args in [
            &["op", "test.sp"][..],
            &["dc", "--gm-id", "--netlist", "test.sp"],
        ] {
            let csv = checked_output(&f, args);
            let mut lines = csv.lines();
            let col = lines
                .next()
                .unwrap()
                .split(',')
                .position(|k| k == "cgg_F")
                .unwrap();
            let cgg: f64 = lines
                .next()
                .unwrap()
                .split(',')
                .nth(col)
                .unwrap()
                .parse()
                .unwrap();
            assert!((cgg / ac - 1.).abs() < 1e-8, "{csv}");
        }
    }
}
