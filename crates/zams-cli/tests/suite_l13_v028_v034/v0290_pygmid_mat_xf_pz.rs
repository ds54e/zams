#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/variation.rs"]
mod support;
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
fn export(f: &Fixture, file: &str, t: &str, instance: &str) {
    f.run(
        &[
            "dc",
            "--gm-id",
            "--netlist",
            "test.sp",
            "--set",
            "len=1u,500n",
            "--set",
            "body=0.2,0",
            "--instance",
            instance,
            "--lut-axes",
            "L=len,VGS=VG,VDS=VD,VSB=body",
            "--threads",
            t,
            "-o",
            file,
        ],
        0,
    );
}

fn numpy_grid(deck: &str) -> (f64, Vec<f64>) {
    instance_grid(deck, "M1")
}

fn instance_grid(deck: &str, instance: &str) -> (f64, Vec<f64>) {
    let f = Fixture::new(deck);
    export(&f, "grid.npy", "1", instance);
    let meta = parse(&String::from_utf8(f.bytes("grid.axes.json")).unwrap());
    let np = f.bytes("grid.npy");
    let start = 10 + u16::from_le_bytes([np[8], np[9]]) as usize;
    (meta["W"].number(), numbers(&np[start..]))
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
        } else if lib.is_file() {
            format!("pre_osdi \"{}\"", lib.display())
        } else {
            assert_ne!(
                std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref(),
                Ok("1")
            );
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
        if !lib.is_file() {
            assert_ne!(
                std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref(),
                Ok("1"),
                "missing {}",
                lib.display()
            );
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
