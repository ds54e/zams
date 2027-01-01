//! Exercise the binary's deck loader and OP/DC writer with real solver biases.
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
    process::Command,
};
use zams_cli::test_support::{analysis, deck, Result, Scratch};

#[path = "../../zams-osdi/tests/support/bsim4_ecl.rs"]
mod bsim4;
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;

#[test]
fn cli_osdi_duplicate_providers_name_both_paths_before_binding() -> Result<()> {
    let dir = native::build_dir();
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_compat.c");
    for (file, stride) in [
        ("first.osdi", "-DSTRIDE=352"),
        ("second.osdi", "-DSTRIDE=360"),
    ] {
        native::compile(&source, &dir.join(file), &["-DMINOR=4", stride]);
    }
    fs::write(
        dir.join("bias.sp"),
        "collision\n.model r1 resistor\nN1 d 0 r1\nVd d 0 1\n.end\n",
    )?;
    for args in [["op", "bias.sp"], ["pdk", "inspect"]] {
        let run = |last: &str| {
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&dir)
                .args(args)
                .args(["--osdi", "first.osdi", "--osdi", last])
                .output()
        };
        let same = run("./first.osdi")?;
        assert!(same.status.success(), "{same:?}");
        let other = run("./first.osdi,second.osdi")?;
        assert!(!other.status.success());
        let stderr = String::from_utf8(other.stderr)?;
        let (_, diagnostic) = stderr
            .split_once("duplicate OSDI descriptor")
            .unwrap_or_else(|| panic!("{stderr}"));
        assert!(
            diagnostic.contains("resistor")
                && diagnostic.contains("first.osdi")
                && diagnostic.contains("second.osdi"),
            "{diagnostic}"
        );
    }
    Ok(())
}

#[test]
fn cli_osdi_sg13g2_mixed_corner_cards_if_present() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    let models = root.join("pdk_models/ihp-sg13g2-models/models");
    let libs = ["psp103", "r3_cmc", "mosvar", "vbic_1p3"]
        .map(|name| root.join("osdi").join(format!("{name}.osdi")));
    let corners = [
        ("MOSlv", "mos_tt"),
        ("RES", "res_typ"),
        ("MOShv", "mos_tt"),
        ("HBT", "hbt_typ"),
    ];
    let mut deck = String::from("* SG13G2 mixed bias\n");
    for (name, corner) in corners {
        let path = models.join(format!("corner{name}.lib"));
        if !path.is_file() {
            eprintln!("Skipping mixed SG13G2 corners, missing {}", path.display());
            return Ok(());
        }
        deck.push_str(&format!(
            ".lib \"{}\" {corner}\n",
            zams_api::clean_canonicalize(&path)?.display()
        ));
    }
    if let Some(path) = libs.iter().find(|p| !p.is_file()) {
        eprintln!("Skipping mixed SG13G2 corners, missing {}", path.display());
        return Ok(());
    }
    deck.push_str(
        "Vd d 0 1
Vg g 0 0.8
Xn d g 0 0 sg13_lv_nmos l=340n w=1u
Xp 0 g d d sg13_lv_pmos l=340n w=1u
Xr d 0 0 rsil l=2u w=500n
Xv d 0 g 0 sg13_hv_svaricap l=600n w=4u
Xq d g 0 0 npn13G2
.model shorthand PsP103 type=1
Nprobe d g 0 0 shorthand w=1u l=340n
.op
.end\n",
    );
    let dir = Scratch::new()?;
    fs::write(dir.0.join("bias.sp"), deck)?;
    let paths = libs
        .iter()
        .map(|p| zams_api::clean_canonicalize(p).map(|p| p.display().to_string()))
        .collect::<std::io::Result<Vec<_>>>()?;
    let run = |args: &[String]| -> Result<String> {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&dir.0).args(["op", "bias.sp", "--op-info"]);
        for group in args {
            cmd.arg("--osdi").arg(group);
        }
        let output = cmd.output()?;
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        Ok(String::from_utf8(output.stdout)?)
    };
    let repeated = run(&paths)?;
    let reverse = paths.into_iter().rev().collect::<Vec<_>>().join(",");
    assert_eq!(repeated, run(&[reverse])?);
    for (name, count) in [
        ("PSP103VA", 3),
        ("r3_cmc", 1),
        ("mosvar", 2),
        ("vbic13_4t", 1),
    ] {
        assert_eq!(
            repeated.matches(&format!("\"{name}\",\"0.4\",")).count(),
            count,
            "{repeated}"
        );
    }
    Ok(())
}

mod op_dc_raw {
    use super::*;
    use std::io::BufRead;

    #[derive(Debug, PartialEq)]
    struct Plot {
        name: String,
        variables: Vec<(String, String)>,
        rows: Vec<Vec<u64>>,
    }

    fn decode(mut data: &[u8]) -> Plot {
        let mut line = || {
            let mut text = String::new();
            data.read_line(&mut text).unwrap();
            assert_eq!(text.pop(), Some('\n'));
            text
        };
        for key in ["Title: ", "Date: ", "Command: "] {
            assert!(line().starts_with(key));
        }
        let name = line().strip_prefix("Plotname: ").unwrap().to_owned();
        assert_eq!(line(), "Flags: real");
        let width: usize = line()
            .strip_prefix("No. Variables: ")
            .unwrap()
            .parse()
            .unwrap();
        let count: usize = line()
            .strip_prefix("No. Points: ")
            .unwrap()
            .trim()
            .parse()
            .unwrap();
        assert_eq!(line(), "Variables:");
        let mut variables = Vec::new();
        let mut seen = BTreeSet::new();
        for i in 0..width {
            let entry = line();
            let fields = entry.split_whitespace().collect::<Vec<_>>();
            assert_eq!(fields.len(), 3);
            assert_eq!(fields[0], i.to_string());
            assert_eq!(fields[1], fields[1].to_ascii_lowercase());
            assert!(seen.insert(fields[1].to_owned()));
            variables.push((fields[1].to_owned(), fields[2].to_owned()));
        }
        let rows = match line().as_str() {
            "Binary:" => {
                assert_eq!(data.len(), 8 * width * count);
                data.chunks_exact(width * 8)
                    .map(|row| {
                        row.as_chunks::<8>()
                            .0
                            .iter()
                            .copied()
                            .map(u64::from_le_bytes)
                            .collect()
                    })
                    .collect()
            }
            "Values:" => {
                let mut lines = std::str::from_utf8(data).unwrap().lines();
                let mut rows = Vec::new();
                for i in 0..count {
                    let mut row = Vec::new();
                    for j in 0..width {
                        let (index, value) = lines.next().unwrap().split_once('\t').unwrap();
                        assert_eq!(index, if j == 0 { i.to_string() } else { String::new() });
                        row.push(value.parse::<f64>().unwrap().to_bits());
                    }
                    assert_eq!(lines.next(), Some(""));
                    rows.push(row);
                }
                assert_eq!(lines.next(), None);
                rows
            }
            other => panic!("unexpected RAW section {other}"),
        };
        Plot {
            name,
            variables,
            rows,
        }
    }

    fn run(
        deck: &str,
        library: Option<&Path>,
        command: &str,
        probes: Option<&str>,
    ) -> Result<Plot> {
        let scratch = Scratch::new()?;
        let input = scratch.0.join("bias.sp");
        let path = scratch.0.join("bias.raw");
        fs::write(&input, deck)?;
        let mut flags = BTreeMap::from([("--raw-out".into(), path.display().to_string())]);
        if let Some(lib) = library {
            flags.insert("--osdi".into(), lib.display().to_string());
        }
        if let Some(probes) = probes {
            flags.insert("--probe".into(), probes.to_owned());
        }
        let mut solve = |workers, ascii| -> Result<Plot> {
            if ascii {
                let destination = flags.remove("--raw-out").unwrap();
                flags.insert("-o".into(), destination);
                flags.insert("--raw-ascii".into(), String::new());
            }
            let deck = deck::load_deck(&input, &flags)?;
            analysis::op::write_raw(
                deck,
                command,
                &flags,
                &mut analysis::Table::default(),
                workers,
            )?;
            Ok(decode(&fs::read(&path)?))
        };
        let binary = solve(1, false)?;
        assert_eq!(binary, solve(4, false)?, "1T vs 4T must be 0 ULP");
        assert_eq!(binary, solve(4, true)?, "ASCII must round-trip every bit");
        Ok(binary)
    }

    fn cli_dc(deck: &str, library: Option<&Path>) -> Result<Plot> {
        let dir = Scratch::new()?;
        fs::write(dir.0.join("bias.sp"), deck)?;
        let solve = |workers| -> Result<Plot> {
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
            cmd.current_dir(&dir.0)
                .args(["dc", "--netlist", "bias.sp", "--threads", workers]);
            if !deck.contains(".control") {
                cmd.args(["--raw-out", "bias.raw"]);
            }
            if let Some(lib) = library {
                cmd.arg("--osdi").arg(lib);
            }
            let output = cmd.output()?;
            assert!(output.status.success(), "{output:?}");
            Ok(decode(&fs::read(dir.0.join("bias.raw"))?))
        };
        let plot = solve("1")?;
        assert_eq!(plot, solve("4")?);
        Ok(plot)
    }

    fn column(plot: &Plot, name: &str, unit: &str) -> usize {
        plot.variables
            .iter()
            .position(|(label, kind)| label == name && kind == unit)
            .unwrap_or_else(|| panic!("missing {name} {unit} in {:?}", plot.variables))
    }

    const DIVIDER: &str = "Divider
V1 IN 0 2
R1 IN OUT 1k
R2 OUT 0 1k
I2 OUT 0 0
.dc V1 0 2 1 I2 0 1m 1m
.end";

    #[test]
    fn original_op_and_nested_dc_preserve_scale_order_and_branch_alias() -> Result<()> {
        let probes = Some("V(OUT),V1#BRANCH");
        let op = run(DIVIDER, None, "op", probes)?;
        assert_eq!(op.name, "Operating Point");
        assert_eq!(column(&op, "v(out)", "voltage"), 0);
        assert_eq!(column(&op, "i(v1)", "current"), 1);
        assert_eq!(op.rows, [[1f64.to_bits(), (-0.001f64).to_bits()]]);
        let dc = run(DIVIDER, None, "dc", probes)?;
        let control = DIVIDER.replace(
            ".end",
            ".control\nrun\nwrite bias.raw V(OUT) V1#BRANCH\n.endc\n.end",
        );
        assert_eq!(dc, cli_dc(&control, None)?);
        assert_eq!(dc.name, "DC transfer characteristic");
        assert_eq!(column(&dc, "v(v-sweep)", "voltage"), 0);
        assert_eq!(column(&dc, "i(i-outer)", "current"), 1);
        assert_eq!(&dc.variables[2..], op.variables);
        assert_eq!(dc.rows.len(), 6);
        for (i, row) in dc.rows.iter().enumerate() {
            let v = (i % 3) as f64;
            let current = (i / 3) as f64 * 0.001;
            assert_eq!(&row[..2], &[v.to_bits(), current.to_bits()]);
            let out = (v - 1000. * current) / 2.;
            assert!((f64::from_bits(row[2]) - out).abs() < 1e-12);
            assert!((f64::from_bits(row[3]) - (out - v) / 1000.).abs() < 1e-15);
        }
        Ok(())
    }

    #[test]
    fn failed_selection_preserves_previous_plot() -> Result<()> {
        let scratch = Scratch::new()?;
        let input = scratch.0.join("bias.sp");
        let path = scratch.0.join("bias.raw");
        fs::write(&input, DIVIDER)?;
        fs::write(&path, "previous")?;
        for probes in ["V1#branch,I(V1)", "@missing[ids]"] {
            let flags = BTreeMap::from([
                ("--raw-out".into(), path.display().to_string()),
                ("--probe".into(), probes.into()),
            ]);
            let deck = deck::load_deck(&input, &flags)?;
            assert!(analysis::op::write_raw(
                deck,
                "dc",
                &flags,
                &mut analysis::Table::default(),
                1
            )
            .is_err());
            assert_eq!(fs::read(&path)?, b"previous");
        }
        Ok(())
    }

    #[test]
    fn psp103_channel_and_terminal_currents_are_sampled_independently() -> Result<()> {
        let root = osdi_dir::osdi_dir();
        let lib = root.join("osdi/psp103.osdi");
        let model = root.join("decks/ihp_sg13g2_lv_flat.mod");
        if !lib.is_file() || !model.is_file() {
            return Ok(());
        }
        // The flat IHP card enables gate leakage and impact ionization.
        // In the ideal model both currents can be identical at every bias.
        let deck = &format!(
            r#"PSP
V1 d 0 0.8
VG g 0 0.9
.include "{}"
N1 d g 0 0 sg13g2_lv_nmos_psp w=1u l=130n
.dc VG list 0.3 0.9 1.2 0.9
.end"#,
            model.display()
        );
        let probes = "V1#branch,@N1[IDS],I(@N1[IDE]),@N1[VDSS],@N1[GM],@N1[GDS],@N1[CGG],@N1[CGDOL],@N1[CGSOL]";
        let plot = run(deck, Some(&lib), "dc", Some(probes))?;
        assert_eq!(column(&plot, "v(v-sweep)", "voltage"), 0);
        let branch = column(&plot, "i(v1)", "current");
        let ids = column(&plot, "i(@n1[ids])", "current");
        let ide = column(&plot, "i(@n1[ide])", "current");
        column(&plot, "v(@n1[vdss])", "voltage");
        for param in ["gm", "gds"] {
            column(&plot, &format!("@n1[{param}]"), "conductance");
        }
        for param in ["cgg", "cgdol", "cgsol"] {
            column(&plot, &format!("@n1[{param}]"), "capacitance");
        }
        assert_eq!(plot.rows.len(), 4);
        assert!(plot.rows.iter().any(|row| row[ids] != row[ide]), "{plot:?}");
        assert_ne!(plot.rows[0][ids], plot.rows[2][ids]);
        for (row, bias) in plot.rows.iter().zip([0.3_f64, 0.9, 1.2, 0.9]) {
            assert_eq!(row[0], bias.to_bits());
            assert!((f64::from_bits(row[branch]) + f64::from_bits(row[ide])).abs() < 1e-12);
        }
        let control = deck.replace(
            ".end",
            &format!(
                ".control\nrun\nwrite bias.raw {}\n.endc\n.end",
                probes.replace(',', " ")
            ),
        );
        assert_eq!(plot, cli_dc(&control, Some(&lib))?);
        let cli = cli_dc(deck, Some(&lib))?;
        for param in ["i(@n1[ids])", "i(@n1[ide])"] {
            let direct = column(&plot, param, "current");
            let streamed = column(&cli, param, "current");
            assert_eq!(plot.rows.len(), cli.rows.len());
            for (expected, actual) in plot.rows.iter().zip(&cli.rows) {
                assert_eq!(expected[direct], actual[streamed]);
            }
        }
        let op = run(deck, Some(&lib), "op", None)?;
        assert_eq!(
            op,
            cli_dc(
                &deck.replace(".dc VG list 0.3 0.9 1.2 0.9", ".op"),
                Some(&lib)
            )?
        );
        let channel = column(&op, "i(@n1[ids])", "current");
        let terminal = column(&op, "i(@n1[ide])", "current");
        assert_eq!(op.rows[0][channel], plot.rows[1][ids]);
        assert_eq!(op.rows[0][terminal], plot.rows[1][ide]);
        Ok(())
    }

    #[test]
    fn hierarchical_psp103_opvars_keep_the_ngspice_device_prefix() -> Result<()> {
        let lib = osdi_dir::osdi_dir().join("osdi/psp103.osdi");
        if !lib.is_file() {
            return Ok(());
        }
        let deck = "Hierarchy
V1 d 0 0.8
VG g 0 0.9
.model dut PSP103VA
.subckt leaf d g
N1 d g 0 0 dut w=1u l=130n
.ends
XM1 d g leaf
.dc VG 0.5 1 0.5 V1 0.4 0.8 0.4
.end";
        let all = cli_dc(deck, Some(&lib))?;
        let gm = column(&all, "@n.xm1.n1[gm]", "conductance");
        let control = format!(
            "{}\n.control\nrun\nwrite bias.raw @N.XM1.N1[GM] V1#branch\n.endc\n.end",
            deck.trim_end_matches(".end")
        );
        let selected = cli_dc(&control, Some(&lib))?;
        assert_eq!(column(&selected, "@n.xm1.n1[gm]", "conductance"), 2);
        assert_eq!(column(&selected, "i(v1)", "current"), 3);
        assert_eq!(selected.rows.len(), 4);
        assert_ne!(selected.rows[0][2], selected.rows[1][2]);
        for (a, b) in all.rows.iter().zip(&selected.rows) {
            assert_eq!(a[gm], b[2]);
        }
        Ok(())
    }

    #[test]
    fn bsim4_native_pmos_signs_and_capacitances_follow_both_dc_axes() -> Result<()> {
        let root = osdi_dir::osdi_dir();
        if !root.join("tarballs/ngspice-47.tar.gz").is_file() {
            return Ok(());
        }
        let lib = bsim4::library().unwrap();
        let deck = "BSIM4
V1 d 0 -0.8
VG g 0 -1.2
VB b 0 0.15
.model dut bsim4_ecl type=-1 vth0=-0.55 k1=0.53 k2=-0.0186 cgso=2.3e-10 cgdo=1.1e-10 cgbo=0
N1 d g 0 b dut w=2u l=500n
.dc VG -0.6 -1.2 -0.3 V1 -0.4 -0.8 -0.4
.end";
        let plot = run(deck, Some(&lib), "dc", None)?;
        let cli = cli_dc(deck, Some(&lib))?;
        assert_eq!(cli, plot);
        let id = column(&plot, "i(@n1[id])", "current");
        let vgs = column(&plot, "v(@n1[vgs])", "voltage");
        let vds = column(&plot, "v(@n1[vds])", "voltage");
        let vbs = column(&plot, "v(@n1[vbs])", "voltage");
        column(&plot, "v(@n1[vth])", "voltage");
        column(&plot, "v(@n1[vdsat])", "voltage");
        let cgg = column(&plot, "@n1[cgg]", "capacitance");
        let cgdo = column(&plot, "@n1[cgdo]", "capacitance");
        let cgso = column(&plot, "@n1[cgso]", "capacitance");
        assert_eq!(plot.rows.len(), 6);
        assert!(!plot.variables.iter().any(|(name, _)| name.contains("ng_")));
        for row in &plot.rows {
            let v = |i: usize| f64::from_bits(row[i]);
            assert_eq!(v(vgs), -v(0));
            assert_eq!(v(vds), -v(1));
            assert_eq!(v(vbs), -0.15);
            assert!(v(id) > 0. && v(cgg) > 0. && v(cgso) > v(cgdo) && v(cgdo) > 0.);
        }
        assert_ne!(plot.rows[0][id], plot.rows[2][id]);
        Ok(())
    }
}
