//! Exercise the cosim front end through its command-line arguments, up to SV launch.
use crate::{cosim, Result, Scratch};
use std::{fs, path::Path};

fn project() -> Result<Scratch> {
    let dir = Scratch::new()?;
    fs::write(
        dir.0.join("dut.sp"),
        "bus\nVdd vdd 0 1\nRload a 0 10\nRflag b 0 10\n.tran 1p 4p\n.end\n",
    )?;
    fs::write(
        dir.0.join("map.json"),
        r#"{"schema_version":3,"structure":{"ports":{"d2a_real":[{"port":"drive","node":"a","r_ohm":50}],
            "d2a":[{"port":"flag","node":"b"}]}}}"#,
    )?;
    Ok(dir)
}

fn diagnostic(dir: &Path) -> String {
    let args = [
        ("-f", "project.f"),
        ("--netlist", "dut.sp"),
        ("--connect", "map.json"),
        ("--wave-out", "out.zwf"),
        ("--event-log", "out.events"),
    ]
    .into_iter()
    .flat_map(|(flag, name)| [flag.to_owned(), dir.join(name).display().to_string()])
    .chain(
        [
            "--top",
            "dut",
            "--digital-backend",
            "icarus",
            "--digital-bin",
            "iverilog",
        ]
        .map(String::from),
    )
    .collect();
    cosim::run(args).unwrap_err().to_string()
}

#[test]
fn nested_filelist_folds_inherited_width_in_the_selected_module() -> Result<()> {
    let dir = project()?;
    let path = |name: &str| dir.0.join(name);
    fs::create_dir(path("rtl blocks"))?;
    fs::write(path("project.f"), "other.sv -f \"rtl blocks/design.f\"\r\n")?;
    fs::write(path("rtl blocks/design.f"), "\"top #1.sv\" // ignored.sv")?;
    fs::write(
        path("other.sv"),
        "module other #(parameter N=64)(output [N-1:0] drive); endmodule",
    )?;
    fs::write(
        path("rtl blocks/top #1.sv"),
        "module dut #(parameter integer signed N=63)
         (output wire [N-1:0] unused, drive, output flag); endmodule",
    )?;
    assert_eq!(
        diagnostic(&dir.0),
        "COSIM-WIDTH: dut.drive is 63 bits, expected 64 for d2a_real"
    );
    Ok(())
}

#[cfg(unix)]
#[test]
fn repeated_filelists_expand_in_place_with_relative_includes_and_quoted_sources() -> Result<()> {
    let dir = project()?;
    let base = &dir.0;
    fs::create_dir_all(base.join("rtl/local headers"))?;
    fs::write(
        base.join("project.f"),
        "-f rtl/lib.f\r\n-DWIDTH=9 middle.sv # ignored.sv\r\n-f rtl/lib.f",
    )?;
    fs::write(
        base.join("rtl/lib.f"),
        r#"-I"local headers" -DWIDTH=7 "a #1.sv" // ignored.sv"#,
    )?;
    // Only the sequence a, middle, a includes the DUT. The second -f must
    // also restore WIDTH after the intervening definition in project.f.
    fs::write(
        base.join("rtl/a #1.sv"),
        r#"`ifdef MIDDLE
`include "dut.svh"
`else
`define FIRST
`endif
"#,
    )?;
    fs::write(
        base.join("middle.sv"),
        "`ifdef FIRST\n`define MIDDLE\n`endif\n",
    )?;
    fs::write(
        base.join("rtl/local headers/dut.svh"),
        "module dut #(parameter N=`WIDTH)(output [N-1:0] drive); endmodule\n",
    )?;
    assert_eq!(
        diagnostic(base),
        "COSIM-WIDTH: dut.drive is 7 bits, expected 64 for d2a_real"
    );
    Ok(())
}

#[test]
fn filelist_reports_nested_operand_errors_and_indirect_cycles_at_both_sites() -> Result<()> {
    let dir = project()?;
    fs::write(dir.0.join("project.f"), "# project\n-f child.f")?;
    for (entry, reason) in [
        ("-f ./project.f", "recursive"),
        ("-f -Iinc", "missing operand for -f"),
        ("+incdir+inc++vendor", "empty +incdir+ path"),
        ("+define+OK+BAD-NAME=1", "expected a simple SV identifier"),
        ("\"top.sv", "unterminated quote"),
    ] {
        fs::write(dir.0.join("child.f"), format!("// child\n\n{entry}"))?;
        let err = diagnostic(&dir.0);
        assert!(err.contains("project.f:2:"), "{entry}: {err}");
        assert!(
            err.contains(&format!("child.f:3: {reason}")),
            "{entry}: {err}"
        );
    }
    Ok(())
}

#[test]
fn packed_width_handles_decimal_bounds_and_defers_unresolved_defaults() -> Result<()> {
    let dir = project()?;
    fs::write(dir.0.join("project.f"), "dut.sv")?;
    let max = usize::MAX.to_string();
    for (value, width) in [
        ("1", Some(1)),
        ("63", Some(63)),
        ("64", Some(64)),
        (max.as_str(), Some(usize::MAX)),
        (&format!("{max}0"), None),
        ("0", None),
        ("-1", None),
        ("8'h10", None),
        ("BASE + 1", None),
    ] {
        for range in ["[N - 1 : 0]", "[0:N-1]"] {
            let src = format!(
                "module dut #(parameter BASE = f(2, 3), parameter N = {value})
                 (output logic {range} drive); endmodule"
            );
            fs::write(dir.0.join("dut.sv"), &src)?;
            // Omit flag so matching and deferred widths reach the next check
            // without invoking a simulator.
            let expected = match width {
                Some(64) | None => "COSIM-DIRECTION: missing mapped port dut.flag".to_owned(),
                Some(n) => format!("COSIM-WIDTH: dut.drive is {n} bits, expected 64 for d2a_real"),
            };
            assert_eq!(diagnostic(&dir.0), expected, "{src}");
        }
    }
    Ok(())
}

#[test]
fn scalar_port_accepts_one_bit_and_defers_an_unknown_module_parameter() -> Result<()> {
    let dir = project()?;
    fs::write(dir.0.join("project.f"), "dut.sv")?;
    for (param, expected) in [
        ("N=1", "COSIM-DIRECTION: missing mapped port dut.drive"),
        ("M=2", "COSIM-DIRECTION: missing mapped port dut.drive"),
        ("N=2", "COSIM-WIDTH: dut.flag must be scalar for d2a"),
    ] {
        let src = format!(
            "module other #(parameter N=2)(output [N-1:0] flag); endmodule
             module dut #(parameter {param})(output [N-1:0] flag); endmodule"
        );
        fs::write(dir.0.join("dut.sv"), &src)?;
        assert_eq!(diagnostic(&dir.0), expected, "{param}");
    }
    Ok(())
}

#[cfg(unix)]
#[test]
fn nested_incdir_searches_in_order_and_folds_both_bus_bounds() -> Result<()> {
    let dir = project()?;
    let base = &dir.0;
    fs::create_dir_all(base.join("lists/rtl/local headers"))?;
    fs::create_dir(base.join("lists/rtl/vendor"))?;
    fs::write(base.join("project.f"), "-f lists/design.f\n")?;
    fs::write(base.join("lists/design.f"), "-f rtl/ports.f\n")?;
    fs::write(
        base.join("lists/rtl/ports.f"),
        "+incdir+\"local headers\"+vendor\n../../dut.sv\n",
    )?;
    fs::write(
        base.join("lists/rtl/local headers/high.svh"),
        "`define HIGH 72\n",
    )?;
    fs::write(base.join("lists/rtl/vendor/high.svh"), "`define HIGH 80\n")?;

    // The first directory wins for HIGH, while only the second supplies LOW.
    // LOW=9 spans indices 8 through 71. Omit flag to stop before SV launch.
    for range in ["[H-1:L-1]", "[L-1:H-1]"] {
        fs::write(
            base.join("dut.sv"),
            format!(
                "`include \"high.svh\"\n`include \"low.svh\"\n\
                 module dut #(parameter int unsigned H=`HIGH, L=`LOW)
                 (output wire {range} drive); endmodule\n"
            ),
        )?;
        for (low, expected) in [
            (9, "COSIM-DIRECTION: missing mapped port dut.flag"),
            (
                10,
                "COSIM-WIDTH: dut.drive is 63 bits, expected 64 for d2a_real",
            ),
        ] {
            fs::write(
                base.join("lists/rtl/vendor/low.svh"),
                format!("`define LOW {low}\n"),
            )?;
            assert_eq!(diagnostic(base), expected, "{range}, LOW={low}");
        }
    }
    Ok(())
}

#[test]
fn nested_library_option_reports_the_declaring_file_and_line() -> Result<()> {
    let dir = project()?;
    let base = &dir.0;
    fs::create_dir(base.join("rtl"))?;
    fs::write(base.join("project.f"), "# libraries\n-f rtl/library.f\n")?;
    fs::write(
        base.join("rtl/library.f"),
        "// cells\n\n-v \"std cells.v\"\n",
    )?;
    fs::write(base.join("rtl/std cells.v"), "module cell_buf; endmodule\n")?;
    let err = diagnostic(base);
    assert!(err.contains("project.f:2:"), "{err}");
    assert!(
        err.contains("library.f:3: unsupported filelist option \"-v\""),
        "{err}"
    );
    Ok(())
}
