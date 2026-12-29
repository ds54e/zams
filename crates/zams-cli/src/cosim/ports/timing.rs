//! Verilator timing controls in the preprocessed DPI compilation unit.
use super::{
    apply_edits, boundary, clocking_block_len, delay_value, hierarchy::Words, primitive_names,
    scope_header, sky130::fields, tokens, Result,
};
mod startup;

// Keep the original text between tokens, including separators in expressions
// and whitespace terminating escaped identifiers.
fn span<'a>(src: &'a str, words: &[&str]) -> &'a str {
    let first = words[0];
    let last = words[words.len() - 1];
    let offset = |s: &str| s.as_ptr() as usize - src.as_ptr() as usize;
    &src[offset(first)..offset(last) + last.len()]
}

const UNITS: [(&str, u64); 6] = [
    ("s", 1_000_000_000_000_000),
    ("ms", 1_000_000_000_000),
    ("us", 1_000_000_000),
    ("ns", 1_000_000),
    ("ps", 1_000),
    ("fs", 1),
];

fn unit_fs(unit: &str) -> Option<u64> {
    UNITS
        .into_iter()
        .find_map(|(name, fs)| (name == unit).then_some(fs))
}

fn time_label(fs: u64) -> String {
    let (name, scale) = UNITS.into_iter().find(|&(_, scale)| fs >= scale).unwrap();
    format!("{}{name}", fs / scale)
}

// Time declarations allow both 10ps and 10 ps. Keep the ratio exact even
// when the precision expressed in the module's units is a small fraction.
fn time_literal_fs(words: Words<'_>) -> Option<(u64, Words<'_>)> {
    let (&literal, rest) = words.split_first()?;
    let (number, unit, rest) = if let Some(i) = literal.find(char::is_alphabetic) {
        (&literal[..i], &literal[i..], rest)
    } else {
        let (&unit, rest) = rest.split_first()?;
        (literal, unit, rest)
    };
    let n = match number {
        "1" => 1,
        "10" => 10,
        "100" => 100,
        _ => return None,
    };
    Some((n * unit_fs(unit)?, rest))
}

// Converting 20.5ps to ns in the simulator can put it just below the tie.
// For steps coarser than 1fs every half-step is an integral number of fs.
fn round_literal(delay: &str, step: u64) -> Option<String> {
    if !delay.starts_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let (number, unit) = delay.split_at(delay.find(char::is_alphabetic)?);
    let places = unit_fs(unit)?.ilog10() as usize;
    let number = number.replace('_', "");
    let (whole, frac) = number.split_once('.').unwrap_or((&number, ""));
    if !frac.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    let frac = &frac[..frac.len().min(places)];
    let fs = format!("{whole}{frac:0<places$}").parse::<u128>().ok()?;
    let step = u128::from(step);
    let rounded = fs.checked_add(step / 2)? / step * step;
    Some(format!("{rounded}fs"))
}

#[derive(Clone, Copy, Default)]
struct Timescale<'a> {
    scope: &'a str,
    unit_fs: Option<u64>,
    precision_fs: Option<u64>,
}

impl Timescale<'_> {
    fn declare(&mut self, words: Words<'_>) {
        let Some((fs, rest)) = time_literal_fs(&words[1..]) else {
            return;
        };
        if words[0] == "timeprecision" {
            self.precision_fs = Some(fs);
        } else {
            self.unit_fs = Some(fs);
            if let ["/", step @ ..] = rest {
                self.precision_fs = time_literal_fs(step).map(|(fs, _)| fs);
            }
        }
    }

    fn scale(self) -> Result<Option<(u64, String)>> {
        let Some(step) = self.precision_fs.filter(|&fs| fs > 1) else {
            return Ok(None);
        };
        let Some(unit) = self.unit_fs else {
            // An absolute delay such as #1ns can have only a timeprecision.
            // Let the simulator express that step in its default unit.
            return Ok(Some((step, format!("(1.0 / {step}fs)"))));
        };
        if unit < step {
            return Err(format!(
                "{}: timeprecision {} is coarser than timeunit {}",
                self.scope,
                time_label(step),
                time_label(unit)
            )
            .into());
        }
        Ok(Some((step, format!("{}.0", unit / step))))
    }
}

// Split min:typ:max outside selects, package names and ?: expressions.
fn delay_parts(mut value: Words<'_>) -> impl Iterator<Item = Words<'_>> {
    std::iter::from_fn(move || {
        if value.is_empty() {
            return None;
        }
        let mut i = 0;
        let mut questions = 0;
        loop {
            i += boundary(&value[i..], &["?", ":"]);
            match &value[i..] {
                [":", ":", ..] => i += 1,
                ["?", ..] => questions += 1,
                [":", ..] if questions > 0 => questions -= 1,
                _ => break,
            }
            i += 1;
        }
        let part = &value[..i];
        value = value.get(i + 1..).unwrap_or_default();
        Some(part)
    })
}

fn visit_rounded_delays(words: &[&str], mut visit: impl FnMut(&[&str], u64, &str)) -> Result<()> {
    // Nested scopes inherit both settings from the enclosing scope.
    // Otherwise an active timescale precedes the compilation unit.
    let mut directive = None;
    let mut compilation_unit = Timescale {
        scope: "$unit",
        ..Timescale::default()
    };
    let primitives = primitive_names(words);
    let mut scopes = Vec::new();
    let mut tail = words;
    while let Some((&word, rest)) = tail.split_first() {
        if let Some(n) = clocking_block_len(tail) {
            tail = &tail[n..];
            continue;
        }
        let i = words.len() - tail.len();
        tail = rest;
        match word {
            "`" if rest.first() == Some(&"timescale") => {
                let mut scale = Timescale::default();
                scale.declare(rest);
                directive = Some(scale);
            }
            "`" if rest.first() == Some(&"resetall") => directive = None,
            "interface"
                if matches!(words[..i], [.., "virtual" | "(" | ","])
                    || rest.first() == Some(&"class") =>
            {
                continue;
            }
            "module" | "macromodule" | "package" | "interface" | "program" => {
                let inherited = scopes
                    .last()
                    .copied()
                    .or(directive)
                    .unwrap_or(compilation_unit);
                if let Some((scope, body)) = scope_header(rest) {
                    scopes.push(Timescale { scope, ..inherited });
                    tail = body;
                }
            }
            "endmodule" | "endpackage" | "endinterface" | "endprogram" => {
                scopes.pop();
            }
            "timeunit" | "timeprecision" => {
                scopes
                    .last_mut()
                    .unwrap_or(&mut compilation_unit)
                    .declare(&words[i..]);
            }
            "#" => {
                let Some(values) = delay_value(words, i, &primitives) else {
                    continue;
                };
                // Verilator 5.020 rounds to the finest precision anywhere
                // in the design (1fs for DPI). Round in the declaring scope
                // with a pure expression. A function call in a net delay
                // triggers an internal error in Verilator's V3Task pass.
                let Some((step, scale)) = scopes.last().unwrap_or(&compilation_unit).scale()?
                else {
                    continue;
                };
                // Each rise/fall delay can itself be a min:typ:max triplet.
                for value in fields(values) {
                    if matches!(value, ["1step"])
                        || matches!(value, [n] if n.bytes().all(|c| c.is_ascii_digit() || c == b'_'))
                    {
                        continue;
                    }
                    for part in delay_parts(value).filter(|p| !p.is_empty()) {
                        visit(part, step, &scale);
                    }
                }
            }
            _ => (),
        }
    }
    Ok(())
}

// Port inspection already sees active macros and includes. Use the same
// precision rules here so whole-unit delays can compile directly. A falling
// edge needs the generated harness to trace its connection to OPEN.
pub(super) fn needs_lowering(words: &[&str]) -> Result<bool> {
    if words.contains(&"negedge") {
        return Ok(true);
    }
    let mut needed = false;
    if words.contains(&"#") {
        // A source line directive can interrupt a delay expression.
        if words.windows(2).any(|w| w == ["`", "line"]) {
            return Ok(true);
        }
        visit_rounded_delays(words, |_, _, _| needed = true)?;
    }
    Ok(needed)
}

pub(in crate::cosim) fn lower(src: &str, harness: &str) -> Result<Option<String>> {
    // Include boundaries can fall inside a module or even an expression.
    // Keep the diagnostic lines in the source but out of the token walk.
    let mut words = tokens(src);
    let mut i = 0;
    let mut count = 0;
    while i < words.len() {
        if matches!(&words[i..], ["`", "line", _, _, _, ..]) {
            i += 5;
        } else {
            words[count] = words[i];
            count += 1;
            i += 1;
        }
    }
    words.truncate(count);
    let mut edits = Vec::new();
    visit_rounded_delays(&words, |part, step, scale| {
        let delay = span(src, part);
        let rounded = round_literal(delay, step)
            .unwrap_or_else(|| format!("($floor(({delay} ) * {scale} + 0.5) / {scale})"));
        edits.push((delay, rounded));
    })?;
    if words.contains(&"negedge") {
        startup::arm(src, &words, harness, &mut edits)?;
    }
    (!edits.is_empty())
        .then(|| apply_edits(src, edits))
        .transpose()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dpi_preprocessing_follows_delay_precision_and_falling_edges() -> Result<()> {
        let needs = |body: &str| {
            needs_lowering(&tokens(&format!(
                "`timescale 1ps/1ps\nmodule dut; {body} endmodule"
            )))
        };
        assert!(!needs("assign q = 1;")?);
        assert!(!needs("initial begin #10; #2 q = 1; end")?);
        assert!(!needs("timeprecision 1fs; initial #1.5 q = 1;")?);
        assert!(needs("initial #1.5 q = 1;")?);
        assert!(needs("initial #1500fs q = 1;")?);
        assert!(needs("always @(negedge rst_n) q <= 1;")?);
        assert!(needs("timeprecision 1ns; initial #1 q = 1;").is_err());
        Ok(())
    }

    #[test]
    fn follows_senses_through_assignments_and_child_connections() -> Result<()> {
        let src = r#"module harness; reg senses; top dut(.reset(senses)); endmodule
          module top(input reset);
            wire active;
            `line 1 "reset.svh" 1
            wire rst_n = active & 1'b1;
            `line 4 "dut.sv" 2
            assign active = reset;
            logic internal = 0, local_clk = 0;
            function f(input internal); return internal; endfunction
            task t(input local_clk); endtask
            always @(negedge internal or negedge local_clk) q <= 1;
            child ext(.rst_n), reg_clk(.rst_n(internal));
            child wildcard(.*);
          endmodule
          module child(rst_n);
            input rst_n;
            always_ff @(negedge rst_n) q <= 1;
          endmodule"#;
        let text = lower(src, "harness")?.unwrap();
        assert!(text.contains("negedge internal or negedge local_clk"));
        assert!(text.contains("negedge (__zams_arm_"));
        assert_eq!(text.matches("zams_dpi::before_open").count(), 2);
        assert!(text.contains("assign dut.ext.__zams_arm_"));
        assert!(text.contains("assign dut.wildcard.__zams_arm_"));
        assert_eq!(text.lines().count(), src.lines().count());
        Ok(())
    }

    #[test]
    fn generated_scopes_do_not_create_module_level_startup_paths() -> Result<()> {
        let src = "module harness; top dut(senses[0]); endmodule
          module top(input rst_n);
            generate
              for (genvar i = 0; i < 2; i++) begin : g
                child u(rst_n);
              end
            endgenerate
            if (1) begin : local_reset
              logic rst_n = 0;
              always @(negedge rst_n) q <= 1;
              child v(rst_n);
            end
            child direct(rst_n);
          endmodule
          module child(input rst_n); always @(negedge rst_n) q <= 1; endmodule";
        let text = lower(src, "harness")?.unwrap();
        assert_eq!(text.matches("zams_dpi::before_open").count(), 1);
        assert!(text.contains("assign dut.direct.__zams_arm_"));
        assert!(text.contains("always @(negedge rst_n) q <= 1;"));
        Ok(())
    }

    #[test]
    fn only_sense_driven_bits_arm_at_open() -> Result<()> {
        let src = "module harness; top dut(senses[0:0]); endmodule
          module top(input clk);
            wire [1:0] c;
            assign c[0] = clk;
            stage first(c[0], c[1]);
            stage second(c[1], div);
            wire alias0 = c[0], alias1 = c[1];
            always @(negedge alias0 or negedge alias1) q <= 1;
            always @(negedge c[1]) r <= 1;
          endmodule
          module stage(input clk, output reg q);
            always @(negedge clk) q <= ~q;
          endmodule";
        let text = lower(src, "harness")?.unwrap();
        assert_eq!(text.matches("zams_dpi::before_open").count(), 2);
        assert!(text.contains("assign dut.first.__zams_arm_"));
        assert!(text.contains("(alias0 )) or negedge alias1"));
        assert!(text.contains("negedge c[1]"));
        Ok(())
    }

    #[test]
    fn member_assignment_does_not_arm_a_local_clock() -> Result<()> {
        let src = "interface clocks; wire clk; endinterface
          module harness; top dut(senses[0]); endmodule
          module top(input clk_in);
            clocks bus();
            wire clk;
            assign bus.clk = clk_in;
            always @(negedge clk) q <= 1;
          endmodule";
        assert_eq!(lower(src, "harness")?, None);
        Ok(())
    }

    #[test]
    fn gated_and_delayed_edges_wait_for_transitions() -> Result<()> {
        let src = "module harness; top dut(senses[0], senses[1]); endmodule
          module top(input clk, rst_n);
            logic en_q = 0;
            wire gclk = clk & en_q;
            wire rst_d;
            assign #1 rst_d = rst_n;
            wire #(2) rst_late = rst_n;
            wire #1.5 rst_net;
            assign rst_net = rst_n;
            wand mixed;
            assign mixed = clk;
            assign mixed = en_q;
            always @(negedge gclk or negedge rst_d or negedge rst_late) q <= 1;
            always @(negedge mixed or negedge rst_net) s <= 1;
            always @(negedge (clk & en_q)) r <= 1;
            stage gated(clk & en_q);
          endmodule
          module stage(input clk); always @(negedge clk) q <= ~q; endmodule";
        assert_eq!(lower(src, "harness")?, None);
        Ok(())
    }

    fn rounded(value: &str, scale: &str) -> String {
        format!("($floor(({value} ) * {scale} + 0.5) / {scale})")
    }

    #[test]
    fn header_imports_preserve_parameters_and_body_delays() -> Result<()> {
        let src = "`timescale 1ns/1ps
          package p; endpackage
          module dut import p::*; #(parameter real D = 1.5) (output logic q); initial begin q = 0; #(D) q = 1; end endmodule";
        assert_eq!(
            lower(src, "harness")?.unwrap(),
            src.replace("#(D)", &format!("#({})", rounded("D", "1000.0")))
        );
        for (kind, end) in [
            ("module", "endmodule"),
            ("macromodule", "endmodule"),
            ("interface", "endinterface"),
            ("program", "endprogram"),
        ] {
            let src = format!(
                "`timescale 1ns/1ps\n{kind} automatic dut import p::*; import r::N; #(W = 8) (); {end}"
            );
            assert_eq!(lower(&src, "harness")?, None, "{src}");
        }
        Ok(())
    }

    #[test]
    fn absolute_time_literals_round_half_up_at_scope_precision() -> Result<()> {
        assert_eq!(round_literal("_20ps", 1000), None);
        let src = "`timescale 1ns/1ps
          module dut; initial begin #20.5ps q = 1; #20.499ps q = 0; #0.0205ns q = 1; end endmodule";
        assert_eq!(
            lower(src, "harness")?.unwrap(),
            src.replace("20.5ps", "21000fs")
                .replace("20.499ps", "20000fs")
                .replace("0.0205ns", "21000fs")
        );
        Ok(())
    }

    #[test]
    fn package_delay_and_clocking_skew() -> Result<()> {
        let src = "`timescale 1ps/1ps
          module dut;
            parameter T_SKEW = 1;
            clocking cb @(posedge clk);
              default input #1step output #0;
            endclocking
            clocking cb2 @(posedge clk);
              default input #1ns output #T_SKEW;
              input #0.5 data;
            endclocking
            default clocking cb;
            initial forever #my_pkg::T_HALF clk = ~clk;
          endmodule";
        assert_eq!(
            lower(src, "harness")?.unwrap(),
            src.replace("my_pkg::T_HALF", &rounded("my_pkg::T_HALF", "1.0"))
        );
        Ok(())
    }

    #[test]
    fn shorthand_parameter_overrides_are_not_delays() -> Result<()> {
        let src = "`timescale 1ps/1ps
          module foo #(parameter real D = 1.0) (output logic q); endmodule
          module dut;
            foo #2.5 u(q);
            and #1.5 g1(y, a, b);
            my_udp #1.5 g2(y2, a);
            my_udp #(1.5) g3(y3, a);
            initial #2.5 run();
            initial begin
              if (a) begin run(); end #2.5 run();
            end
          endmodule
          primitive my_udp(y, a); output y; input a; table 0:0; 1:1; endtable endprimitive";
        assert_eq!(
            lower(src, "harness")?.unwrap(),
            src.replace("1.5", &rounded("1.5", "1.0"))
                .replace("2.5 run()", &format!("{} run()", rounded("2.5", "1.0")))
        );
        Ok(())
    }

    #[test]
    fn rounds_min_typ_max_without_splitting_packages_or_conditionals() -> Result<()> {
        let src = "`timescale 1ps/1ps
          module dut;
            initial #(1:2:3) q = 1;
            assign #(1.2:pkg::T:3.4, sel ? d[2:0] : 0.5) y = x;
          endmodule";
        let text = lower(src, "harness")?.unwrap();
        let ps = |v| rounded(v, "1.0");
        assert_eq!(
            text,
            src.replace("1:2:3", &["1", "2", "3"].map(ps).join(":"))
                .replace(
                    "1.2:pkg::T:3.4",
                    &["1.2", "pkg::T", "3.4"].map(ps).join(":")
                )
                .replace("sel ? d[2:0] : 0.5", &ps("sel ? d[2:0] : 0.5"))
        );
        Ok(())
    }

    #[test]
    fn enclosing_precision_survives_nested_scopes_and_virtual_interfaces() -> Result<()> {
        let src = "`timescale 1ns/10ps
          timeprecision 100ps;
          module outer(interface bus, interface bus2);
            timeprecision 1ps;
            virtual interface bus vif;
            initial #1.1 a = 1;
            module nested;
              initial #2.2 b = 1;
            endmodule
            module fine;
              timeunit 1ns / 1fs;
              initial #3.3 c = 1;
            endmodule
            initial #4.4 d = 1;
          endmodule
          module sibling; initial #5.5 e = 1; endmodule
          `resetall
          module fallback; initial #6.6 f = 1; endmodule";
        let result = lower(src, "harness")?.unwrap();
        for (delay, scale) in [
            ("1.1", "1000.0"),
            ("2.2", "1000.0"),
            ("4.4", "1000.0"),
            ("5.5", "100.0"),
            ("6.6", "(1.0 / 100000fs)"),
        ] {
            assert!(result.contains(&rounded(delay, scale)), "{result}");
        }
        assert!(result.contains("#3.3 c"));
        Ok(())
    }

    #[test]
    fn rejects_precision_coarser_than_the_effective_time_unit() {
        for (scope, unit, precision) in [
            ("`timescale 1ps/1ns\nmodule dut;", "1ps", "1ns"),
            ("module dut; timeunit 10 ps / 100 ps;", "10ps", "100ps"),
            ("timeprecision 1ns; module dut; timeunit 1ps;", "1ps", "1ns"),
            (
                "`timescale 1ns/10ps\nmodule dut; timeunit 1ps;",
                "1ps",
                "10ps",
            ),
        ] {
            let src = format!("{scope} initial #1.5 q = 1; endmodule");
            let err = lower(&src, "harness").unwrap_err();
            assert_eq!(
                err.to_string(),
                format!("dut: timeprecision {precision} is coarser than timeunit {unit}"),
                "{src}"
            );
        }
    }
}
