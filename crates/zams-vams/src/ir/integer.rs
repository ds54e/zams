//! Integer arithmetic for the OpenVAF backend.

use super::BinaryOp;
use std::cell::{Cell, RefCell};
use std::collections::BTreeMap;
use std::fmt::Write as _;

// OpenVAF's power operator always returns real. Use integer temporaries for
// word arithmetic and real results to carry non-finite domain errors.
// Functions evaluate each operand once, even for nested powers. The '$i'
// suffix cannot occur in an escaped hierarchy component.
#[derive(Default)]
pub(crate) struct IntegerHelpers {
    prefix: String,
    powers: Cell<usize>,
    parameter_powers: Cell<usize>,
    stores: Cell<bool>,
    negation: Cell<bool>,
    shifts: RefCell<BTreeMap<String, &'static str>>,
    divisions: RefCell<BTreeMap<String, BinaryOp>>,
    word_ops: RefCell<BTreeMap<String, &'static str>>,
}

impl IntegerHelpers {
    pub fn new(prefix: &str) -> Self {
        Self {
            prefix: prefix.into(),
            ..Self::default()
        }
    }

    pub(super) fn power(
        &self,
        depth: usize,
        parameter_default: bool,
        base: &str,
        exponent: &str,
    ) -> String {
        let (powers, name) = if parameter_default {
            (&self.parameter_powers, "iparam_pow")
        } else {
            (&self.powers, "ipow")
        };
        powers.set(powers.get().max(depth + 1));
        format!("{}_${name}{depth}({base}, {exponent})", self.prefix)
    }

    pub(super) fn division(&self, depth: usize, op: BinaryOp, left: &str, right: &str) -> String {
        let kind = if op == BinaryOp::Div { "div" } else { "mod" };
        let name = format!("{}_$i{kind}{depth}", self.prefix);
        self.divisions.borrow_mut().insert(name.clone(), op);
        format!("{name}({left}, {right})")
    }

    pub(super) fn negate(&self, arg: &str) -> String {
        self.negation.set(true);
        format!("{}_$ineg({arg})", self.prefix)
    }

    pub(super) fn store(&self, rhs: &str) -> String {
        self.stores.set(true);
        format!("{}_$iint({rhs})", self.prefix)
    }

    pub(super) fn shift(
        &self,
        depth: usize,
        parameter_default: bool,
        op: BinaryOp,
        value: &str,
        count: &str,
    ) -> String {
        // OpenVAF only accepts << and >>. Mask the logical right shift and
        // shift the complement of negative words for explicit sign extension.
        let (name, body) = match op {
            BinaryOp::Shl | BinaryOp::Ashl => ("shl", "count >= 32 ? 0 : (value << bits)"),
            // Model setup lowers >> as a logical shift. The extra shift in
            // the analog mask crashes OpenVAF-Reloaded in this context.
            BinaryOp::Shr if parameter_default => {
                ("param_shr", "count >= 32 ? 0 : (value >> bits)")
            }
            BinaryOp::Shr => (
                "shr",
                "count >= 32 ? 0 : bits == 0 ? value :
        ((value >> bits) & (2147483647 >> ((bits - 1) & 31)))",
            ),
            BinaryOp::Ashr => (
                "ashr",
                "count >= 32 ? (value < 0 ? -1 : 0) :
        (value < 0 ? (((value ^~ 0) >> bits) ^~ 0) : (value >> bits))",
            ),
            _ => unreachable!(),
        };
        let name = format!("{}_$i{name}{depth}", self.prefix);
        let call = format!("{name}({value}, {count})");
        self.shifts.borrow_mut().insert(name, body);
        call
    }

    pub(super) fn word_op(&self, depth: usize, op: BinaryOp, x: &str, y: &str) -> String {
        let (name, sym) = match op {
            // Operate on signed integer words, never the real storage slots.
            BinaryOp::Add => ("add", "+"),
            BinaryOp::Sub => ("sub", "-"),
            BinaryOp::Mul => ("mul", "*"),
            BinaryOp::BitAnd => ("and", "&"),
            BinaryOp::BitOr => ("or", "|"),
            BinaryOp::BitXor => ("xor", "^"),
            BinaryOp::BitXnor => ("xnor", "^~"),
            _ => unreachable!(),
        };
        let name = format!("{}_$i{name}{depth}", self.prefix);
        self.word_ops.borrow_mut().insert(name.clone(), sym);
        format!("{name}({x}, {y})")
    }

    pub fn declarations(self) -> Vec<String> {
        let prefix = self.prefix;
        let mut declarations = Vec::new();
        if self.stores.get() {
            // Compare the fraction separately: adding 0.5 can round the
            // predecessor of 0.5 up to 1. Above 2^52 every double is integral.
            declarations.push(format!(
                "analog function real {prefix}_$iint;
    input x;
    real x, magnitude, whole, low;
    begin
      magnitude = abs(x);
      whole = floor(magnitude);
      whole = magnitude < 4503599627370496.0 && magnitude - whole >= 0.5 ? whole + 1.0 : whole;
      low = x < 0.0 ? -whole : whole;
      low = low - 4294967296.0 * floor(low / 4294967296.0);
      {prefix}_$iint = !(abs(x) - abs(x) == 0.0) ? (0.0 / 0.0) :
        (low >= 2147483648.0 ? low - 4294967296.0 : low);
    end
  endfunction"
            ));
        }
        if self.negation.get()
            || self.powers.get() > 0
            || self
                .divisions
                .borrow()
                .values()
                .any(|op| *op == BinaryOp::Div)
            || !self.shifts.borrow().is_empty()
            || !self.word_ops.borrow().is_empty()
        {
            // Only finite magnitudes subtract from themselves to zero. Keep both
            // abs calls: OpenVAF can fold x - x to NaN even on the finite arm
            // of a conditional power that overflows on the other arm.
            // Sanitize before reduction in case the caller's guard is speculated.
            declarations.push(format!(
                "analog function integer {prefix}_$iword;
    input x;
    real x, low;
    begin
      low = abs(x) - abs(x) == 0.0 ? x : 0.0;
      low = low - 4294967296.0 * floor(low / 4294967296.0);
      {prefix}_$iword = (low >= 2147483648.0 ? low - 4294967296.0 : low);
    end
  endfunction"
            ));
        }
        for depth in 0..self.parameter_powers.get() {
            // OpenVAF-Reloaded crashes lowering the loop and nested iword
            // calls in model setup. Scan the low 31 bits from the top
            // instead. Each step squares the product and multiplies by 1 or x
            // using only word operations. For negative n only ±1 need parity.
            // Test the local words first so nested exponents are materialized
            // before OpenVAF branches on the real arguments.
            let mut steps = String::new();
            for bit in (0..31).rev() {
                let _ = writeln!(
                    steps,
                    "      product = product * product * (1 + ((n >> {bit}) & 1) * (x - 1));"
                );
            }
            declarations.push(format!(
                "analog function real {prefix}_$iparam_pow{depth};
    input base, exponent;
    real base, exponent;
    integer x, n, product;
    begin
      x = base;
      n = exponent;
      product = 1;
{steps}      {prefix}_$iparam_pow{depth} = (x == 0 && n < 0) ||
        !(abs(base) - abs(base) == 0.0 && abs(exponent) - abs(exponent) == 0.0) ? (0.0 / 0.0) :
        (n < 0 && x != 1 && x != -1) ? 0 :
        (base == 0.0 && (n & 1) != 0) ? base : product;
    end
  endfunction"
            ));
        }
        for depth in 0..self.powers.get() {
            // Match IntegerOp::Pow. Keep both products in integer arithmetic.
            // Negative exponents need only parity for ±1, even for i32::MIN.
            declarations.push(format!(
                "analog function real {prefix}_$ipow{depth};
    input base, exponent;
    real base, exponent;
    integer x, n, factor, remaining, product;
    begin
      x = {prefix}_$iword(base);
      n = {prefix}_$iword(exponent);
      factor = x;
      remaining = n < 0 ? (n & 1) : n;
      product = (n < 0 && x != 1 && x != -1) ? 0 : 1;
      while (remaining > 0) begin
        if ((remaining & 1) != 0) product = product * factor;
        factor = factor * factor;
        remaining = remaining >> 1;
      end
      {prefix}_$ipow{depth} = !(abs(base) - abs(base) == 0.0 &&
        abs(exponent) - abs(exponent) == 0.0) || (x == 0 && n < 0) ? (0.0 / 0.0) :
        (base == 0.0 && (n & 1) != 0) ? base : product;
    end
  endfunction"
            ));
        }
        if self.negation.get() {
            declarations.push(format!(
                "analog function real {prefix}_$ineg;
    input x;
    real x;
    begin
      {prefix}_$ineg = !(abs(x) - abs(x) == 0.0) ? (0.0 / 0.0) :
        (x == 0.0 ? -x : -{prefix}_$iword(x));
    end
  endfunction"
            ));
        }
        for (name, sym) in self.word_ops.into_inner() {
            // OpenVAF lowers != to ordered inequality, which is false for NaN.
            // Negate ordered equality instead. Bind each operand only once.
            declarations.push(format!(
                "analog function real {name};
    input x, y;
    real x, y;
    begin
      {name} = !(abs(x) - abs(x) == 0.0 && abs(y) - abs(y) == 0.0) ? (0.0 / 0.0) :
        ({prefix}_$iword(x) {sym} {prefix}_$iword(y));
    end
  endfunction"
            ));
        }
        for (name, body) in self.shifts.into_inner() {
            // Test the full count before converting it to an integer. Only
            // arithmetic right shift retains the sign bit past the word width.
            // Keep even speculatively evaluated shifts (including the mask)
            // in range. A real result carries the active domain error as NaN.
            declarations.push(format!(
                "analog function real {name};
    input raw_value, count;
    real raw_value, count;
    integer value, bits;
    begin
      bits = (count >= 0 && count < 32) ? count : 0;
      value = {prefix}_$iword(raw_value);
      {name} = !(abs(raw_value) - abs(raw_value) == 0.0 &&
        abs(count) - abs(count) == 0.0 && count >= 0) ? (0.0 / 0.0) : {body};
    end
  endfunction"
            ));
        }
        // Both operands must become real before division or remainder.
        // OpenVAF can speculate either operation even behind a domain guard.
        for (name, op) in self.divisions.into_inner() {
            let (divisor, operation, result) = match op {
                BinaryOp::Div => (
                    format!("{prefix}_$iword(y)"),
                    format!("{prefix}_$iword(x) / divisor"),
                    "q == 2147483648.0 ? -2147483648.0 :
        (q > -1 && q < 1) ? 0.0 : (q < 0 ? -floor(-q) : floor(q))",
                ),
                BinaryOp::Mod => ("y".into(), "x % divisor".into(), "q == 0.0 ? 0.0 : q"),
                _ => unreachable!(),
            };
            declarations.push(format!(
                "analog function real {name};
    input x, y;
    real x, y, divisor, q;
    begin
      divisor = {divisor};
      q = {operation};
      {name} = !(abs(x) - abs(x) == 0.0 && abs(y) - abs(y) == 0.0 && divisor != 0.0) ? (0.0 / 0.0) :
        {result};
    end
  endfunction"
            ));
        }
        declarations
    }
}

#[cfg(test)]
mod tests {
    use crate::{compile_typed_vams, compile_vams};

    #[test]
    fn bitwise_not_round_trips_signed_words_and_runtime_operands() {
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        for n in [i32::MIN, -8, -2, -1, 0, 1, 7, i32::MAX] {
            let literal = if n == i32::MIN {
                "(-2147483647 - 1)".to_string()
            } else {
                n.to_string()
            };
            let src = format!(
                "module m(inout electrical p);
                parameter integer N = {literal};
                localparam integer k = ~N;
                analog begin
                    I(p) <+ k;
                    I(p) <+ ~({literal});
                    I(p) <+ ~~N;
                    I(p) <+ ~(V(p) > 0 ? N : 0);
                    I(p) <+ ~(V(p) > 0);
                end endmodule"
            );
            let ir = compile_vams(&src, &opts).unwrap().analog_ir;
            assert_eq!(ir.params["k"], f64::from(!n));
            let va = ir.emit_openvaf_va();
            assert!(va.contains("localparam integer k = (N ^~ 0);"), "{va}");
            assert_eq!(va.matches("^~ 0").count(), 6, "{va}");
            for source in [&src, &va] {
                let typed = compile_typed_vams(source, &opts).unwrap();
                for v in [-1., 1.] {
                    let rows = typed.evaluate(&[v]).unwrap().branches;
                    let expected = [!n, !n, n, if v > 0. { !n } else { -1 }, !i32::from(v > 0.)];
                    assert_eq!(rows.len(), expected.len());
                    for (row, want) in rows.iter().zip(expected) {
                        assert_eq!(row.f.to_bits(), f64::from(want).to_bits(), "{source}");
                        assert_eq!(row.df_dv, [0.]);
                    }
                }
            }
        }
    }

    // The frontend accepts helper expressions but not analog function declarations.
    fn helper_rhs<'a>(va: &'a str, name: &str) -> &'a str {
        va.split_once(&format!("{name} = "))
            .unwrap()
            .1
            .split_once(';')
            .unwrap()
            .0
    }

    // Run both emitted helpers independently of **. Integer assignments implement
    // iword on integral inputs. At most 31 positive exponent bits can be set.
    fn power_helper(va: &str, name: &str, base: &str, exponent: &str) -> crate::TypedAnalogIr {
        let body = va
            .split_once(&format!("analog function real {name};"))
            .unwrap()
            .1
            .split_once("endfunction")
            .unwrap()
            .0
            .replace("input base, exponent;", "")
            .replacen(
                "begin",
                &format!("analog begin base = {base}; exponent = {exponent};"),
                1,
            )
            .replace("m_$iword(base)", "base")
            .replace("m_$iword(exponent)", "exponent")
            .replace(
                "while (remaining > 0)",
                "for (integer j=0; j<31; j++) if (remaining > 0)",
            )
            .replace(&format!("{name} ="), "I(p) <+");
        let src = format!("module m(inout electrical p); {body} endmodule");
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        compile_typed_vams(&src, &opts).unwrap()
    }

    #[test]
    fn out_of_range_decimal_literals_promote_before_negation_and_arithmetic() {
        let src = "module m(inout electrical p);
            parameter real x=-3000000000;
            localparam low=-2_147_483_648;
            analog begin
                I(p) <+ x;
                I(p) <+ -3000000000;
                I(p) <+ 2147483648 + 1;
                I(p) <+ -2147483649;
                I(p) <+ low / 3;
                I(p) <+ -2147483648.0 / 3;
            end endmodule";
        let opts = Default::default();
        let flat = compile_vams(src, &opts).unwrap().analog_ir;
        assert_eq!(flat.params["x"], -3e9);
        assert_eq!(flat.params["low"], f64::from(i32::MIN));
        let va = flat.emit_openvaf_va();
        assert!(va.contains("I(p) <+ (-3e9);"), "{va}");
        let typed = compile_typed_vams(src, &opts).unwrap();
        let rows = typed.evaluate(&[0.]).unwrap().branches;
        assert_eq!(
            rows.iter().map(|r| r.f).collect::<Vec<_>>(),
            [
                -3e9,
                -3e9,
                2147483649.,
                -2147483649.,
                -715827882.,
                -2147483648. / 3.
            ]
        );
    }

    #[test]
    fn integer_division_and_modulo_always_use_real_operands() {
        let src = "module m(inout electrical p);
            parameter integer n=-2147483648, d=-1;
            localparam integer quotient=n/d;
            localparam integer remainder=n%d;
            analog begin
                I(p)<+n/d;
                I(p)<+n%d;
                I(p)<+n/(d/d);
                I(p)<+n%(d%2);
            end endmodule";
        let opts = Default::default();
        let flat = compile_vams(src, &opts).unwrap().analog_ir;
        let min = f64::from(i32::MIN);
        assert_eq!(flat.params["quotient"], min);
        assert_eq!(flat.params["remainder"], 0.);
        let va = flat.emit_openvaf_va();
        for call in [
            "m_$idiv0(n, d)",
            "m_$imod0(n, d)",
            "m_$idiv0(n, m_$idiv1(d, d))",
            "m_$imod0(n, m_$imod1(d, 2))",
        ] {
            assert!(va.contains(call), "{va}");
        }
        for name in ["m_$idiv0", "m_$imod0"] {
            let body = helper_rhs(&va, name);
            assert!(
                body.contains("abs(x) - abs(x) == 0.0 && abs(y) - abs(y) == 0.0 && divisor != 0.0"),
                "{body}"
            );
        }
        assert!(va.contains("real x, y, divisor, q;"), "{va}");
        assert!(va.contains("divisor = m_$iword(y);"), "{va}");
        assert!(va.contains("q = m_$iword(x) / divisor;"), "{va}");
        assert!(!va.contains("n / ") && !va.contains("n % "), "{va}");
        let rows = compile_typed_vams(src, &opts)
            .unwrap()
            .evaluate(&[0.])
            .unwrap()
            .branches;
        assert_eq!(
            rows.iter().map(|r| r.f).collect::<Vec<_>>(),
            [min, 0., min, 0.]
        );
    }

    #[test]
    fn integer_power_helper_matches_folding_and_runtime_values() {
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        for (base, exponent, expected) in [
            (-8, -2, 0.),
            (-2, -3, 0.),
            (-1, -3, -1.),
            (-1, -2, 1.),
            (1, -5, 1.),
            (2, -1, 0.),
            (7, -2, 0.),
            (0, 0, 1.),
            (0, 3, 0.),
            (-2, 0, 1.),
            (-2, 3, -8.),
            (-2, 4, 16.),
            (7, 2, 49.),
            (2, 31, -2147483648.),
            (2, 32, 0.),
            (2, 40, 0.),
            (3, 40, 689956897.),
            (-3, 41, -2069870691.),
            (3, i32::MAX, -1431655765.),
            (-1, i32::MIN, 1.),
            (2, i32::MIN, 0.),
        ] {
            let src = format!(
                "module m(inout electrical p);
                parameter integer N={base}, M={exponent};
                localparam real k=N ** M;
                analog begin
                    I(p) <+ k;
                    I(p) <+ ({base}) ** ({exponent});
                    I(p) <+ (V(p) > 0 ? N : -1) ** (V(p) > 0 ? M : -3);
                end endmodule"
            );
            let ir = compile_vams(&src, &opts).unwrap().analog_ir;
            assert_eq!(ir.params["k"].to_bits(), f64::to_bits(expected), "{src}");
            let va = ir.emit_openvaf_va();
            assert_eq!(va.matches("analog function real m_$ipow0;").count(), 1);
            assert!(
                va.contains("localparam real k = m_$iparam_pow0(N, M);"),
                "{va}"
            );
            assert!(
                va.contains("m_$ipow0(((V(p) > 0) ? N : (-1)), ((V(p) > 0) ? M : (-3)))"),
                "{va}"
            );
            assert!(!va.contains("**") && !va.contains("pow("), "{va}");
            let helpers = ["m_$ipow0", "m_$iparam_pow0"].map(|name| {
                power_helper(
                    &va,
                    name,
                    &format!("V(p) > 0 ? {base} : -1"),
                    &format!("V(p) > 0 ? {exponent} : -3"),
                )
            });
            let typed = compile_typed_vams(&src, &opts).unwrap();
            for v in [-1., 1.] {
                let value = if v > 0. { expected } else { -1. };
                let rows = typed.evaluate(&[v]).unwrap().branches;
                assert_eq!(rows.len(), 3);
                for (row, want) in rows.iter().zip([expected, expected, value]) {
                    assert_eq!(row.f.to_bits(), want.to_bits(), "{src}");
                    assert_eq!(row.df_dv, [0.]);
                }
                for helper in &helpers {
                    let row = &helper.evaluate(&[v]).unwrap().branches[0];
                    assert_eq!(row.f.to_bits(), value.to_bits(), "{src}");
                    assert_eq!(row.df_dv, [0.]);
                }
            }
        }
    }

    #[test]
    fn odd_positive_power_preserves_negative_zero() {
        let opts = Default::default();
        for (exponent, expected) in [(1, -0.0_f64), (2, 0.0), (3, -0.0)] {
            let src = format!(
                "module m(inout electrical p);
                localparam real k = (-(2 ** -1)) ** {exponent};
                analog I(p) <+ k + (-(2 ** -1)) ** {exponent}; endmodule"
            );
            let ir = compile_vams(&src, &opts).unwrap().analog_ir;
            assert_eq!(ir.params["k"].to_bits(), expected.to_bits());
            let va = ir.emit_openvaf_va();
            assert!(
                va.contains(&format!("localparam real k = {expected:e};")),
                "{va}"
            );
            let typed = power_helper(&va, "m_$ipow0", "-0.0", &exponent.to_string());
            assert_eq!(
                typed.evaluate(&[0.]).unwrap().branches[0].f.to_bits(),
                expected.to_bits(),
                "{va}"
            );
        }
    }

    // The typed test evaluator lacks OpenVAF's abs builtin.
    fn shift_rhs(va: &str, name: &str) -> String {
        helper_rhs(va, name)
            .replace(
                "abs(raw_value)",
                "(raw_value < 0.0 ? -raw_value : raw_value)",
            )
            .replace("abs(count)", "(count < 0.0 ? -count : count)")
    }

    #[test]
    fn shifts_check_full_count_before_word_conversion() {
        let opts = Default::default();
        for (op, helper) in [
            ("<<", "shl"),
            ("<<<", "shl"),
            (">>", "shr"),
            (">>>", "ashr"),
        ] {
            let src = format!(
                "module m(inout electrical p);
                analog I(p) <+ -7 {op} (2 ** 32); endmodule"
            );
            let va = compile_vams(&src, &opts)
                .unwrap()
                .analog_ir
                .emit_openvaf_va();
            assert!(
                va.contains(&format!("m_$i{helper}0((-7), m_$ipow0(2, 32))")),
                "{va}"
            );
            assert!(va.contains("real raw_value, count;"), "{va}");
            assert_eq!(
                helper_rhs(&va, "bits"),
                "(count >= 0 && count < 32) ? count : 0"
            );
            assert_eq!(helper_rhs(&va, "value"), "m_$iword(raw_value)");
            let body = shift_rhs(&va, &format!("m_$i{helper}0"));
            for count in ["0", "1", "31", "32", "33", "2 ** 32", "(2 ** 32) + 1"] {
                let lowered = format!(
                    "module m(inout electrical p);
                    localparam integer value = -7;
                    localparam real raw_value = value;
                    localparam count = {count};
                    localparam integer bits = {};
                    analog begin
                        I(p) <+ value {op} count;
                        I(p) <+ {body};
                    end endmodule",
                    helper_rhs(&va, "bits")
                );
                let rows = compile_typed_vams(&lowered, &opts)
                    .unwrap()
                    .evaluate(&[0.])
                    .unwrap()
                    .branches;
                assert_eq!(rows[0].f.to_bits(), rows[1].f.to_bits(), "{lowered}");
            }
        }
    }

    #[test]
    fn negative_runtime_shifts_fail_only_on_the_active_path() {
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        for (op, helper) in [
            ("<<", "shl"),
            ("<<<", "shl"),
            (">>", "shr"),
            (">>>", "ashr"),
        ] {
            let count = "(V(p) != 0 ? -1 : 1)";
            let src = format!(
                "module m(inout electrical p);
                analog I(p) <+ V(p) < 0 ? 5 : (7 {op} {count}) / 2;
                endmodule"
            );
            let va = compile_vams(&src, &opts)
                .unwrap()
                .analog_ir
                .emit_openvaf_va();
            let name = format!("m_$i{helper}0");
            assert!(
                va.contains(&format!("analog function real {name};")),
                "{va}"
            );
            assert!(va.contains(&format!("m_$idiv0({name}(")), "{va}");
            let bits = helper_rhs(&va, "bits").replace("count", count);
            let body = shift_rhs(&va, &name)
                .replace("raw_value", "7")
                .replace("value", "7")
                .replace("count", count)
                .replace("bits", &format!("({bits})"));
            let lowered = format!(
                "module m(inout electrical p);
                analog I(p) <+ V(p) < 0 ? 5 : ({body}); endmodule"
            );
            for source in [&src, &lowered] {
                let typed = compile_typed_vams(source, &opts).unwrap();
                assert_eq!(typed.evaluate(&[-1.]).unwrap().branches[0].f, 5.);
                assert_eq!(typed.evaluate(&[1.]).unwrap_err().code, "VAMS-EVAL002");
            }
            let guard = format!("module m(inout electrical p); analog I(p) <+ {bits}; endmodule");
            let typed = compile_typed_vams(&guard, &opts).unwrap();
            assert_eq!(typed.evaluate(&[1.]).unwrap().branches[0].f, 0.);
            assert_eq!(typed.evaluate(&[0.]).unwrap().branches[0].f, 1.);
        }
    }

    #[test]
    fn composed_shifts_keep_nan_until_the_active_bitwise_result() {
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        let src = "module m(inout electrical p);
            parameter integer n=1;
            analog begin
                I(p) <+ (7 >> n) << 1;
                I(p) <+ 7 >> (2 >> n);
                I(p) <+ ~((7 >> n) & (3 | (2 >> n)));
                I(p) <+ (7 >> n) ^ (2 ^~ (1 >> n));
            end endmodule";
        let va = compile_vams(src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        for expr in [
            "m_$ishl0(m_$ishr0(7, n), 1)",
            "m_$ishr0(7, m_$ishr1(2, n))",
            "m_$ixnor0(m_$iand0(m_$ishr0(7, n), m_$ior1(3, m_$ishr2(2, n))), 0)",
            "m_$ixor0(m_$ishr0(7, n), m_$ixnor1(2, m_$ishr2(1, n)))",
        ] {
            assert!(va.contains(expr), "{va}");
        }
        assert!(
            va.contains("low = abs(x) - abs(x) == 0.0 ? x : 0.0;"),
            "{va}"
        );
        for name in ["shl0", "shr0", "shr1", "shr2"] {
            let body = helper_rhs(&va, &format!("m_$i{name}"));
            assert!(
                body.starts_with("!(abs(raw_value) - abs(raw_value) == 0.0 &&")
                    && body
                        .contains("abs(count) - abs(count) == 0.0 && count >= 0) ? (0.0 / 0.0) :"),
                "{body}"
            );
        }
        for (name, op) in [("and0", "&"), ("or1", "|"), ("xor0", "^"), ("xnor0", "^~")] {
            let body = helper_rhs(&va, &format!("m_$i{name}"));
            assert!(
                body.starts_with(
                    "!(abs(x) - abs(x) == 0.0 && abs(y) - abs(y) == 0.0) ? (0.0 / 0.0) :"
                ),
                "{body}"
            );
            assert!(
                body.ends_with(&format!("(m_$iword(x) {op} m_$iword(y))")),
                "{body}"
            );
        }
    }

    #[test]
    fn overflowing_powers_are_domain_errors_in_word_operations() {
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        // Integer powers wrap even when the real power would overflow.
        // A genuine pole (zero to a negative exponent) must still propagate.
        for (expr, helper, operand, expected, wrapped) in [
            ("power | 1", "or", "x", 1., 1.),
            ("1 & power", "and", "y", 1., 0.),
            ("power << 1", "shl", "raw_value", 2., 0.),
            ("2 >> power", "shr", "count", 1., 2.),
        ] {
            let expr = expr.replace(
                "power",
                "((V(p) < 0 ? 0 : -2) ** (V(p) < 0 ? -1 : (V(p) > 0 ? 1025 : 0)))",
            );
            let src = format!("module m(inout electrical p); analog I(p) <+ {expr}; endmodule");
            let typed = compile_typed_vams(&src, &opts).unwrap();
            assert_eq!(typed.evaluate(&[0.]).unwrap().branches[0].f, expected);
            assert_eq!(typed.evaluate(&[1.]).unwrap().branches[0].f, wrapped);
            assert_eq!(typed.evaluate(&[-1.]).unwrap_err().code, "VAMS-EVAL002");

            let va = compile_vams(&src, &opts)
                .unwrap()
                .analog_ir
                .emit_openvaf_va();
            let body = helper_rhs(&va, &format!("m_$i{helper}0"));
            let (guard, _) = body.split_once(" ? (0.0 / 0.0) :").unwrap();
            assert!(
                guard.contains(&format!("abs({operand}) - abs({operand}) == 0.0")),
                "{body}"
            );
        }
    }

    #[test]
    fn zero_to_negative_power_fails_only_on_the_active_path() {
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        let src = "module m(inout electrical p);
            analog I(p) <+ 0 ** (V(p) > 0 ? -1 : 0); endmodule";
        let va = compile_vams(src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        let typed = compile_typed_vams(src, &opts).unwrap();
        assert_eq!(typed.evaluate(&[-1.]).unwrap().branches[0].f, 1.);
        assert_eq!(typed.evaluate(&[1.]).unwrap_err().code, "VAMS-EVAL002");
        let helper = power_helper(&va, "m_$ipow0", "0", "V(p) > 0 ? -1 : 0");
        assert_eq!(helper.evaluate(&[-1.]).unwrap().branches[0].f, 1.);
        assert_eq!(helper.evaluate(&[1.]).unwrap_err().code, "VAMS-EVAL002");
        let invalid = "module m; localparam k = 0 ** -1; endmodule";
        assert_eq!(
            compile_vams(invalid, &opts).unwrap_err()[0].code,
            "VAMS-ELAB007"
        );
    }

    #[test]
    fn nested_exponents_keep_the_outer_base_and_wide_parameter_values() {
        let src = "module m(inout electrical p);
            parameter integer N=2;
            localparam k=N**32;
            analog begin
                I(p) <+ N**(3**2);
                I(p) <+ N**3**2;
                I(p) <+ k / 2;
            end endmodule";
        let opts = Default::default();
        let ir = compile_vams(src, &opts).unwrap().analog_ir;
        let va = ir.emit_openvaf_va();
        assert_eq!(ir.params["k"], 0.);
        assert!(
            va.contains("localparam real k = m_$iparam_pow0(N, 32);"),
            "{va}"
        );
        assert!(va.contains("m_$ipow0(N, m_$ipow1(3, 2))"), "{va}");
        assert!(va.contains("m_$ipow0(m_$ipow0(N, 3), 2)"), "{va}");
        assert!(va.contains("m_$idiv0(k, 2)"), "{va}");
        let typed = compile_typed_vams(src, &opts).unwrap();
        let rows = typed.evaluate(&[1.]).unwrap().branches;
        assert_eq!([rows[0].f, rows[1].f, rows[2].f], [512., 64., 0.]);
    }

    #[test]
    fn power_overrides_stay_symbolic_through_inferred_integer_parameters() {
        let src = "module leaf #(parameter k=1)(inout electrical p);
                localparam n=k+1;
                analog I(p) <+ n/2 + ~k;
            endmodule
            module top(inout electrical a);
                parameter integer e=3;
                leaf #(.k(2**e)) u(a);
            endmodule";
        for (e, expected) in [(3, -5.), (32, -1.)] {
            let src = src.replace("e=3", &format!("e={e}"));
            let opts = Default::default();
            let va = compile_vams(&src, &opts)
                .unwrap()
                .analog_ir
                .emit_openvaf_va();
            for part in [
                "localparam real top_u_k = top_$iparam_pow0(2, e);",
                "localparam real top_u_n = top_$iadd0(top_u_k, 1);",
                "top_$idiv0(top_u_n, 2)",
                "top_$ixnor1(top_u_k, 0)",
            ] {
                assert!(va.contains(part), "{va}");
            }
            let typed = compile_typed_vams(&src, &opts).unwrap();
            assert_eq!(typed.evaluate(&[1.]).unwrap().branches[0].f, expected);
        }
    }

    #[test]
    fn power_preserves_integer_consumers_and_real_promotion() {
        let src = "module m(inout electrical p);
            parameter integer N=7;
            analog begin
                I(p) <+ (N**2)/2;
                I(p) <+ (N**1)/2;
                I(p) <+ ((-N)**3 + 2)/2;
                I(p) <+ (N**2)/2.0;
                I(p) <+ ~(2**32);
                I(p) <+ (N**2) & 3;
                I(p) <+ (2**32) % 3;
                I(p) <+ ~(-2147483648);
                I(p) <+ ~4294967295;
                I(p) <+ (3**40) & 1;
                I(p) <+ (2**40)/2;
            end endmodule";
        let opts = Default::default();
        let va = compile_vams(src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        assert!(!va.contains("$rtoi") && !va.contains("ceil("), "{va}");
        assert!(va.contains("q < 0 ? -floor(-q) : floor(q)"), "{va}");
        assert!(
            va.contains("m_$iword = (low >= 2147483648.0 ? low - 4294967296.0 : low);"),
            "{va}"
        );
        for rhs in [
            "m_$idiv0(m_$ipow0(N, 2), 2)",
            "m_$idiv0(m_$ipow0(N, 1), 2)",
            "m_$idiv0(m_$iadd0(m_$ipow0((-N), 3), 2), 2)",
            "(m_$ipow0(N, 2) / 2e0)",
            "m_$ixnor0(m_$ipow0(2, 32), 0)",
            "m_$iand0(m_$ipow0(N, 2), 3)",
            "m_$imod0(m_$ipow0(2, 32), 3)",
            "m_$ixnor0(m_$ineg(2.147483648e9), 0)",
            "m_$ixnor0(4.294967295e9, 0)",
            "m_$iand0(m_$ipow0(3, 40), 1)",
            "m_$idiv0(m_$ipow0(2, 40), 2)",
        ] {
            assert!(va.contains(&format!("I(p) <+ {rhs};")), "{va}");
        }
        let typed = compile_typed_vams(src, &opts).unwrap();
        let rows = typed.evaluate(&[1.]).unwrap().branches;
        let values: Vec<_> = rows.iter().map(|row| row.f).collect();
        assert_eq!(
            values,
            [24., 3., -170., 24.5, -1., 1., 0., 2147483647., 0., 1., 0.]
        );

        let src = "module m(inout electrical p);
            analog I(p) <+ 2.0**-1 + 2**-1.0 + pow(2,-1); endmodule";
        let va = compile_vams(src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        assert!(!va.contains("analog function"), "{va}");
        assert!(
            va.contains("((2e0 ** (-1)) + (2 ** (-1e0))) + pow(2, (-1))"),
            "{va}"
        );
        let typed = compile_typed_vams(&va, &opts).unwrap();
        assert_eq!(typed.evaluate(&[1.]).unwrap().branches[0].f, 1.5);
    }
}
