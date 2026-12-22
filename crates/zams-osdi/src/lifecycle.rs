//! Source evidence supplements descriptor flags, which some compilers leave zero.
use crate::{OsdiError, Result};
use std::path::Path;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Lifecycle {
    pub initial_step: bool,
    pub final_step: bool,
    pub hidden_state: bool,
    pub event: bool,
    incomplete: bool,
}

fn tokens(mut bytes: &[u8]) -> Vec<&[u8]> {
    let mut out = Vec::new();
    while !bytes.is_empty() {
        let n = match bytes {
            [b'/', b'/', ..] => bytes
                .iter()
                .position(|&b| b == b'\n')
                .unwrap_or(bytes.len()),
            [b'/', b'*', ..] => bytes[2..]
                .windows(2)
                .position(|w| w == b"*/")
                .map_or(bytes.len(), |i| i + 4),
            [b'"', ..] => {
                let mut i = 1;
                while i < bytes.len() {
                    let b = bytes[i];
                    i += 1;
                    if b == b'"' {
                        break;
                    }
                    if b == b'\\' && i < bytes.len() {
                        i += 1;
                    }
                }
                out.push(&bytes[..i]);
                i
            }
            [b, ..] if b.is_ascii_whitespace() => 1,
            _ => {
                let n = bytes
                    .iter()
                    .take_while(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'$'))
                    .count()
                    .max(1);
                out.push(&bytes[..n]);
                n
            }
        };
        bytes = &bytes[n..];
    }
    out
}

impl Lifecycle {
    /// Scan the compiler input. Unexpanded macros and includes cannot prove
    /// absence. The generated IR uses only the built-in discipline header.
    pub fn scan(source: &[u8]) -> Self {
        Self::scan_inner(source, false)
    }

    fn scan_inner(source: &[u8], definite_assignment_checked: bool) -> Self {
        let t = tokens(source);
        // Raw tokens cannot establish which branches execute or which array
        // elements were written. Even event tokens can be in disabled code.
        if !definite_assignment_checked
            && t.iter().any(|&token| {
                matches!(
                    token,
                    b"`" | b"["
                        | b"if"
                        | b"case"
                        | b"casex"
                        | b"casez"
                        | b"for"
                        | b"while"
                        | b"repeat"
                        | b"forever"
                )
            })
        {
            return Self {
                incomplete: true,
                ..Self::default()
            };
        }
        let mut scan = Self::default();
        let mut vars = std::collections::BTreeSet::new();
        let mut analog = false;
        let mut function = false;
        let mut pending = None;
        for (i, &token) in t.iter().enumerate() {
            let tail = &t[i + 1..];
            match token {
                b"`" if !tail.starts_with(&[b"include", b"\"disciplines.vams\""]) => {
                    scan.incomplete = true
                }
                b"initial_step" => scan.initial_step = true,
                b"final_step" => scan.final_step = true,
                b"@" if tail.starts_with(&[b"(", b"initial_model"])
                    || tail.starts_with(&[b"(", b"initial_instance"]) => {}
                b"@" | b"initial" | b"always" | b"timer" | b"cross" | b"above" => scan.event = true,
                b"module" | b"endmodule" => {
                    vars.clear();
                    analog = false;
                }
                // An analog function can precede more module-level declarations.
                // Its local variables do not survive into the analog block.
                b"function" => function = true,
                b"endfunction" => {
                    function = false;
                    analog = false;
                    pending = None;
                }
                b"analog" => analog = true,
                b"real" | b"integer" | b"reg" | b"time" if function => {}
                // Further declarations after an analog block need scope resolution.
                b"real" | b"integer" | b"reg" | b"time"
                    if analog && !definite_assignment_checked =>
                {
                    scan.incomplete = true;
                }
                b"real" | b"integer" | b"reg" | b"time"
                    if !analog
                        && !matches!(
                            i.checked_sub(1).map(|j| t[j]),
                            Some(b"parameter" | b"localparam")
                        ) =>
                {
                    for decl in tail
                        .split(|&v| v == b";")
                        .next()
                        .unwrap()
                        .split(|&v| v == b",")
                    {
                        if let Some(&name) = decl.first() {
                            if matches!(name, b"[" | b"signed" | b"unsigned") {
                                scan.incomplete = true;
                            }
                            vars.insert(name);
                        }
                    }
                }
                b";" => {
                    if let Some(name) = pending.take() {
                        vars.remove(name);
                    }
                }
                name if analog && vars.contains(name) => {
                    // A store only dominates later reads after its RHS.
                    if tail.starts_with(&[b"="]) && !tail.starts_with(&[b"=", b"="]) {
                        pending = Some(name);
                    } else {
                        scan.hidden_state = true;
                    }
                }
                _ => {}
            }
        }
        scan
    }

    /// The typed front end already checks definite assignment across branches.
    pub fn checked_ir(source: &str) -> Self {
        Self::scan_inner(source.as_bytes(), true)
    }

    pub fn report(self) -> &'static str {
        if self.initial_step {
            "initial_step"
        } else if self.final_step {
            "final_step"
        } else if self.event {
            "stateful event"
        } else if self.incomplete {
            "lifecycle unknown"
        } else if self.hidden_state {
            "hidden_state"
        } else {
            "lifecycle free"
        }
    }

    pub fn receipt(self, digest: &str) -> String {
        format!("zams-va-v1 {digest} {}\n", self.report())
    }

    pub(crate) fn admit(path: &Path, digest: &str) -> Result<&'static str> {
        let text = match std::fs::read_to_string(path.with_added_extension("lifecycle")) {
            Ok(text) => text,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok("lifecycle unknown"),
            Err(e) => return Err(OsdiError::LoadFailed(e.to_string())),
        };
        let status = text
            .trim_end()
            .strip_prefix(&format!("zams-va-v1 {digest} "))
            .ok_or_else(|| OsdiError::LoadFailed("invalid OSDI lifecycle receipt".into()))?;
        match status {
            "hidden_state" => Ok("hidden_state"),
            "initial_step" => Ok("initial_step"),
            "final_step" => Ok("final_step"),
            "lifecycle free" => Ok("lifecycle free"),
            "lifecycle unknown" => Ok("lifecycle unknown"),
            other => Err(OsdiError::UnsupportedFeature(other.into())),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn lifecycle_scan_distinguishes_events_and_persistent_reads_from_scratch() {
        assert!(Lifecycle::scan(b"@( initial_step(\"dc\") )").initial_step);
        assert!(Lifecycle::scan(b"@ /* gap */ (final_step)").final_step);
        assert!(Lifecycle::scan(b"@(cross(V(p),1))").event);
        let src = b"module m; real a,x; analog begin x=x+1; end endmodule";
        assert_eq!(Lifecycle::scan(src).report(), "hidden_state");
        let with_function = Lifecycle::scan(b"module m; analog function real f; input p; real p; begin f=p; end endfunction real x; analog x=x+1; endmodule");
        assert!(with_function.hidden_state);
        assert_eq!(with_function.report(), "hidden_state");
        assert_eq!(Lifecycle::scan(br#"module m; parameter real a=1; real x;
        // @(initial_step)
        analog begin x=V(p); I(p)<+a*x; /* @ (final_step) */ $display("@(timer())"); end endmodule"#).report(), "lifecycle free");
        assert_eq!(
            Lifecycle::scan(b"`include \"other.va\"").report(),
            "lifecycle unknown"
        );
    }

    #[test]
    fn raw_control_flow_directives_and_arrays_need_dataflow_evidence() {
        for body in [
            "`ifdef NEVER\n@(initial_step) x=1;\n`endif",
            "`define INIT x=1;",
            "if (V(p)>0) x=1; I(p)<+x;",
            "if (V(p)>0) x=1; else x=2; I(p)<+x;",
            "case (k) 1: x=1; default: x=2; endcase",
            "repeat (0) x=1; I(p)<+x;",
            "for (k=0;k<n;k=k+1) x=1;",
            "while (k>0) x=1;",
            "a[0]=1; I(p)<+a[1];",
        ] {
            let src = format!("module m; real x; analog begin {body} end endmodule");
            assert_eq!(
                Lifecycle::scan(src.as_bytes()).report(),
                "lifecycle unknown",
                "{body}"
            );
        }
        let checked = "module m; real x; analog begin if (k) x=1; else x=2; I(p)<+x; end endmodule";
        assert_eq!(Lifecycle::checked_ir(checked).report(), "lifecycle free");
    }
}
