//! Syntax only. Resolve names against the elaborated deck after validating
//! both terminals, so a missing node cannot mask a malformed reference.
use crate::Result;

pub(crate) fn validate_name(text: &str, role: &str) -> Result<()> {
    let invalid = |reason: &str| format!("invalid {role} name {text:?}: {reason}");
    let node = matches!(role, "node" | "reference node");
    if text.is_empty() {
        return Err(invalid("expected a nonempty name").into());
    }
    for part in text.split('.') {
        if part.is_empty() {
            return Err(invalid("empty path component (use %2e for a literal dot)").into());
        }
        let mut chars = part.chars().peekable();
        let mut closing = None;
        while let Some(ch) = chars.next() {
            match ch {
                '%' => match (chars.next(), chars.next()) {
                    (Some('2'), Some('5' | 'e' | 'E')) => {}
                    _ => {
                        return Err(
                            invalid("use %2e for a literal dot or %25 for a percent sign").into(),
                        )
                    }
                },
                '[' | '<' if closing.is_none() => {
                    let end = if ch == '[' { ']' } else { '>' };
                    if chars.peek() == Some(&end) {
                        return Err(invalid("empty brackets").into());
                    }
                    closing = Some(end);
                }
                ']' | '>' if closing == Some(ch) => closing = None,
                '[' | ']' | '<' | '>' => return Err(invalid("unmatched brackets").into()),
                // Extracted pins can carry a decimal index before a tap suffix.
                '(' if node
                    && closing.is_none()
                    && !part.starts_with('(')
                    && chars.peek().is_some_and(char::is_ascii_digit) =>
                {
                    while chars.next_if(char::is_ascii_digit).is_some() {}
                    if chars.next() != Some(')') {
                        return Err(invalid("expected ')' after numeric index").into());
                    }
                }
                c if c.is_ascii_alphanumeric() || "_$:#-/+!".contains(c) => {}
                c if node && (c.is_alphanumeric() || "@~&|^*?\\".contains(c)) => {}
                _ => return Err(invalid(&format!("unexpected character {ch:?}")).into()),
            }
        }
        if let Some(end) = closing {
            return Err(invalid(&format!("missing closing '{end}'")).into());
        }
    }
    Ok(())
}

pub(crate) fn arguments(args: &str, current: bool) -> Result<(&str, Option<&str>)> {
    // Allow padding around arguments without trimming away control characters.
    fn trim(s: &str) -> &str {
        s.trim_matches(' ')
    }
    if current {
        if args.contains(',') {
            return Err("i(branch) requires exactly one branch".into());
        }
        let branch = trim(args);
        validate_name(branch, "branch")?;
        return Ok((branch, None));
    }
    let mut nodes = args.split(',').map(trim);
    let p = nodes.next().unwrap();
    let n = nodes.next();
    if nodes.next().is_some() {
        return Err("expected one or two nodes in v(node) or v(node,ref)".into());
    }
    validate_name(p, "node")?;
    if let Some(n) = n {
        validate_name(n, "reference node")?;
    }
    Ok((p, n))
}

/// Preserve empty list entries for diagnostics and the comma inside V(p,n).
pub(crate) fn list(text: &str) -> impl Iterator<Item = &str> {
    let mut depth = 0usize;
    text.split(move |ch| {
        match ch {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            _ => (),
        }
        ch == ',' && depth == 0
    })
    .map(str::trim)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deck::{load_deck, voltage_terminals, Probe};

    #[test]
    fn probe_list_keeps_differential_pairs_and_empty_entries() -> Result<()> {
        let labels = list("V(Xtop.Xa.P[3], Xtop.Xb.N[0]), I(Xtop.V%2ES),,v(0)").collect::<Vec<_>>();
        assert_eq!(
            labels,
            ["V(Xtop.Xa.P[3], Xtop.Xb.N[0])", "I(Xtop.V%2ES)", "", "v(0)"]
        );
        let (p, n) = Probe::parse_pair(labels[0])?;
        assert_eq!(p.to_string(), "v(xtop.xa.p[3])");
        assert_eq!(n.as_deref(), Some("xtop.xb.n[0]"));
        assert_eq!(Probe::parse(labels[1])?.to_string(), "i(xtop.v%2es)");
        assert!(Probe::parse(labels[2]).is_err());
        assert_eq!(Probe::parse(labels[3])?.to_string(), "v(0)");
        assert!(Probe::parse(labels[0])
            .unwrap_err()
            .to_string()
            .contains("differential"));
        Ok(())
    }

    #[test]
    fn probe_syntax_identifies_bad_names_and_arity() {
        for (label, reason) in [
            ("v()", "node name"),
            ("i( )", "branch name"),
            ("v(,b)", "node name"),
            ("v(a, )", "reference node"),
            ("v(a,b,c)", "one or two nodes"),
            ("i(v1,v2)", "exactly one branch"),
            ("V(.a)", "empty path component"),
            ("v(x1.x2.)", "empty path component"),
            ("I(x1..vs)", "empty path component"),
            ("v(x1.p,x1..n)", "reference node"),
            ("v(x1.p, bad node)", "reference node"),
            ("i(x1.v@1)", "branch name"),
            ("v(v(a))", "unexpected character"),
            ("v(bus())", "unexpected character"),
            ("v(bus(4x))", "numeric index"),
            ("v(bus(4)", "numeric index"),
            ("v(a%2)", "%2e"),
            ("i(x1.v%zz)", "%25"),
            ("v(a[])", "brackets"),
            ("v(a[2)", "closing"),
            ("v(a])", "brackets"),
            ("v(a<>)", "brackets"),
            ("v(a<3)", "closing"),
            ("v(a3>)", "brackets"),
            ("v(a[3>)", "brackets"),
            ("v(a<3].n)", "brackets"),
            ("v(a)extra", "expected"),
            ("power(r1)", "expected"),
        ] {
            let err = Probe::parse_pair(label).unwrap_err().to_string();
            assert!(
                err.contains("--probe") && err.contains(label) && err.contains(reason),
                "{err}"
            );
        }
    }

    #[test]
    fn voltage_probes_preserve_island_case_and_validate_both_nodes() -> Result<()> {
        let label = "V(Core.X1.out, IO.X2.n%25)";
        assert_eq!(
            voltage_terminals(label)?,
            ("Core.X1.out", Some("IO.X2.n%25"))
        );
        assert_eq!(
            crate::rf::voltage_nodes(label)?,
            ["core.x1.out", "io.x2.n%25"]
        );
        assert_eq!(voltage_terminals("Core.out")?, ("Core.out", None));
        assert!(crate::rf::voltage_nodes("Core.out").is_err());
        for label in ["v(a..b,0)", "v(a,x.)", "v(a,,b)", "v(a,i(v))", "v(a,b bad)"] {
            assert!(voltage_terminals(label).is_err(), "{label}");
            assert!(crate::rf::voltage_nodes(label).is_err(), "{label}");
        }
        Ok(())
    }

    #[test]
    fn analysis_cards_preserve_spice_node_names() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("test.sp");
        std::fs::write(
            &file,
            "analysis probes
Vin in- 0 ac 1
R1 in- out+ 1k
R2 out+ net<3> 1k
R3 net<3> vdd! 1k
R4 vdd! 0 1k
.noise v(out+) Vin lin 1 1k 1k
.xf v(net<3>,in-) lin 1 1k 1k
.hb auto 1meg 3 v(out+)
.soa v(vdd!) 2
.end",
        )?;
        let deck = load_deck(&file, &Default::default())?;
        assert_eq!(deck.noise.as_ref().unwrap().output.0, "out+");
        assert_eq!(deck.rf.xf.as_ref().unwrap().0, ["net<3>", "in-"]);
        assert_eq!(deck.rf.osc_probe.as_deref(), Some("v(out+)"));
        assert_eq!(deck.soa.len(), 1);
        Ok(())
    }

    #[test]
    fn probe_pair_resolves_nested_nodes_and_branches_after_syntax_checks() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("test.sp");
        std::fs::write(
            &file,
            "nested
.subckt leaf ref
Vs a.b ref 1
R1 a.b ref 1k
.ends
.subckt parent ref
X2 ref leaf
.ends
X1 0 parent
X3 0 parent
.end",
        )?;
        let deck = load_deck(&file, &Default::default())?;
        let c = deck.circuit()?;
        let (p, n) = deck.resolve_pair("V(X1.X2.a.b, X3.X2.a%2Eb)", &c)?;
        assert_eq!(Some(p), c.probe_node("x1.x2.a%2eb"));
        assert_eq!(Some(n), c.probe_node("x3.x2.a%2eb"));
        let (i, ground) = deck.resolve_pair("I(X1.X2.Vs)", &c)?;
        assert_eq!(Some(i), c.branch("x1.x2.vs"));
        assert_eq!(ground, zams_solve::GROUND);
        let bad = deck.resolve_pair("v(unknown,x1..n)", &c).unwrap_err();
        assert!(bad.to_string().contains("reference node"), "{bad}");
        let missing = deck.resolve_pair("v(unknown,x1.x2.a.b)", &c).unwrap_err();
        assert!(missing.to_string().contains("unknown probe"), "{missing}");
        Ok(())
    }
}
