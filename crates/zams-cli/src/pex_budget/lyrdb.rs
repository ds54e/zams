//! KLayout marker values have their own quoted-string syntax inside XML.
use super::{Budget, Result};
use std::fmt::Write;

fn escape(text: &str, quoted: bool) -> Result<String> {
    let mut out = String::new();
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' if quoted => out.push_str("\\&apos;"),
            '\'' => out.push_str("&apos;"),
            '\\' if quoted => out.push_str("\\\\"),
            '\n' if quoted => out.push_str("\\n"),
            '\r' if quoted => out.push_str("\\r"),
            '\t' if quoted => out.push_str("\\t"),
            '\t' | '\n' | '\r' => write!(out, "&#{};", c as u32).unwrap(),
            '\0'..='\u{1f}' | '\u{fffe}' | '\u{ffff}' => {
                return Err("invalid XML character in PEX marker".into())
            }
            _ => out.push(c),
        }
    }
    Ok(out)
}

impl Budget<'_> {
    /// Coordinates are used as supplied (KLayout micrometres). Keep a
    /// text-only marker if the extractor provided no physical location.
    pub fn lyrdb(&self, cell: &str) -> Result<String> {
        let cell = escape(cell, false)?;
        let mut xml = format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<report-database>
 <description>Tian loop gain RC contributions</description>
 <original-file/>
 <generator>Zams</generator>
 <top-cell>{cell}</top-cell>
 <tags/>
 <categories>
  <category><name>PEX</name><description>Ranked wire impacts</description><categories/></category>
 </categories>
 <cells>
  <cell><name>{cell}</name><variant/><layout-name/><references/></cell>
 </cells>
 <items>
"#
        );
        for (i, row) in self.segments.iter().enumerate() {
            let s = row.segment;
            let label = escape(
                &format!(
                    "#{} net={} {}={} layer={} impact={}",
                    i + 1,
                    s.net,
                    s.kind(),
                    s.id,
                    s.layer,
                    row.impact
                ),
                true,
            )?;
            writeln!(xml, "  <item>\n   <tags/><category>PEX</category><cell>{cell}</cell>\n   <visited>false</visited><multiplicity>1</multiplicity><comment/><image/>\n   <values>\n    <value>text: '{label}'</value>")?;
            match s.sites {
                [Some([x, y]), Some([u, v])] if x != u || y != v => {
                    writeln!(xml, "    <value>edge: ({x},{y};{u},{v})</value>")?;
                }
                [Some([x, y]), _] | [_, Some([x, y])] => {
                    writeln!(xml, "    <value>box: ({x},{y};{x},{y})</value>")?;
                }
                [None, None] => (),
            }
            xml.push_str("   </values>\n  </item>\n");
        }
        xml.push_str(" </items>\n</report-database>\n");
        Ok(xml)
    }
}
