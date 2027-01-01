//! Verification manifest for zams.result/3. The caller supplies the observed
//! policy, determinism and Git evidence. Decoding checks their consistency
//! but cannot establish ancestry without a repository.
#![forbid(unsafe_code)]

use std::fmt::Write;
use std::str::FromStr;

pub const SCHEMA: &str = "zams.result/3";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum VerificationVerdict {
    Pass,
    Fail,
    Unknown,
    Multistable,
    Vacuous,
    Incomplete,
}

impl VerificationVerdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Pass => "PASS",
            Self::Fail => "FAIL",
            Self::Unknown => "UNKNOWN",
            Self::Multistable => "MULTISTABLE",
            Self::Vacuous => "VACUOUS",
            Self::Incomplete => "INCOMPLETE",
        }
    }

    pub fn is_pass(self) -> bool {
        self == Self::Pass
    }
}

impl FromStr for VerificationVerdict {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "PASS" => Ok(Self::Pass),
            "FAIL" => Ok(Self::Fail),
            "UNKNOWN" => Ok(Self::Unknown),
            "MULTISTABLE" => Ok(Self::Multistable),
            "VACUOUS" => Ok(Self::Vacuous),
            "INCOMPLETE" => Ok(Self::Incomplete),
            _ => Err(format!("unknown verification verdict {s:?}")),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ResolvedPolicy {
    pub preset: String,
    pub customized: bool,
    pub solvpol2_sha256: Option<String>,
    pub topology_digest: Option<String>,
    pub artifact_digest: Option<String>,
    pub pruned_floating_stubs: u64,
    pub permanent_shunt_siemens: f64,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Determinism {
    pub thread_count: Option<usize>,
    pub trajectory_hash: Option<String>,
    pub fp_control_word_ok: bool,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CausalRulesLock {
    pub rules_hash_sha256: String,
    pub rules_hash_commit: String,
    pub binary_git_sha: String,
    pub ancestor_verified: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ResultV3 {
    pub schema: String,
    pub zams_version: String,
    pub git_sha: Option<String>,
    pub verdict: VerificationVerdict,
    pub resolved_policy: Option<ResolvedPolicy>,
    pub determinism: Determinism,
    pub rules_lock: Option<CausalRulesLock>,
}

/// The part of the CLI's result/2 envelope needed to build a manifest.
/// A withheld worker count must stay absent in both places.
#[derive(Clone, Copy, Debug)]
pub struct ResultV2<'a> {
    pub zams_version: &'a str,
    pub status: &'a str,
    pub exit_code: u8,
    pub threads: Option<usize>,
}

impl ResultV2<'_> {
    fn verdict(self) -> Result<VerificationVerdict, String> {
        use VerificationVerdict::*;
        Ok(match (self.status, self.exit_code) {
            ("PASS", 0) => Pass,
            ("COMPLETED", 0) => Vacuous,
            ("FAIL", 1) => Fail,
            ("INCONCLUSIVE", 5) => Unknown,
            ("ERROR", 2 | 3 | 4 | 6) => Incomplete,
            _ => return Err("invalid result/2 status and exit code".into()),
        })
    }
}

impl ResultV3 {
    pub fn from_v2(
        source: ResultV2<'_>,
        git_sha: Option<&str>,
        resolved_policy: Option<ResolvedPolicy>,
        determinism: Determinism,
        rules_lock: Option<CausalRulesLock>,
    ) -> Result<Self, String> {
        let verdict = source.verdict()?;
        if source.threads != determinism.thread_count {
            return Err("thread count differs from result/2 provenance".into());
        }
        let manifest = Self {
            schema: SCHEMA.into(),
            zams_version: source.zams_version.into(),
            git_sha: git_sha.map(str::to_owned),
            verdict,
            resolved_policy,
            determinism,
            rules_lock,
        };
        manifest.validate()?;
        Ok(manifest)
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.schema != SCHEMA {
            return Err(format!("expected {SCHEMA}"));
        }
        if self.zams_version.trim().is_empty() {
            return Err("missing version".into());
        }
        if let Some(sha) = &self.git_sha {
            if !matches!(sha.len(), 40 | 64) || !is_hex(sha) || sha.bytes().all(|b| b == b'0') {
                return Err("expected nonzero full Git object ID for git_sha".into());
            }
        }
        if let Some(policy) = &self.resolved_policy {
            policy.validate()?;
        }
        let d = &self.determinism;
        if d.thread_count.is_some_and(|n| !(1..=256).contains(&n))
            || d.trajectory_hash
                .as_deref()
                .is_some_and(|s| !is_hex(s) || s.len() != 16)
        {
            return Err("invalid thread count or trajectory hash".into());
        }
        if self.verdict.is_pass() {
            if !d.fp_control_word_ok {
                return Err("PASS requires a valid floating-point control word".into());
            }
            if self.git_sha.is_none() || d.thread_count.is_none() || d.trajectory_hash.is_none() {
                return Err("PASS requires Git identity, thread count and trajectory".into());
            }
            let policy = self
                .resolved_policy
                .as_ref()
                .ok_or("PASS requires a solver policy")?;
            if policy.solvpol2_sha256.is_none() {
                return Err("PASS requires solvpol2_sha256".into());
            }
            policy.validate_unbiased()?;
        }
        if let Some(lock) = &self.rules_lock {
            if Some(&lock.binary_git_sha) != self.git_sha.as_ref()
                || lock.rules_hash_commit.len() != lock.binary_git_sha.len()
                || !is_hex(&lock.rules_hash_commit)
                || !is_sha256(&lock.rules_hash_sha256)
            {
                return Err("invalid rules lock or binary identity mismatch".into());
            }
            if self.verdict.is_pass() && !lock.ancestor_verified {
                return Err("PASS with unverified rules lock".into());
            }
        }
        Ok(())
    }

    /// Compact JSON in schema order. Absent evidence is null. Both signs
    /// of zero encode as 0 and nonzero shunts use decimal scientific notation.
    pub fn to_json(&self) -> Result<String, String> {
        self.validate()?;
        Ok(self.encode())
    }

    /// Decode a standalone manifest or the verification fields of a full
    /// CLI document. Command-specific payloads are validated but not retained.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let mut reader = Reader(text);
        let manifest = Self::decode(&mut reader)?;
        if !reader.rest().is_empty() {
            return Err("trailing data after result/3".into());
        }
        manifest.validate()?;
        Ok(manifest)
    }
}

impl ResolvedPolicy {
    fn validate(&self) -> Result<(), String> {
        if self.preset.trim().is_empty() {
            return Err("missing solver preset".into());
        }
        if self
            .solvpol2_sha256
            .as_deref()
            .is_some_and(|s| !is_sha256(s) || s.bytes().all(|b| b == b'0'))
        {
            return Err("invalid solvpol2_sha256".into());
        }
        for value in [&self.topology_digest, &self.artifact_digest]
            .into_iter()
            .flatten()
        {
            if !is_hex(value) {
                return Err("expected non-empty hex digest".into());
            }
        }
        if !self.permanent_shunt_siemens.is_finite() || self.permanent_shunt_siemens < 0.0 {
            return Err("expected finite nonnegative permanent_shunt_siemens".into());
        }
        Ok(())
    }

    /// Apply this check to any explicit unbiased claim, even on a failed check.
    pub fn validate_unbiased(&self) -> Result<(), String> {
        if self.permanent_shunt_siemens != 0.0 {
            return Err("unbiased certification requires zero permanent_shunt_siemens".into());
        }
        Ok(())
    }
}

fn is_hex(s: &str) -> bool {
    !s.is_empty()
        && s.bytes()
            .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
}

fn is_sha256(s: &str) -> bool {
    s.len() == 64 && is_hex(s)
}

// Each field list fixes both the output order and the exact set of required
// input keys. Only the root can also contain the CLI envelope fields.
trait Json: Sized {
    fn encode(&self) -> String;
    fn decode(reader: &mut Reader<'_>) -> Result<Self, String>;
}

macro_rules! json_object {
    ($ty:ty { $($field:ident),+ $(,)? } $(; $envelope:ident)?) => {
        impl Json for $ty {
            fn encode(&self) -> String {
                let fields = [$(format!("\"{}\":{}", stringify!($field), self.$field.encode())),+];
                format!("{{{}}}", fields.join(","))
            }

            fn decode(reader: &mut Reader<'_>) -> Result<Self, String> {
                $(let mut $field = None;)+
                $(let mut $envelope = Envelope::default();)?
                reader.expect("{")?;
                loop {
                    let key = reader.string()?;
                    reader.expect(":")?;
                    match key.as_str() {
                        $(stringify!($field) if $field.is_none() => $field = Some(Json::decode(reader)?),)+
                        $(_ if $envelope.read(&key, reader)? => (),)?
                        _ => return Err(format!("duplicate or unknown field {key:?}")),
                    }
                    if reader.eat("}") {
                        break;
                    }
                    reader.expect(",")?;
                }
                let result = Self {
                    $($field: $field.ok_or(concat!("missing field ", stringify!($field)))?,)+
                };
                $($envelope.check(&result)?;)?
                Ok(result)
            }
        }
    };
}

json_object!(ResultV3 {
    schema,
    zams_version,
    git_sha,
    verdict,
    resolved_policy,
    determinism,
    rules_lock,
}; envelope);
json_object!(ResolvedPolicy {
    preset,
    customized,
    solvpol2_sha256,
    topology_digest,
    artifact_digest,
    pruned_floating_stubs,
    permanent_shunt_siemens,
});
json_object!(Determinism {
    thread_count,
    trajectory_hash,
    fp_control_word_ok
});
json_object!(CausalRulesLock {
    rules_hash_sha256,
    rules_hash_commit,
    binary_git_sha,
    ancestor_verified,
});

// Do not accept arbitrary extra manifest keys. A live document adds one
// complete, flat envelope with independently encoded status and provenance.
#[derive(Default)]
struct Envelope {
    seen: std::collections::BTreeSet<String>,
    status: String,
    exit: u8,
    version: String,
    threads: Option<Option<usize>>,
}

impl Envelope {
    fn read(&mut self, key: &str, reader: &mut Reader<'_>) -> Result<bool, String> {
        if !self.seen.insert(key.to_owned()) {
            return Err(format!("duplicate envelope field {key:?}"));
        }
        match key {
            "command" => {
                reader.string()?;
            }
            "status" => self.status = reader.string()?,
            "exit_code" => self.exit = reader.number()?.parse().map_err(|_| "invalid exit_code")?,
            "provenance" => {
                reader.expect("{")?;
                let mut keys = std::collections::BTreeSet::new();
                loop {
                    let name = reader.string()?;
                    reader.expect(":")?;
                    if !keys.insert(name.clone()) {
                        return Err("duplicate provenance field".into());
                    }
                    match name.as_str() {
                        "zams_version" => self.version = reader.string()?,
                        "threads" => self.threads = Some(Json::decode(reader)?),
                        _ => reader.skip_value(0)?,
                    }
                    if reader.eat("}") {
                        break;
                    }
                    reader.expect(",")?;
                }
            }
            "summary" if reader.rest().starts_with('{') => reader.skip_value(0)?,
            "runs" | "checks" | "diagnostics" | "artifacts" if reader.rest().starts_with('[') => {
                reader.skip_value(0)?
            }
            "total_rows" => {
                u64::decode(reader)?;
            }
            "truncated" => {
                bool::decode(reader)?;
            }
            _ => return Ok(false),
        }
        Ok(true)
    }

    fn check(&self, result: &ResultV3) -> Result<(), String> {
        if self.seen.is_empty() {
            return Ok(());
        }
        if self.seen.len() != 11
            || self.version != result.zams_version
            || self.threads != Some(result.determinism.thread_count)
        {
            return Err("incomplete CLI envelope or inconsistent provenance".into());
        }
        let source = ResultV2 {
            status: &self.status,
            exit_code: self.exit,
            zams_version: &self.version,
            threads: result.determinism.thread_count,
        };
        let expected = source.verdict()?;
        // A binding command can succeed without supplying a certifiable
        // transient (for example a static file check).
        if result.verdict != expected
            && !(expected.is_pass() && result.verdict == VerificationVerdict::Incomplete)
        {
            return Err("CLI status and verification verdict disagree".into());
        }
        Ok(())
    }
}

impl<T: Json> Json for Option<T> {
    fn encode(&self) -> String {
        self.as_ref().map_or_else(|| "null".into(), Json::encode)
    }

    fn decode(reader: &mut Reader<'_>) -> Result<Self, String> {
        if reader.eat("null") {
            Ok(None)
        } else {
            T::decode(reader).map(Some)
        }
    }
}

impl Json for VerificationVerdict {
    fn encode(&self) -> String {
        format!("\"{}\"", self.as_str())
    }

    fn decode(reader: &mut Reader<'_>) -> Result<Self, String> {
        reader.string()?.parse()
    }
}

impl Json for String {
    fn encode(&self) -> String {
        let mut out = String::with_capacity(self.len() + 2);
        out.push('"');
        for c in self.chars() {
            match c {
                '"' => out.push_str("\\\""),
                '\\' => out.push_str("\\\\"),
                '\n' => out.push_str("\\n"),
                '\r' => out.push_str("\\r"),
                '\t' => out.push_str("\\t"),
                c if c < ' ' => write!(out, "\\u{:04x}", c as u32).unwrap(),
                c => out.push(c),
            }
        }
        out.push('"');
        out
    }

    fn decode(reader: &mut Reader<'_>) -> Result<Self, String> {
        reader.string()
    }
}

impl Json for bool {
    fn encode(&self) -> String {
        self.to_string()
    }

    fn decode(reader: &mut Reader<'_>) -> Result<Self, String> {
        if reader.eat("true") {
            Ok(true)
        } else if reader.eat("false") {
            Ok(false)
        } else {
            Err("expected boolean".into())
        }
    }
}

impl Json for u64 {
    fn encode(&self) -> String {
        self.to_string()
    }

    fn decode(reader: &mut Reader<'_>) -> Result<Self, String> {
        reader.number()?.parse().map_err(|_| "expected u64".into())
    }
}

impl Json for usize {
    fn encode(&self) -> String {
        self.to_string()
    }

    fn decode(reader: &mut Reader<'_>) -> Result<Self, String> {
        reader
            .number()?
            .parse()
            .map_err(|_| "expected usize".into())
    }
}

impl Json for f64 {
    fn encode(&self) -> String {
        if *self == 0.0 {
            "0".into()
        } else {
            format!("{self:e}")
        }
    }

    fn decode(reader: &mut Reader<'_>) -> Result<Self, String> {
        let token = reader.number()?;
        let value: f64 = token.parse().map_err(|_| "invalid number")?;
        // Never allow a nonzero shunt to underflow into an unbiased claim.
        let significand = token.split(['e', 'E']).next().unwrap();
        if !value.is_finite()
            || (value == 0.0 && significand.bytes().any(|b| matches!(b, b'1'..=b'9')))
        {
            return Err("number outside binary64 range".into());
        }
        Ok(value)
    }
}

struct Reader<'a>(&'a str);

impl<'a> Reader<'a> {
    fn rest(&mut self) -> &'a str {
        self.0 = self.0.trim_start_matches([' ', '\t', '\n', '\r']);
        self.0
    }

    fn eat(&mut self, token: &str) -> bool {
        if let Some(rest) = self.rest().strip_prefix(token) {
            self.0 = rest;
            true
        } else {
            false
        }
    }

    fn expect(&mut self, token: &str) -> Result<(), String> {
        if !self.eat(token) {
            return Err(format!("expected {token:?}"));
        }
        Ok(())
    }

    // Bound nesting and consume the full JSON grammar, even for discarded
    // payloads. Braces and escaped quotes inside strings are not delimiters.
    fn skip_value(&mut self, depth: usize) -> Result<(), String> {
        if depth >= 128 {
            return Err("excessive CLI payload nesting".into());
        }
        if self.rest().starts_with('"') {
            self.string()?;
        } else if self.eat("{") {
            if !self.eat("}") {
                loop {
                    self.string()?;
                    self.expect(":")?;
                    self.skip_value(depth + 1)?;
                    if self.eat("}") {
                        break;
                    }
                    self.expect(",")?;
                }
            }
        } else if self.eat("[") {
            if !self.eat("]") {
                loop {
                    self.skip_value(depth + 1)?;
                    if self.eat("]") {
                        break;
                    }
                    self.expect(",")?;
                }
            }
        } else if !self.eat("true") && !self.eat("false") && !self.eat("null") {
            self.number()?;
        }
        Ok(())
    }

    fn number(&mut self) -> Result<&'a str, String> {
        fn digits(s: &str) -> Result<&str, String> {
            let tail = s.trim_start_matches(|c: char| c.is_ascii_digit());
            if tail.len() == s.len() {
                return Err("missing digits in JSON number".into());
            }
            Ok(tail)
        }

        let start = self.rest();
        let unsigned = start.strip_prefix('-').unwrap_or(start);
        let mut tail = match unsigned.strip_prefix('0') {
            Some(tail) => tail,
            None => digits(unsigned)?,
        };
        if let Some(fraction) = tail.strip_prefix('.') {
            tail = digits(fraction)?;
        }
        if let Some(exponent) = tail.strip_prefix(['e', 'E']) {
            tail = digits(exponent.strip_prefix(['+', '-']).unwrap_or(exponent))?;
        }
        self.0 = tail;
        Ok(&start[..start.len() - tail.len()])
    }

    fn next(&mut self) -> Result<char, String> {
        let c = self.0.chars().next().ok_or("unterminated JSON string")?;
        self.0 = &self.0[c.len_utf8()..];
        Ok(c)
    }

    fn hex_quad(&mut self) -> Result<u16, String> {
        let mut value = 0;
        for _ in 0..4 {
            value = (value << 4) | self.next()?.to_digit(16).ok_or("invalid hex digit")? as u16;
        }
        Ok(value)
    }

    fn unicode_escape(&mut self) -> Result<char, String> {
        let first = self.hex_quad()?;
        if (0xd800..=0xdbff).contains(&first) {
            self.0 = self.0.strip_prefix("\\u").ok_or("missing low surrogate")?;
            let second = self.hex_quad()?;
            return char::decode_utf16([first, second])
                .next()
                .unwrap()
                .map_err(|_| "invalid surrogate pair".into());
        }
        char::from_u32(first.into()).ok_or_else(|| "invalid Unicode escape".into())
    }

    fn string(&mut self) -> Result<String, String> {
        self.expect("\"")?;
        let mut out = String::new();
        loop {
            out.push(match self.next()? {
                '"' => return Ok(out),
                '\\' => match self.next()? {
                    c @ ('"' | '\\' | '/') => c,
                    'n' => '\n',
                    'r' => '\r',
                    't' => '\t',
                    'b' => '\x08',
                    'f' => '\x0c',
                    'u' => self.unicode_escape()?,
                    _ => return Err("invalid JSON escape".into()),
                },
                c if c < ' ' => return Err("unescaped control in JSON string".into()),
                c => c,
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use VerificationVerdict::*;

    fn manifest(verdict: VerificationVerdict) -> ResultV3 {
        ResultV3 {
            schema: SCHEMA.into(),
            zams_version: "0.77.0".into(),
            git_sha: Some("a".repeat(40)),
            verdict,
            resolved_policy: Some(ResolvedPolicy {
                preset: "cx".into(),
                customized: false,
                solvpol2_sha256: Some("1".repeat(64)),
                topology_digest: None,
                artifact_digest: None,
                pruned_floating_stubs: u64::MAX,
                permanent_shunt_siemens: 0.0,
            }),
            determinism: Determinism {
                thread_count: Some(4),
                trajectory_hash: Some("fedcba9876543210".into()),
                fp_control_word_ok: true,
            },
            rules_lock: None,
        }
    }

    #[test]
    fn only_pass_receives_credit() {
        for (verdict, label) in [
            (Pass, "PASS"),
            (Fail, "FAIL"),
            (Unknown, "UNKNOWN"),
            (Multistable, "MULTISTABLE"),
            (Vacuous, "VACUOUS"),
            (Incomplete, "INCOMPLETE"),
        ] {
            let result = manifest(verdict);
            let text = result.to_json().unwrap();
            assert!(text.contains(&format!(r#""verdict":"{label}""#)));
            assert_eq!(ResultV3::from_json(&text).unwrap(), result);
            assert_eq!(verdict.is_pass(), label == "PASS");
        }
    }

    #[test]
    fn canonical_order_numbers_and_nulls() {
        let expected = concat!(
            r#"{"schema":"zams.result/3","zams_version":"0.77.0","#,
            r#""git_sha":"aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa","verdict":"PASS","#,
            r#""resolved_policy":{"preset":"cx","customized":false,"solvpol2_sha256":"1111111111111111111111111111111111111111111111111111111111111111","#,
            r#""topology_digest":null,"artifact_digest":null,"pruned_floating_stubs":18446744073709551615,"#,
            r#""permanent_shunt_siemens":0},"determinism":{"thread_count":4,"#,
            r#""trajectory_hash":"fedcba9876543210","fp_control_word_ok":true},"rules_lock":null}"#,
        );
        assert_eq!(manifest(Pass).to_json().unwrap(), expected);
        let reordered = expected
            .replace(r#","rules_lock":null"#, "")
            .replacen('{', " \n{ \"rules_lock\" : null, ", 1)
            .replace(":0}", ":-0.0e+1}");
        assert_eq!(
            ResultV3::from_json(&reordered).unwrap().to_json().unwrap(),
            expected
        );
    }

    #[test]
    fn round_trip_escapes_and_lock_identity() {
        let mut result = manifest(Pass);
        let policy = result.resolved_policy.as_mut().unwrap();
        policy.customized = true;
        policy.solvpol2_sha256 = Some("1".repeat(64));
        policy.topology_digest = Some("0123".into());
        policy.artifact_digest = Some("abc".into());
        result.zams_version.push_str("Ω💡");
        result.rules_lock = Some(CausalRulesLock {
            rules_hash_sha256: "2".repeat(64),
            rules_hash_commit: "b".repeat(40),
            binary_git_sha: result.git_sha.clone().unwrap(),
            ancestor_verified: true,
        });
        let canonical = result.to_json().unwrap();
        let escaped = canonical.replace('💡', r"\ud83d\udca1");
        assert_eq!(ResultV3::from_json(&escaped).unwrap(), result);
        for bad in [r"\ud83d", r"\udca1", r"\ud83d\u0061", r"\q", "\n"] {
            assert!(ResultV3::from_json(&canonical.replace('💡', bad)).is_err());
        }
        let other_binary = canonical.replacen(result.git_sha.as_ref().unwrap(), &"c".repeat(40), 1);
        assert!(ResultV3::from_json(&other_binary).is_err());
        result.rules_lock.as_mut().unwrap().ancestor_verified = false;
        assert!(result.to_json().is_err());
    }

    #[test]
    fn rejects_wrong_schema_labels_fields_types_and_trailing_data() {
        let text = manifest(Pass).to_json().unwrap();
        for (old, bad) in [
            ("zams.result/3", "zams.result/2"),
            ("PASS", "pass"),
            ("fp_control_word_ok\":true", "fp_control_word_ok\":false"),
            ("topology_digest\":null", "topology_digest\":\"\""),
            ("artifact_digest\":null", "artifact_digest\":\"xz\""),
            ("PASS", "COMPLETED"),
            ("PASS", "INCONCLUSIVE"),
            (r#""preset":"cx","#, ""),
            (r#""preset":"cx""#, r#""preset":"cx","pr\u0065set":"ax""#),
            (r#""rules_lock":null"#, r#""rules_lock":null,"extra":1"#),
            ("false", "0"),
            ("null", r#""null""#),
            ("18446744073709551615", "18446744073709551616"),
            ("thread_count\":4", "thread_count\":4.0"),
        ] {
            let invalid = text.replace(old, bad);
            assert!(ResultV3::from_json(&invalid).is_err(), "{invalid}");
        }
        assert!(ResultV3::from_json(&(text + " {}")).is_err());
    }

    #[test]
    fn shunt_must_be_finite_and_zero_for_unbiased_claims() {
        let mut result = manifest(Pass);
        let json = result.to_json().unwrap();
        for token in [
            "NaN",
            "Infinity",
            "-Infinity",
            "1e999",
            "1e-999",
            "01",
            ".0",
            "0.",
            "+0",
            "1e-12",
        ] {
            let invalid = json.replace(":0}", &format!(":{token}}}"));
            assert!(ResultV3::from_json(&invalid).is_err(), "{token}");
        }
        result
            .resolved_policy
            .as_mut()
            .unwrap()
            .permanent_shunt_siemens = 1e-12;
        assert!(result.to_json().is_err());
        result.verdict = Incomplete;
        assert!(result
            .resolved_policy
            .as_ref()
            .unwrap()
            .validate_unbiased()
            .is_err());
        for shunt in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0] {
            result
                .resolved_policy
                .as_mut()
                .unwrap()
                .permanent_shunt_siemens = shunt;
            assert!(result.to_json().is_err());
        }
        for shunt in [f64::from_bits(1), 1e-12, f64::MAX] {
            result
                .resolved_policy
                .as_mut()
                .unwrap()
                .permanent_shunt_siemens = shunt;
            assert_eq!(
                ResultV3::from_json(&result.to_json().unwrap()).unwrap(),
                result
            );
        }
    }

    #[test]
    fn pass_requires_observed_provenance() {
        for missing in 0..7 {
            let mut r = manifest(Pass);
            match missing {
                0 => r.git_sha = Some("0".repeat(40)),
                1 => r.git_sha = None,
                2 => r.resolved_policy = None,
                3 => r.resolved_policy.as_mut().unwrap().solvpol2_sha256 = None,
                4 => r.resolved_policy.as_mut().unwrap().solvpol2_sha256 = Some("0".repeat(64)),
                5 => r.determinism.thread_count = None,
                _ => r.determinism.trajectory_hash = None,
            }
            assert!(r.to_json().is_err());
            assert!(ResultV3::from_json(&r.encode()).is_err());
        }
    }

    #[test]
    fn upgrade_preserves_v2_provenance_and_checked_status() {
        let expected = manifest(Pass);
        let upgrade = |status, exit_code, threads| {
            ResultV3::from_v2(
                ResultV2 {
                    zams_version: "0.77.0",
                    status,
                    exit_code,
                    threads,
                },
                expected.git_sha.as_deref(),
                expected.resolved_policy.clone(),
                expected.determinism.clone(),
                None,
            )
        };
        for (status, exit, verdict) in [
            ("PASS", 0, Pass),
            ("COMPLETED", 0, Vacuous),
            ("FAIL", 1, Fail),
            ("INCONCLUSIVE", 5, Unknown),
            ("ERROR", 2, Incomplete),
            ("ERROR", 3, Incomplete),
            ("ERROR", 4, Incomplete),
            ("ERROR", 6, Incomplete),
        ] {
            assert_eq!(upgrade(status, exit, Some(4)).unwrap(), manifest(verdict));
        }
        assert!(upgrade("COMPLETED", 0, None).is_err());
        assert!(upgrade("PASS", 1, Some(4)).is_err());
        assert!(upgrade("PASS", 0, Some(1)).is_err());
    }
}
