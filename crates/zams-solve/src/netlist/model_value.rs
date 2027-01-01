//! Only .model declarations use this grammar. Quoting groups an operand,
//! while the selected model determines whether that operand is an expression.
use super::{error, ModelCard, Result};
use zams_osdi::ParamType;

/// One complete lexical operand, with its outer delimiters removed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModelToken<'a> {
    Bare(&'a str),
    Braced(&'a str),
    SQuoted(&'a str),
    DQuoted(&'a str),
}

impl<'a> ModelToken<'a> {
    pub fn lex(raw: &'a str) -> Self {
        let s = raw.trim();
        for (open, close) in [('{', '}'), ('\'', '\''), ('"', '"')] {
            if let Some(inner) = s.strip_prefix(open).and_then(|s| s.strip_suffix(close)) {
                // A sum of groups is still a bare expression.
                if open == '{' {
                    let mut depth = 0;
                    for c in inner.chars() {
                        match c {
                            '{' => depth += 1,
                            '}' if depth == 0 => return Self::Bare(s),
                            '}' => depth -= 1,
                            _ => (),
                        }
                    }
                    return Self::Braced(inner);
                }
                if !inner.contains(close) {
                    return if open == '"' {
                        Self::DQuoted(inner)
                    } else {
                        Self::SQuoted(inner)
                    };
                }
            }
        }
        Self::Bare(s)
    }

    /// The common double-quoted HSA operand may itself be wrapped in braces.
    pub fn text(self) -> &'a str {
        match self {
            Self::Braced(s) => match Self::lex(s) {
                Self::DQuoted(inner) | Self::SQuoted(inner) => inner,
                _ => s.trim(),
            },
            Self::Bare(s) | Self::SQuoted(s) | Self::DQuoted(s) => s,
        }
    }
}

/// A declaration can select a family with a parameterized LEVEL at any position.
pub struct ModelSchema<'a> {
    kind: &'a str,
    level: Option<f64>,
    pub version: Option<&'a str>,
}

impl<'a> ModelSchema<'a> {
    pub fn new(kind: &'a str, level: Option<f64>, version: Option<&'a str>) -> Self {
        Self {
            kind,
            level,
            version,
        }
    }

    pub fn bsim3(&self) -> bool {
        zams_osdi::mos::is_bsim3(self.kind)
            || (matches!(self.kind, "nmos" | "pmos") && matches!(self.level, Some(8. | 49. | 53.)))
    }

    /// Unknown fields are deferred until an OSDI provider is selected.
    pub fn parameter(&self, key: &str) -> Option<ParamType> {
        use ParamType::*;
        match key {
            "version" => return Some(Version),
            // 103.6 is a valid PSP selector. The router maps it to the major
            // integer family before writing the descriptor.
            "level" => return Some(Real),
            _ => (),
        }
        match self.kind {
            "r" | "res" | "c" => passive_parameter(self.kind, key).map(|(_, ty)| ty),
            "d" | "diode" => super::diode_parameter(key).ok().map(|_| Real),
            "cap" => passive_parameter("c", key).map(|(_, ty)| ty),
            "l" | "ind" => matches!(key, "l" | "ind" | "tc1" | "tc2" | "tnom").then_some(Real),
            "sw" => matches!(key, "ron" | "roff" | "vt" | "vh").then_some(Real),
            "csw" => matches!(key, "ron" | "roff" | "it" | "ih").then_some(Real),
            "ltra" => matches!(key, "r" | "l" | "g" | "c" | "len" | "rs" | "gd").then_some(Real),
            // The Spectre front end transports analysis operands (including
            // indexed grids and PAC phasors) through synthetic model cards.
            "grid" | "__cli_port" | "__cli_mtline" | "mtl" => Some(Real),
            kind if zams_osdi::mos::is_psp103(kind)
                && matches!(key, "vfbo" | "off" | "rgo" | "rint" | "swgeo") =>
            {
                Some(Real)
            }
            "bsimcmg_va" | "hisimhv_va" if matches!(key, "vsat" | "phig") => Some(Real),
            "njf" | "pjf" => numeric_field(JFET, key),
            "npn" | "pnp" => numeric_field(BJT, key),
            "__cli_nmos1" | "__cli_pmos1" => numeric_field(MOS1, key),
            "nmos" | "pmos" if self.level.is_none_or(|x| x == 1.) => numeric_field(MOS1, key),
            "et" if matches!(key, "rth" | "cth") => Some(Real),
            // Bin selection precedes descriptor loading. Other compact-model
            // names (e.g. VTH0) must not leak into unrelated OSDI schemas.
            _ if matches!(key, "lmin" | "lmax" | "wmin" | "wmax") => Some(Real),
            // Polarity and the thermal pin are routed before loading the BJT
            // provider. Leave its remaining fields to the actual descriptor.
            kind if zams_osdi::vbic_module(kind).is_some()
                || kind.eq_ignore_ascii_case("hicuml2va") =>
            {
                match key {
                    "type" => Some(Int),
                    "tnom" | "tref" | "rth" | "cth" | "sw_et" | "selft" => Some(Real),
                    _ => None,
                }
            }
            kind if !(self.bsim3()
                || zams_osdi::mos::is_bsim4(kind)
                || zams_osdi::mos::is_psp103(kind)
                || matches!(
                    kind,
                    "nmos"
                        | "pmos"
                        | "mos4"
                        | "bsimbulk"
                        | "bsimcmg_va"
                        | "bsimsoi_va"
                        | "hisimhv_va"
                )) =>
            {
                None
            }
            _ if matches!(
                key,
                "type"
                    | "devtype"
                    | "binunit"
                    | "mobmod"
                    | "capmod"
                    | "igcmod"
                    | "igbmod"
                    | "diomod"
                    | "rdsmod"
                    | "geomod"
                    | "rgeomod"
                    | "rbodymod"
                    | "rgatemod"
                    | "permod"
                    | "acnqsmod"
                    | "trnqsmod"
                    | "fnoimod"
                    | "tnoimod"
                    | "tempmod"
                    | "gidlmod"
            ) =>
            {
                Some(Int)
            }
            _ if matches!(
                key,
                "tnom"
                    | "tref"
                    | "vth0"
                    | "vtho"
                    | "vfb"
                    | "rth"
                    | "cth"
                    | "nfin"
                    | "sw_et"
                    | "selft"
            ) =>
            {
                Some(Real)
            }
            // SKY130 BSIM3 bins use local parameters and statistical draws
            // in these fields. Evaluate them in the declaring scope before
            // the selected bin is passed to the descriptor.
            _ if self.bsim3() && matches!(key, "tox" | "cjswg") => Some(Real),
            _ if self.bsim3()
                || zams_osdi::mos::is_bsim4(self.kind)
                || matches!(self.kind, "nmos" | "pmos")
                    && matches!(self.level, Some(14. | 54.)) =>
            {
                bsim_parameter(key).then_some(Real)
            }
            _ => None,
        }
    }
}

// Closed native vocabularies. Reject unsupported fields before entering
// the numeric evaluator, including in the front end's model renderer.
const MOS1: &str = "af cbd cbs cgbo cgdo cgso cj cjsw cox delvt0 delvto fc gamma gmin is js kf kp lambda ld level mj
mjsw nlev nss nsub pb phi rd rs rsh tnom tox tpg u0 uo vt0 vth vto wd xj xqc";
const BJT: &str = "af bf br cbcp cbep ccsp cjc cje cjs ctc cte cts dcap eg fc gap1 gap2 ibc ikf ikr irb is isc ise iss
itf kf level mjc mje mjs nc ne nf nkf nr ns ptf rb rbm rc re subs tbf1 tbf2 tbr1 tbr2 tf tikf1 tikf2
tikr1 tikr2 tirb1 tirb2 tis1 tis2 tisc1 tisc2 tise1 tise2 tiss1 tiss2 titf1 titf2 tlev tlevc tmjc1
tmjc2 tmje1 tmje2 tmjs1 tmjs2 tnc1 tnc2 tne1 tne2 tnf1 tnf2 tnom tnr1 tnr2 tns1 tns2 tr trb1 trb2
trc1 trc2 tre1 tre2 tref trm1 trm2 ttf1 ttf2 ttr1 ttr2 tvaf1 tvaf2 tvar1 tvar2 tvjc tvje tvjs vaf
var vjc vje vjs vtf xcjc xtb xtf xti";
const JFET: &str =
    "af b beta betatce bex cgd cgs eg fc is kf lambda level n nlev pb rd rs tcv tnom tref vt0 vto
vtotc xti";

fn numeric_field(fields: &str, key: &str) -> Option<ParamType> {
    fields
        .split_ascii_whitespace()
        .any(|k| k == key)
        .then_some(ParamType::Real)
}

// Model inputs consumed by the native BSIM equations. Additional descriptor
// fields are kept as text until their provider has been selected.
fn bsim_parameter(key: &str) -> bool {
    const REAL: &str = "
        width length js cj cjsw pb mj mjsw minsd $mfactor ad as l w m nf sa sb sd sc sca scb scc min pd ps nrd nrs delvto delvt0 mulu0 dtemp
        toxe toxm toxp toxref dtox epsrox xj ngate ndep nsd nsub phin gamma1 gamma2 vbx vbm xt
        k1 k2 k3 k3b w0 lpe0 lpeb dvt0 dvt1 dvt2 dvt0w dvt1w dvt2w dvtp0 dvtp1 dvtp2 dvtp3
        dvtp4 dvtp5 dsub drout vth0 vtho ua ua1 ub ub1 uc uc1 ud ud1 up lp u0 eu ute voff
        voffl minv minvcv fprout pdits pditsd pditsl delta rdsw rdswmin rdw rdwmin rsw rswmin
        prwg prwb prt eta0 etab pclm pdiblc1 pdiblc2 pdiblcb pscbe1 pscbe2 pvag wr dwg dwb
        b0 b1 alpha0 alpha1 beta0 agidl bgidl cgidl egidl fgidl kgidl rgidl agisl bgisl cgisl
        egisl fgisl kgisl rgisl aigc bigc cigc aigsd bigsd cigsd aigbacc bigbacc cigbacc
        aigbinv bigbinv cigbinv nigc nigbacc nigbinv ntox eigbinv pigcd poxedge xrcrg1 xrcrg2
        lambda vtl xn lc vfbsdoff tvfbsdoff tvoff tvoffcv tnfactor teta0 vfb cgso cgdo cgbo
        xpart rsh jss jsws jswgs jsd jswd jswgd pbs pbsws pbswgs pbd pbswd pbswgd
        mjs mjsws mjswgs mjd mjswd mjswgd cjs cjsws cjswgs cjd cjswd cjswgd njs njd xtis xtid
        lint ll lln lw lwn lwl lmin lmax wint wl wln ww wwn wwl wmin wmax lodk2 xw xl
        llc lwc lwlc wlc wwc wwlc dwc dlc dwj dlcig cgsl cgdl ckappas ckappad cf clc cle
        vfbcv acde moin noff voffcv voffcvl ados bdos dmcg dmci dmdg dmcgt xgw xgl rshg ngcon
        ijthdfwd ijthsfwd ijthdrev ijthsrev xjbvd xjbvs bvd bvs gbmin rbdb rbpb rbps rbpd rbsb
        tcj tcjsw tcjswg tpb tpbsw tpbswg saref sbref wlod ku0 kvsat kvth0 tku0 llodku0
        wlodku0 llodvth wlodvth stk2 steta0 lodeta0 web wec kvth0we k2we ku0we scref wpemod
        noia noib noic em ef af kf tnoia tnoib rnoia rnoib ntnoi lintnoi paramchk mtrlmod
        cvchargemod gidlclamp cdsc cdscb cdscd cit nfactor vsat at a0 ags a1 a2 keta ketac
        mult_i mult_q kt1 kt1l kt2 jtss jtsd jtssws jtsswd jtsswgs jtsswgd
        njts njtsd njtssw njtsswd njtsswg njtsswgd xtss xtsd xtssws xtsswd xtsswgs xtsswgd
        tnjts tnjtsd tnjtssw tnjtsswd tnjtsswg tnjtsswgd vtss vtsd vtssws vtsswd vtsswgs vtsswgd jtweff";
    static KEYS: std::sync::LazyLock<std::collections::HashSet<&str>> =
        std::sync::LazyLock::new(|| REAL.split_ascii_whitespace().collect());
    KEYS.contains(key)
        || key
            .strip_prefix(['l', 'w', 'p'])
            .is_some_and(|k| KEYS.contains(k))
}

/// Canonical passive fields shared by the compact and hierarchical readers
/// and the CLI's lazy passive binder.
pub fn passive_parameter<'a>(kind: &str, key: &'a str) -> Option<(&'a str, ParamType)> {
    use ParamType::*;
    let name = match (kind, key) {
        (_, "w") => "defw",
        (_, "tc1" | "tc2" | "tnom" | "defw" | "narrow" | "short") => key,
        ("r" | "res", "r") => "res",
        ("r" | "res", "tc1r") => "tc1",
        ("r" | "res", "tc2r") => "tc2",
        ("r" | "res", "tref") => "tnom",
        ("r" | "res", "noisy") => "isnoisy",
        (
            "r" | "res",
            "rsh" | "res" | "dlr" | "dl" | "dw" | "kf" | "af" | "ef" | "sw_et" | "isnoisy"
            | "noise",
        ) => key,
        ("c", "cox") => "cj",
        ("c", "capsw") => "cjsw",
        ("c", "cap" | "cj" | "cjsw") => key,
        _ => return None,
    };
    Some((
        name,
        if matches!(name, "sw_et" | "isnoisy" | "noise") {
            Int
        } else {
            Real
        },
    ))
}

impl ModelCard {
    pub(super) fn push_parameter(&mut self, key: String, ty: ParamType, value: f64) -> Result<()> {
        let value = ty.numeric(value).ok_or_else(|| {
            error(format!(
                "expected integer model parameter {key}, got {value}"
            ))
        })?;
        self.numeric.push((key, value));
        Ok(())
    }
}

impl super::SpiceDeck {
    /// Bind a front end's model before analyses enumerate its numeric inputs.
    /// Keep unknowns separate from the fields written to the descriptor.
    pub fn bind_descriptor(
        &mut self,
        name: &str,
        lib: &zams_osdi::OsdiLibrary,
        descriptor: &str,
        mut warn: impl FnMut(String),
    ) -> Result<()> {
        let mut opaque = Vec::new();
        let card = self.project_descriptor(name, lib, descriptor, |warning, field| {
            warn(warning);
            opaque.push(field);
        })?;
        if !opaque.is_empty() {
            self.opaque_model_parameters.insert(name.to_owned(), opaque);
        }
        self.models.insert(name.to_owned(), card);
        Ok(())
    }

    /// The solver can also project a card on first use, leaving the original
    /// and its declaration scope intact.
    pub(super) fn project_descriptor(
        &self,
        name: &str,
        lib: &zams_osdi::OsdiLibrary,
        descriptor: &str,
        mut unknown: impl FnMut(String, (String, String)),
    ) -> Result<ModelCard> {
        let mut card = self
            .models
            .get(name)
            .ok_or_else(|| error(format!("unknown model {name}")))?
            .clone();
        let empty = Default::default();
        let scope = self.model_scopes.get(name).unwrap_or(&empty);
        for (key, text) in std::mem::take(&mut card.strings) {
            match (key.as_str(), lib.parameter_type(descriptor, &key)) {
                ("version", _) | (_, Some(ParamType::Str | ParamType::Version)) => {
                    card.strings.push((key, text));
                }
                (_, Some(ty @ (ParamType::Real | ParamType::Int))) => {
                    let x = super::expr::value(&text, scope)
                        .map_err(|e| super::parameter_error(&key, &text, e))?;
                    card.push_parameter(key, ty, x)?;
                }
                (_, None) => {
                    let origin = self.model_origins.get(name);
                    let local = name.rsplit('.').next().unwrap_or(name);
                    let warning = error(format!(".model {local}: unknown {descriptor} model parameter {key}, preserving as opaque text"));
                    unknown(super::located(origin, warning).to_string(), (key, text));
                }
            }
        }
        Ok(card)
    }
}

#[cfg(test)]
mod tests {
    use crate::{parse_netlist, parse_spice_str, CircuitBuilder, Result};

    #[test]
    fn lexical_delimiters_do_not_select_the_parameter_type() -> Result<()> {
        for expr in [
            "-a/2-b/2",
            "{-a/2-b/2}",
            "'-a/2-b/2'",
            r#""-a/2-b/2""#,
            r#"{"-a/2-b/2"}"#,
        ] {
            let body = format!(
                ".param rp=100 a=1 b=1 slope=0\n.model film r rsh=rp tc1r=slope dw={expr} custom={{missing+1}}\nR1 a 0 film l=10 w=6\nI1 0 a 1"
            );
            let c = parse_netlist(&body)?;
            let bias = c.dc(0., &Default::default())?;
            assert!((bias[c.node("a").unwrap().0] - 125.).abs() < 1e-10);
            let deck = parse_spice_str(&format!("title\n{body}"), None)?;
            let model = &deck.models["film"];
            assert_eq!(model.value("dw"), Some(-1.));
            assert_eq!(model.strings, [("custom".into(), "{missing+1}".into())]);
        }
        Ok(())
    }

    #[test]
    fn late_level_and_version_select_the_model_before_numeric_fields() -> Result<()> {
        let deck = parse_spice_str(
            r#"title
.param base=50
.model fet nmos vth0="base/100" capmod={"base-48"} opaque=002.30 version=4.50 level="base+4"
.model other nmos version={"4.8.2"} level=54"#,
            None,
        )?;
        let card = &deck.models["fet"];
        assert_eq!(card.value("vth0"), Some(0.5));
        assert_eq!(card.value("capmod"), Some(2.));
        assert_eq!(
            card.strings,
            [
                ("opaque".into(), "002.30".into()),
                ("version".into(), "4.50".into())
            ]
        );
        assert_eq!(
            deck.models["other"].strings,
            [("version".into(), "4.8.2".into())]
        );
        Ok(())
    }

    #[test]
    fn descriptor_binds_aliases_in_the_declaration_scope_and_preserves_string_spelling(
    ) -> Result<()> {
        let lib = CircuitBuilder::mock_osdi_library("resistor")?;
        let mut deck = parse_spice_str(
            r#"title
.subckt cell p a=1
.model film resistor resistance="a+1" scale={"a*2"} label="0003.20" extra={missing}
N1 p 0 film
.ends
X1 n cell a=3
X2 m cell a=5
.model bad resistor scale="1/2""#,
            None,
        )?;
        for (name, a) in [("x1.film", 3.), ("x2.film", 5.)] {
            let mut warnings = Vec::new();
            deck.bind_descriptor(name, &lib, "resistor", |w| warnings.push(w))?;
            assert_eq!(warnings.len(), 1);
            let bound = &deck.models[name];
            assert_eq!(bound.value("resistance"), Some(a + 1.));
            assert_eq!(bound.value("scale"), Some(a * 2.));
            assert_eq!(bound.strings, [("label".into(), "0003.20".into())]);
            assert_eq!(
                deck.opaque_model_parameters[name],
                [("extra".into(), "missing".into())]
            );
        }
        let err = deck
            .bind_descriptor("bad", &lib, "resistor", |_| {})
            .unwrap_err();
        assert!(
            err.to_string()
                .contains("expected integer model parameter scale"),
            "{err}"
        );
        Ok(())
    }
}
