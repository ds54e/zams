//! Shared classification before dialect-specific argument binding.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Analysis {
    Op,
    Dc,
    Ac,
    Noise,
    Sp,
    Tran,
    Tf,
    Sens,
    Four,
    Stb,
    Xf,
    Hb,
    Pss,
    Pnoise,
    Hbxf,
}
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Dialect {
    Both,
    Spice,
    Spectre,
}
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Scope {
    Card,
    Option,
    Master,
    Statement,
    Named,
}
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Disposition {
    Execute(Analysis),
    Configure,
    Advisory,
    BareFlag,
    Table,
    Reject(&'static str),
}
pub(crate) struct Row {
    pub name: &'static str,
    pub dialect: Dialect,
    pub scope: Scope,
    pub disposition: Disposition,
}
use Analysis::*;
use Disposition::*;
macro_rules! vocabulary {
    ($($dialect:ident $scope:ident $d:expr => [$($name:literal),*];)*) => {
        &[$($(Row {
            name: $name,
            dialect: Dialect::$dialect,
            scope: Scope::$scope,
            disposition: $d,
        },)*)*]
    };
}

pub(crate) static ROWS: &[Row] = vocabulary! {
    Both Card Execute(Op) => ["op"];
    Both Card Execute(Dc) => ["dc"];
    Both Card Execute(Ac) => ["ac"];
    Both Card Execute(Noise) => ["noise"];
    Both Card Execute(Sp) => ["sp"];
    Both Card Execute(Tran) => ["tran"];
    Both Card Execute(Tf) => ["tf"];
    Both Card Execute(Sens) => ["sens"];
    Both Card Execute(Four) => ["four", "fourier"];
    Both Card Execute(Stb) => ["stb", "lstb"];
    Both Card Execute(Xf) => ["xf"];
    Both Card Execute(Hb) => ["hb"];
    Both Card Execute(Pss) => ["pss"];
    Both Card Execute(Pnoise) => ["pnoise", "hbnoise"];
    Both Card Execute(Hbxf) => ["hbxf"];
    Both Card Reject("run separately") => [
        "pz", "pac", "hbac", "pxf", "envlp", "disto", "fft", "mc", "dcmatch", "acmatch",
        "tranmatch", "stbmatch", "hbmatch", "qpxf", "qpac"
    ];
    Spice Card Configure => [
        "control", "run", "measure", "meas", "alter", "data", "else", "elseif", "end", "endc",
        "enddata", "endif", "endl", "ends", "func", "global", "if", "inc", "include", "lib",
        "model", "option", "options", "param", "params", "soa", "assert", "biaschk", "step",
        "subckt", "macro", "eom", "title", "temp", "trannoise", "save", "probe", "print", "ic",
        "nodeset", "vec"
    ];
    Spice Card Advisory => ["plot", "width"];
    Spice Option Configure => [
        "wnflag", "res2dw", "post", "accurate", "probe", "ingold", "plotwinsize", "maxord",
        "savecurrents", "temp", "tnom", "scale", "reltol", "epsmin", "inilim", "abstol",
        "vntol", "gmin", "rshunt", "cshunt", "defw", "itl1", "method", "errpreset", "trtol",
        "chgtol", "switch", "trannoise_fmax", "trannoise_seed", "trannoise_scale",
        "trannoise_flicker", "trannoise_ticer", "parhier", "portnoise"
    ];
    Spice Option BareFlag => ["savecurrent"];
    Spice Option Advisory => [
        "klu", "parser", "warn", "acct", "noacct", "list", "node", "opts", "nopage", "sparse",
        "itl4", "numdgt", "pivtol", "gminsteps", "interp"
    ];
    Spectre Option Advisory => ["rforce", "pivrel"];
    Spectre Option Configure => [
        "scale", "save", "currents", "reltol", "vabstol", "iabstol", "temp", "tnom", "gmin"
    ];
    Spectre Statement Configure => [
        "simulator", "global", "parameters", "inline", "subckt", "ends", "model", "include",
        "ic", "nodeset", "save", "statistics", "process", "mismatch", "truncate", "vary",
        "correlate", "alter", "altergroup", "amsd"
    ];
    Spectre Named Configure => ["info", "options", "sweep", "alter", "altergroup"];
    Spectre Named Table => ["paramset"];
    Spectre Master Configure => [
        "resistor", "capacitor", "inductor", "vsource", "isource", "diode", "port", "iprobe",
        "tline", "mtline", "nport", "vcvs", "vccs", "ccvs", "cccs", "svcvs", "svccs", "relay",
        "bsource"
    ];
};
pub(crate) fn lookup(name: &str, dialect: Dialect, scope: Scope) -> Option<&'static Row> {
    ROWS.iter().find(|r| {
        r.scope == scope && (r.dialect == Dialect::Both || r.dialect == dialect) && r.name == name
    })
}
pub(crate) fn table_header(text: &str) -> bool {
    let Some((_, tail)) = text.split_once(char::is_whitespace) else {
        return false;
    };
    tail.strip_suffix('{').is_some_and(|name| {
        lookup(name.trim(), Dialect::Spectre, Scope::Named)
            .is_some_and(|row| row.disposition == Table)
    })
}

pub(crate) fn spice(name: &str, scope: Scope) -> Option<Disposition> {
    lookup(name, Dialect::Spice, scope).map(|r| r.disposition)
}
