//! Sheet geometry shared by the native stamp, CLI lowering and noise setup.

#[derive(Clone, Copy)]
enum Offset {
    Narrow(f64),
    Dw(f64),
    Short(f64),
    Dlr(f64),
    Dl(f64),
}

impl Offset {
    fn total(self, legacy: bool) -> f64 {
        match self {
            Self::Narrow(x) | Self::Short(x) => 2. * x,
            Self::Dw(x) | Self::Dlr(x) | Self::Dl(x) if legacy => x,
            Self::Dw(x) | Self::Dlr(x) | Self::Dl(x) => 2. * x,
        }
    }
}

/// Model offsets retain the winning spellings until the final options are known.
#[derive(Clone, Copy)]
pub struct ResistorGeometry {
    width: Offset,
    length: Offset,
    default_width: f64,
}

impl ResistorGeometry {
    pub const DL_WARNING: &str =
        "using dl as a Zams length correction because neither short nor dlr is set (ngspice-47 ignores dl)";

    pub fn is_offset(key: &str) -> bool {
        matches!(key, "narrow" | "dw" | "short" | "dlr" | "dl")
    }

    /// Select in source order, before evaluating expressions or building a map.
    /// Return whether the compatibility fallback was actually selected.
    pub fn select<T>(params: &mut Vec<(String, T)>) -> bool {
        let last = |names: &[&str]| {
            params
                .iter()
                .rposition(|(key, _)| names.contains(&key.as_str()))
        };
        let width = last(&["narrow", "dw"]);
        let length = last(&["short", "dlr"]).or_else(|| last(&["dl"]));
        let fallback = length.is_some_and(|i| params[i].0 == "dl");
        let mut i = 0;
        params.retain(|(key, _)| {
            let keep = !Self::is_offset(key) || Some(i) == width || Some(i) == length;
            i += 1;
            keep
        });
        fallback
    }

    /// Bind the selected model fields, in metres.
    pub fn bind(get: impl Fn(&str) -> Option<f64>) -> Self {
        Self {
            width: get("narrow")
                .map(Offset::Narrow)
                .unwrap_or_else(|| Offset::Dw(get("dw").unwrap_or(0.))),
            length: get("short")
                .map(Offset::Short)
                .or_else(|| get("dlr").map(Offset::Dlr))
                .unwrap_or_else(|| Offset::Dl(get("dl").unwrap_or(0.))),
            default_width: get("defw").unwrap_or(10e-6),
        }
    }

    /// Only drawn dimensions are in deck units.
    pub fn effective(
        self,
        length: f64,
        width: Option<f64>,
        scale: f64,
        legacy: bool,
    ) -> (f64, f64) {
        (
            length * scale - self.length.total(legacy),
            width.map_or(self.default_width, |w| w * scale) - self.width.total(legacy),
        )
    }
}
