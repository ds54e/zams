//! Level-1 Gummel-Poon model. Local rows 0..4 are C', B', E' and substrate.
//! A nonzero series resistance adds its external terminal after these rows.
use super::diode_charge::{shockley_factors, DepletionKnee, LOG_F64_MAX};
use super::{diode_tangent, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};
use crate::detmath;
use crate::{error, pnjlim, Result};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BjtType {
    Npn,
    Pnp,
}

impl BjtType {
    pub(crate) fn from_model(name: &str) -> Option<Self> {
        match name {
            "npn" => Some(Self::Npn),
            "pnp" => Some(Self::Pnp),
            _ => None,
        }
    }

    fn sign(self) -> f64 {
        match self {
            Self::Npn => 1.,
            Self::Pnp => -1.,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct BjtModel {
    isat: f64,
    eg: f64,
    xti: f64,
    nominal_kelvin: f64,
    xtb: f64,
    rb: f64,
    rbm: Option<f64>,
    irb: f64,
    rc: f64,
    re: f64,
    trb: [f64; 2],
    trm: [f64; 2],
    trc: [f64; 2],
    tre: [f64; 2],
    bf: f64,
    br: f64,
    nf: f64,
    nr: f64,
    vaf: f64,
    var: f64,
    ikf: f64,
    ikr: f64,
    ise: f64,
    ne: f64,
    isc: f64,
    nc: f64,
    cje: f64,
    vje: f64,
    mje: f64,
    cjc: f64,
    xcjc: f64,
    kf: f64,
    af: f64,
    tbf: Option<[f64; 2]>,
    tbr: Option<[f64; 2]>,
    nkf: f64,
    iss: f64,
    ns: f64,
    tnf1: f64,
    tnf2: f64,
    tnr1: f64,
    tnr2: f64,
    tne1: f64,
    tikf1: f64,
    tikf2: f64,
    tlevc: f64,
    cte: f64,
    ctc: f64,
    tvje: f64,
    tvjc: f64,
    xtf: f64,
    vtf: f64,
    itf: f64,

    vjc: f64,
    mjc: f64,
    lateral: Option<bool>,
    cjs: f64,
    vjs: f64,
    mjs: f64,
    fc: f64,
    tf: f64,
    ptf: f64,
    tr: f64,
}

impl Default for BjtModel {
    fn default() -> Self {
        Self {
            isat: 1e-16,
            eg: 1.11,
            xti: 3.,
            nominal_kelvin: 300.15,
            xtb: 0.,
            rb: 0.,
            rbm: None,
            irb: 0.,
            rc: 0.,
            re: 0.,
            trb: [0.; 2],
            trm: [0.; 2],
            trc: [0.; 2],
            tre: [0.; 2],
            bf: 100.,
            br: 1.,
            nf: 1.,
            nr: 1.,
            vaf: f64::INFINITY,
            var: f64::INFINITY,
            ikf: f64::INFINITY,
            ikr: f64::INFINITY,
            ise: 0.,
            ne: 1.5,
            isc: 0.,
            nc: 2.,
            cje: 0.,
            vje: 0.75,
            mje: 0.33,
            cjc: 0.,
            xcjc: 1.,
            kf: 0.,
            af: 1.,
            tbf: None,
            tbr: None,
            nkf: 0.5,
            iss: 0.,
            ns: 1.,
            tnf1: 0.,
            tnf2: 0.,
            tnr1: 0.,
            tnr2: 0.,
            tne1: 0.,
            tikf1: 0.,
            tikf2: 0.,
            tlevc: 0.,
            cte: 0.,
            ctc: 0.,
            tvje: 0.,
            tvjc: 0.,
            xtf: 0.,
            vtf: 0.,
            itf: 0.,

            vjc: 0.75,
            mjc: 0.33,
            lateral: None,
            cjs: 0.,
            vjs: 0.75,
            mjs: 0.,
            fc: 0.5,
            tf: 0.,
            ptf: 0.,
            tr: 0.,
        }
    }
}

impl BjtModel {
    fn check_nonnegative(name: &str, value: f64) -> Result<()> {
        if !value.is_finite() || value < 0. {
            return Err(error(format!("BJT {name} must be finite and nonnegative")));
        }
        Ok(())
    }

    fn validate(&self) -> Result<()> {
        // Also cover models built directly without going through set().
        Self::check_nonnegative("ptf", self.ptf)?;
        Self::check_nonnegative("xtf", self.xtf)?;
        if self.rbm.is_some_and(|minimum| minimum > self.rb) {
            return Err(error("BJT rbm must not exceed rb"));
        }
        Ok(())
    }

    /// Set a SPICE model parameter. Zero disables an Early or roll-off term.
    pub fn set(&mut self, name: &str, value: f64) -> Result<()> {
        let name = name.to_ascii_lowercase();
        if name == "tnom" {
            if !value.is_finite() || value <= -273.15 {
                return Err(error("BJT tnom must exceed absolute zero"));
            }
            self.nominal_kelvin = value + 273.15;
            return Ok(());
        }
        if name == "level" {
            return if value == 1. {
                Ok(())
            } else {
                Err(error("unsupported BJT level (expected 1)"))
            };
        }
        let signed = matches!(
            name.as_str(),
            "tnf1"
                | "tnf2"
                | "tnr1"
                | "tnr2"
                | "tne1"
                | "tikf1"
                | "tikf2"
                | "tbf1"
                | "tbf2"
                | "tbr1"
                | "tbr2"
                | "cte"
                | "ctc"
                | "tvje"
                | "tvjc"
                | "xti"
                | "xtb"
                | "trb1"
                | "trb2"
                | "trm1"
                | "trm2"
                | "trc1"
                | "trc2"
                | "tre1"
                | "tre2"
        );
        let slot = match name.as_str() {
            "is" => &mut self.isat,
            "eg" => &mut self.eg,
            "xti" => &mut self.xti,
            "xtb" => &mut self.xtb,
            "rc" => &mut self.rc,
            "rb" => &mut self.rb,
            "rbm" => {
                if !value.is_finite() || value < 0. {
                    return Err(error("BJT rbm must be finite and nonnegative"));
                }
                self.rbm = Some(value);
                return Ok(());
            }
            "irb" => &mut self.irb,
            "re" => &mut self.re,
            "trb1" => &mut self.trb[0],
            "trb2" => &mut self.trb[1],
            "trm1" => &mut self.trm[0],
            "trm2" => &mut self.trm[1],
            "trc1" => &mut self.trc[0],
            "trc2" => &mut self.trc[1],
            "tre1" => &mut self.tre[0],
            "tre2" => &mut self.tre[1],
            "bf" => &mut self.bf,
            "br" => &mut self.br,
            "nf" => &mut self.nf,
            "nr" => &mut self.nr,
            "vaf" => &mut self.vaf,
            "var" => &mut self.var,
            "ikf" => &mut self.ikf,
            "ikr" => &mut self.ikr,
            "ise" => &mut self.ise,
            "ne" => &mut self.ne,
            "isc" => &mut self.isc,
            "nc" => &mut self.nc,
            "cje" => &mut self.cje,
            "vje" => &mut self.vje,
            "mje" => &mut self.mje,
            "cjc" => &mut self.cjc,
            "xcjc" => &mut self.xcjc,
            "kf" => &mut self.kf,
            "af" => &mut self.af,
            "tbf1" => &mut self.tbf.get_or_insert([0.; 2])[0],
            "tbf2" => &mut self.tbf.get_or_insert([0.; 2])[1],
            "tbr1" => &mut self.tbr.get_or_insert([0.; 2])[0],
            "tbr2" => &mut self.tbr.get_or_insert([0.; 2])[1],
            "ptf" => &mut self.ptf,
            // SKY130 names the standard depletion law explicitly. TIS
            // coefficients only apply to TLEV=3, which we do not accept.
            "dcap" if value == 2. => return Ok(()),
            "tis1" | "tis2" if value.is_finite() => return Ok(()),
            "cbep" | "cbcp" | "ccsp" | "tlev" | "ibc" | "gap1" | "gap2" | "cts" | "tvjs"
            | "tise1" | "tisc1" | "tnc1" | "tiss1" | "tvaf1" | "tvar1" | "tikr1" | "tns1"
            | "tirb1" | "tmjc1" | "tmje1" | "tmjs1" | "ttf1" | "titf1" | "ttr1" | "tise2"
            | "tisc2" | "tne2" | "tnc2" | "tiss2" | "tvaf2" | "tvar2" | "tikr2" | "tns2"
            | "tirb2" | "tmjc2" | "tmje2" | "tmjs2" | "ttf2" | "titf2" | "ttr2"
                if value == 0. =>
            {
                return Ok(())
            }
            "nkf" => &mut self.nkf,
            "iss" => &mut self.iss,
            "ns" => &mut self.ns,
            "tnf1" => &mut self.tnf1,
            "tnf2" => &mut self.tnf2,
            "tnr2" => &mut self.tnr2,
            "tnr1" => &mut self.tnr1,
            "tne1" => &mut self.tne1,
            "tikf2" => &mut self.tikf2,
            "tikf1" => &mut self.tikf1,
            "tlevc" => &mut self.tlevc,
            "cte" => &mut self.cte,
            "ctc" => &mut self.ctc,
            "tvje" => &mut self.tvje,
            "tvjc" => &mut self.tvjc,
            "xtf" => &mut self.xtf,
            "vtf" => &mut self.vtf,
            "itf" => &mut self.itf,

            "vjc" => &mut self.vjc,
            "mjc" => &mut self.mjc,
            "subs" => {
                self.lateral = Some(match value {
                    -1. => true,
                    1. => false,
                    _ => return Err(error("BJT subs must be -1 or 1")),
                });
                return Ok(());
            }
            "cjs" => &mut self.cjs,
            "vjs" => &mut self.vjs,
            "mjs" => &mut self.mjs,
            "fc" => &mut self.fc,
            "tf" => &mut self.tf,
            "tr" => &mut self.tr,
            _ => return Err(error(format!("unsupported BJT model parameter {name}"))),
        };
        if !signed {
            Self::check_nonnegative(&name, value)?;
        } else if !value.is_finite() {
            return Err(error(format!("BJT {name} must be finite")));
        }
        *slot = match name.as_str() {
            "vaf" | "var" | "ikf" | "ikr" if value == 0. => f64::INFINITY,
            "xcjc" if value > 1. => return Err(error("BJT xcjc must be between zero and one")),
            "tlevc" if !matches!(value, 0. | 1.) => return Err(error("BJT tlevc must be 0 or 1")),
            "xcjc" | "kf" | "af" | "tlevc" | "iss" | "itf" | "xtf" | "vtf" => value,
            "fc" if value >= 1. => return Err(error("BJT fc must be less than one")),
            _ if signed => value,
            "rb" | "rc" | "re" | "irb" | "eg" | "ise" | "isc" | "cje" | "cjc" | "cjs" | "mje"
            | "mjc" | "mjs" | "fc" | "tf" | "ptf" | "tr" => value,
            _ if value == 0. => return Err(error(format!("BJT {name} must be positive"))),
            _ => value,
        };
        Ok(())
    }
}

// Keep model-card units through temperature, area and parallel scaling.
#[derive(Clone, Debug)]
struct Nominal {
    isat: f64,
    bf: f64,
    br: f64,
    series: [f64; 3],
    explicit_rbm: bool,
}

struct BaseCharge {
    constant_qb: bool,
    early: f64,
    early_slope: f64,
    q2: f64,
    root: f64,
    denominator: f64,
    rolloff: f64,
    inv_qb: f64,
}

#[derive(Clone, Debug)]
pub struct Bjt {
    nodes: Vec<Node>,
    external: [usize; 3],
    pub(crate) netlist_leakage: f64,
    kelvin: f64,
    be: BaseJunction,
    bc: BaseJunction,
    depletion: [DepletionKnee; 4],
    intrinsic_cjc: f64,
    transit_slope: f64,
    phase_rows: Option<[Node; 2]>,
    constant_qb: bool,
    has_charge: bool,
    multiplier: f64,
    kind: BjtType,
    model: BjtModel,
    nominal: Nominal,
    vt: f64,
}

impl Bjt {
    // CircuitBuilder stamps these shunts separately from DeviceEval.
    pub(crate) fn add_netlist_leakage(&self, g: &mut [f64]) {
        let n = self.nodes.len();
        for (i, j) in [(1, 2), (1, 0), (self.substrate_terminal(), 3)] {
            g[i * n + i] += self.netlist_leakage;
            g[j * n + j] += self.netlist_leakage;
            g[i * n + j] -= self.netlist_leakage;
            g[j * n + i] -= self.netlist_leakage;
        }
    }
    pub(crate) fn external_pins(&self) -> [usize; 4] {
        let [c, b, e] = self.external;
        [c, b, e, 3]
    }
    pub(crate) fn ce_series_resistance(&self) -> f64 {
        (self.model.rc + self.model.re) / self.multiplier
    }
    pub(crate) fn polarity(&self) -> f64 {
        self.kind.sign()
    }
    pub(crate) fn critical_vbe(&self) -> f64 {
        self.polarity() * self.be.critical
    }
    // The first three rows are intrinsic even when series resistors
    // move the external terminals to additional rows.
    pub(crate) fn diffusion_terminals(&self) -> impl Iterator<Item = Node> {
        let [c, b, e] = [self.nodes[0], self.nodes[1], self.nodes[2]];
        let forward = self.model.tf != 0.;
        let reverse = self.model.tr != 0.;
        [
            (forward || reverse).then_some(b),
            forward.then_some(e),
            reverse.then_some(c),
        ]
        .into_iter()
        .flatten()
    }

    /// Unit-area intrinsic device. Use `with_prime_nodes` for series resistances.
    pub fn new(kind: BjtType, terminals: [Node; 4], model: BjtModel, kelvin: f64) -> Result<Self> {
        if model.rb != 0. || model.rc != 0. || model.re != 0. {
            return Err(error(
                "BJT series resistance requires with_prime_nodes and a node allocator",
            ));
        }
        Self::with_prime_nodes(kind, terminals, model, kelvin, 1., || unreachable!())
    }

    /// Allocate one private circuit node per nonzero series resistance. Pass
    /// `|| builder.private_node()` when constructing a device for a circuit.
    pub fn with_prime_nodes(
        kind: BjtType,
        terminals: [Node; 4],
        mut model: BjtModel,
        kelvin: f64,
        area: f64,
        mut allocate: impl FnMut() -> Node,
    ) -> Result<Self> {
        model.validate()?;
        let nominal = Nominal {
            isat: model.isat,
            bf: model.bf,
            br: model.br,
            series: [model.rc, model.rb, model.re],
            explicit_rbm: model.rbm.is_some(),
        };
        if !(model.tf * model.ptf.to_radians()).is_finite() {
            return Err(error("non-finite BJT TF * PTF excess delay"));
        }
        let transit_slope = if model.vtf <= 0. {
            0.
        } else {
            1. / (1.44 * model.vtf)
        };
        if model.tf != 0. && model.xtf != 0. && !transit_slope.is_finite() {
            return Err(error("non-finite BJT transit time slope"));
        }
        super::positive_parameter("BJT", "area", area)?;
        let vt = kelvin * (1.380649e-23 / 1.602176634e-19);
        if [model.nf, model.nr, model.ne, model.nc].iter().any(|n| {
            let v = vt * n;
            !v.is_finite() || v <= 0.
        }) {
            return Err(error("invalid BJT junction thermal voltage"));
        }
        // SPICE scales transport IS with the bandgap and temperature exponent.
        // Leakage junctions also include the inverse beta temperature factor.
        let ratio = kelvin / model.nominal_kelvin;
        let log_scale = model.eg * (ratio - 1.) / vt + model.xti * detmath::log(ratio);
        let beta_scale = detmath::pow(ratio, model.xtb);
        let dt = kelvin - model.nominal_kelvin;
        let beta = |tc: Option<[f64; 2]>| tc.map_or(beta_scale, |[a, b]| 1. + dt * (a + dt * b));
        model.bf *= beta(model.tbf);
        model.br *= beta(model.tbr);
        if [model.bf, model.br]
            .iter()
            .any(|b| !b.is_finite() || *b <= 0.)
        {
            return Err(error("invalid BJT beta after temperature scaling"));
        }
        for (current, emission, scale) in [
            (&mut model.isat, 1., area),
            (&mut model.iss, 1., area),
            (&mut model.ise, model.ne, area / beta_scale),
            (&mut model.isc, model.nc, area / beta_scale),
        ] {
            if *current != 0. {
                *current *= detmath::exp(log_scale / emission) * scale;
                if !current.is_finite() || *current <= 0. {
                    return Err(error(
                        "invalid BJT saturation current after temperature and area scaling",
                    ));
                }
            }
        }
        // In ngspice-47's common-IS path, the BC transport junction takes
        // the temperature/AREA-scaled IS times AREAB (AREAC for lateral BJTs).
        // Both junction areas default to AREA. ISC only takes one area factor.
        let isat_bc = model.isat * area;
        if !isat_bc.is_finite() || isat_bc <= 0. {
            return Err(error(
                "invalid BJT BC saturation current after area scaling",
            ));
        }
        for parameter in [
            &mut model.cje,
            &mut model.cjc,
            &mut model.cjs,
            &mut model.ikf,
            &mut model.ikr,
            &mut model.irb,
            &mut model.itf,
        ] {
            if parameter.is_finite() {
                *parameter *= area;
                if !parameter.is_finite() {
                    return Err(error("invalid BJT area scaling"));
                }
            }
        }
        if model.ikr == 0. {
            return Err(error("BJT area-scaled ikr underflow"));
        }
        // Emission temperature coefficients change the voltage law, not
        // the nominal coefficient in the leakage saturation-current law.
        model.nf *= 1. + dt * (model.tnf1 + model.tnf2 * dt);
        model.nr *= 1. + (model.tnr1 + model.tnr2 * dt) * dt;
        model.ne *= 1. + model.tne1 * dt;
        if model.ikf.is_finite() {
            model.ikf *= 1. + (model.tikf1 + model.tikf2 * dt) * dt;
            super::positive_parameter("BJT", "temperature-scaled ikf", model.ikf)?;
        }
        for emission in [model.nf, model.nr, model.ne, model.ns] {
            super::positive_parameter("BJT", "temperature-scaled thermal voltage", emission * vt)?;
        }
        if model.tlevc == 1. {
            model.cje *= 1. + model.cte * dt;
            model.cjc *= 1. + model.ctc * dt;
            model.vje -= model.tvje * dt;
            model.vjc -= model.tvjc * dt;
            for (cap, potential) in [(model.cje, model.vje), (model.cjc, model.vjc)] {
                if !cap.is_finite() || cap < 0. || !potential.is_finite() || potential <= 0. {
                    return Err(error("invalid BJT linear junction temperature scaling"));
                }
            }
        } else if dt != 0. {
            for (cap, potential, grading) in [
                (&mut model.cje, &mut model.vje, model.mje),
                (&mut model.cjc, &mut model.vjc, model.mjc),
                (&mut model.cjs, &mut model.vjs, model.mjs),
            ] {
                if *cap != 0. {
                    scale_depletion(cap, potential, grading, model.nominal_kelvin, kelvin)?;
                }
            }
        }
        let resistance = |r: f64, [tc1, tc2]: [f64; 2]| {
            let scaled = r * (1. + dt * (tc1 + dt * tc2));
            if scaled.is_finite() && scaled >= 0. {
                Ok(scaled)
            } else {
                Err(error(
                    "invalid BJT resistance after temperature and area scaling",
                ))
            }
        };
        // RBM defaults to RB at TNOM. Their independent temperature
        // coefficients can reverse the nominal ordering away from TNOM.
        let rbm = model.rbm.unwrap_or(model.rb);
        model.rbm = Some(resistance(rbm / area, model.trm)?);
        model.rb = resistance(model.rb / area, model.trb)?;
        model.rc = resistance(model.rc / area, model.trc)?;
        model.re = resistance(model.re / area, model.tre)?;
        let mut nodes = terminals.to_vec();
        let mut external = [0, 1, 2];
        for (pin, r) in [model.rc, model.rb, model.re].into_iter().enumerate() {
            if r != 0. {
                external[pin] = nodes.len();
                nodes.push(terminals[pin]);
                nodes[pin] = allocate();
            }
        }
        let m = &model;
        let intrinsic_cjc = if external[1] == 1 {
            m.cjc
        } else {
            m.cjc * m.xcjc
        };
        let bc_knee = |c| DepletionKnee::new(c, m.mjc, m.vjc, m.fc);
        Ok(Self {
            nodes,
            external,
            netlist_leakage: 0.,
            kelvin,
            be: BaseJunction::new(m.isat, m.nf * vt, m.ise, m.ne * vt),
            bc: BaseJunction::new(isat_bc, m.nr * vt, m.isc, m.nc * vt),
            depletion: [
                DepletionKnee::new(m.cje, m.mje, m.vje, m.fc),
                bc_knee(intrinsic_cjc),
                DepletionKnee::new(m.cjs, m.mjs, m.vjs, 0.),
                bc_knee(m.cjc - intrinsic_cjc),
            ],
            intrinsic_cjc,
            transit_slope,
            phase_rows: None,
            has_charge: m.cje != 0. || m.cjc != 0. || m.cjs != 0. || m.tf != 0. || m.tr != 0.,
            constant_qb: [m.vaf, m.var, m.ikf, m.ikr]
                .into_iter()
                .all(f64::is_infinite)
                && m.nkf == 0.5,
            multiplier: 1.,
            kind,
            model,
            nominal,
            vt,
        })
    }

    pub(crate) fn parallel(mut self, multiplier: f64) -> Result<Self> {
        super::positive_parameter("BJT multiplier", "m", multiplier)?;
        self.multiplier = multiplier;
        Ok(self)
    }

    // SUBS defaults to vertical (+1) for NPN and lateral (-1) for PNP.
    pub(crate) fn substrate_terminal(&self) -> usize {
        usize::from(self.model.lateral.unwrap_or(self.kind == BjtType::Pnp))
    }

    // ngspice-47 bjtload.c adds GMIN after area scaling, then stamps
    // the complete junction current and conductance for M parallel copies.
    pub(crate) fn junction_gmin(&self, gmin: f64) -> f64 {
        gmin * self.multiplier
    }

    // ngspice-47 bjtload.c:485-502 uses the same substrate connection
    // for its leakage conductance as for substrate charge.
    pub(crate) fn junction_pairs(&self) -> [(Node, Node); 3] {
        let n = &self.nodes;
        [
            (n[1], n[2]),
            (n[1], n[0]),
            (n[self.substrate_terminal()], n[3]),
        ]
    }

    #[inline]
    fn base_charge(&self, vbe: f64, vbc: f64, ifwd: f64, irev: f64) -> BaseCharge {
        let m = &self.model;
        // 1/qb = (1 - Vbc/VAF - Vbe/VAR) / ((1 + sqrt(1 + 4*q2))/2).
        // Use the reciprocal form to avoid a pole at a zero Early denominator.
        let constant_qb = self.constant_qb
            && vbe.is_finite()
            && vbc.is_finite()
            && ifwd.is_finite()
            && irev.is_finite();
        let early = if constant_qb {
            1.
        } else {
            1. - vbc / m.vaf - vbe / m.var
        };
        // A quadratic transition joins the constant positive floor to the
        // unmodified Early factor with matching first derivatives at both ends.
        const KNEE: f64 = 1e-6;
        let (early, early_slope) = if early >= KNEE {
            (early, 1.)
        } else {
            let slope = (early / KNEE).max(0.);
            (0.5 * KNEE * (1. + slope * slope), slope)
        };
        let q2 = if constant_qb {
            0.
        } else {
            ifwd / m.ikf + irev / m.ikr
        };
        let arg = (1. + 4. * q2).max(0.);
        // Generalized high-current roll-off. Keep the default square-root
        // arithmetic bit-identical, including its derivative denominator.
        let (root, denominator) = if m.nkf == 0.5 {
            let root = detmath::sqrt(arg);
            (root, root)
        } else {
            let root = detmath::pow(arg, m.nkf);
            (root, arg / (2. * m.nkf * root))
        };
        let rolloff = 0.5 * (1. + root);
        let inv_qb = early / rolloff;
        BaseCharge {
            constant_qb,
            early,
            early_slope,
            q2,
            root,
            denominator,
            rolloff,
            inv_qb,
        }
    }

    // Effective TF, d(TF * If)/dIf and dTF/dVbc.
    #[inline]
    fn transit_time(&self, vbe: f64, vbc: f64, ifwd: f64) -> (f64, f64, f64) {
        let m = &self.model;
        if m.xtf != 0. && vbe > 0. {
            let slope = self.transit_slope;
            let ratio = if m.itf <= 0. {
                1.
            } else {
                ifwd / (ifwd + m.itf)
            };
            // Clamp the voltage factor only beyond the representable
            // TF*XTF product, leaving room for its derivatives. Even exp(720)
            // times a small TF can be valid. A clipped factor has zero slope.
            let exponent = vbc * slope;
            let product = m.tf * m.xtf * detmath::exp(exponent.min(700.));
            let (extra, slope) = if exponent < 700. && (product * slope.max(1.)).is_finite() {
                (product, slope)
            } else {
                let log_extra = detmath::log(m.tf) + detmath::log(m.xtf) + exponent;
                let limit = 700. - detmath::log(slope.max(1.));
                (
                    detmath::exp(log_extra.min(limit)),
                    if log_extra > limit { 0. } else { slope },
                )
            };
            let extra = extra * ratio * ratio;
            (
                m.tf + extra,
                m.tf + extra * (3. - 2. * ratio),
                extra * slope,
            )
        } else {
            (m.tf, m.tf, 0.)
        }
    }

    fn stamp_intrinsic(&self, x: &[f64], out: &mut LocalStamp, tran: bool) -> (f64, f64, f64) {
        let n = self.nodes.len();
        // Avoid four dynamic clears on the common fixed-size, reused stamp.
        if n == 4
            && out.f.len() == 4
            && out.q.len() == 4
            && out.jf.len() == 16
            && out.jq.len() == 16
        {
            out.dq_dt.clear();
            out.f[3] = 0.;
            out.q.fill(0.);
            out.jf.fill(0.);
            out.jq.fill(0.);
        } else {
            out.clear(n);
        }
        let m = &self.model;
        let [vbe, vbc] = self.junctions(x);
        let (ifwd, gf, ile, gle) = self.be.at(vbe);
        let (irev, gr, ilc, glc) = self.bc.at(vbc);

        let BaseCharge {
            constant_qb,
            early,
            early_slope,
            root,
            denominator,
            rolloff,
            inv_qb,
            ..
        } = self.base_charge(vbe, vbc, ifwd, irev);
        let injection = (ifwd - irev) / rolloff;
        let transport = injection * early;
        // d(rolloff)/d(q2) is 1/root on the positive square-root branch.
        let (gt_be, gt_bc) = if constant_qb {
            // Preserve the sign of -0 - injection/INFINITY at cutoff.
            (gf, -gr - 0f64.copysign(injection))
        } else {
            let feedback = if root > 0. {
                transport / rolloff / denominator
            } else {
                0.
            };
            (
                gf * (inv_qb - feedback / m.ikf) - injection * early_slope / m.var,
                -gr * (inv_qb + feedback / m.ikr) - injection * early_slope / m.vaf,
            )
        };

        let ibe = ifwd / m.bf + ile;
        let ibc = irev / m.br + ilc;
        let gbe = gf / m.bf + gle;
        let gbc = gr / m.br + glc;
        let sign = self.kind.sign();
        out.f[0] = sign * (transport - ibc);
        out.f[1] = sign * (ibe + ibc);
        out.f[2] = -sign * (transport + ibe);

        // Polarity factors from the current and the junction voltage cancel.
        for (row, (be, bc)) in [(gt_be, gt_bc - gbc), (gbe, gbc), (-gt_be - gbe, -gt_bc)]
            .into_iter()
            .enumerate()
        {
            out.jf[n * row..n * row + 3].copy_from_slice(&[-bc, be + bc, -be]);
        }
        if self.phase_rows.is_some() {
            // Weil-McNamee states per copy: y = filtered signed If/qb,
            // z = td * dy/dt. DC initializes y at equilibrium and z at zero.
            // Only C' and E' exchange the difference. Reverse transport,
            // leakage, base current and all junction charges stay instantaneous.
            let (y, z) = (n - 2, n - 1);
            let forward = sign * ifwd * inv_qb;
            let feedback = if root > 0. {
                ifwd * inv_qb / rolloff / denominator
            } else {
                0.
            };
            let be = gf * (inv_qb - feedback / m.ikf) - ifwd / rolloff * early_slope / m.var;
            let bc = -gr * (feedback / m.ikr) - ifwd / rolloff * early_slope / m.vaf;
            let difference = x[y] - forward;
            out.f[y] = difference + x[z];
            out.f[z] = x[z];
            out.jf[y * n + y] = 1.;
            out.jf[y * n + z] = 1.;
            out.jf[z * n + z] = 1.;
            for (col, value) in [bc, -be - bc, be].into_iter().enumerate() {
                out.jf[y * n + col] = value;
            }
            if tran {
                for (row, direction) in [(0, 1.), (2, -1.)] {
                    out.f[row] += direction * difference;
                    out.jf[row * n + y] = direction;
                    for col in 0..3 {
                        out.jf[row * n + col] += direction * out.jf[y * n + col];
                    }
                }
                let td = self.excess_delay();
                out.q[y] = td / 3. * x[z];
                out.q[z] = -td * x[y];
                out.jq[y * n + z] = td / 3.;
                out.jq[z * n + y] = -td;
            }
        }
        let terminal = self.substrate_terminal();
        let sub_sign = if terminal == 0 { sign } else { -sign };
        let vsub = sub_sign * (x[3] - x[terminal]);
        if m.iss != 0. {
            let (current, slope) = junction(vsub, m.iss, m.ns * self.vt);
            out.f[3] = sub_sign * current;
            out.f[terminal] -= out.f[3];
            out.jf[3 * n + 3] = slope;
            out.jf[3 * n + terminal] = -slope;
            out.jf[terminal * n + 3] = -slope;
            out.jf[terminal * n + terminal] += slope;
        }
        if self.has_nonlinear_charge() {
            let [be, bc, sub, bx] = &self.depletion;
            let (mut qbe, mut cbe) = be.at(vbe, m.cje, m.mje, m.vje, m.fc);
            // XCJC partitions depletion charge between B' and B. Reverse
            // transport charge (TR) stays on B'. Both junctions use C'.
            let base = self.external[1];
            let intrinsic = self.intrinsic_cjc;
            let (qbc, cbc) = bc.at(vbc, intrinsic, m.mjc, m.vjc, m.fc);
            // SPICE continues the substrate capacitance from zero bias.
            let (qsub, csub) = sub.at(vsub, m.cjs, m.mjs, m.vjs, 0.);
            let mut d_qbe_d_vbc = 0.;
            if m.tf != 0. {
                // Use the same inverse base charge on both sides of zero bias.
                // Transit-time bias correction and its two partials.
                let (tf, d_forward, d_reverse) = self.transit_time(vbe, vbc, ifwd);
                let qf = tf * ifwd / rolloff;
                let feedback = if root > 0. {
                    qf * inv_qb / denominator
                } else {
                    0.
                };
                qbe += qf * early;
                cbe += gf * (d_forward * inv_qb - feedback / m.ikf) - qf * early_slope / m.var;
                d_qbe_d_vbc =
                    -gr * (feedback / m.ikr) - qf * early_slope / m.vaf + d_reverse * ifwd * inv_qb;
            }
            let qbc = qbc + m.tr * irev;
            let cbc = cbc + m.tr * gr;
            out.q[0] = -sign * qbc;
            out.q[1] = sign * (qbe + qbc);
            out.q[2] = -sign * qbe;
            out.q[3] = sub_sign * qsub;
            out.q[terminal] -= out.q[3];
            out.jq[0..4].copy_from_slice(&[cbc, -cbc, 0., 0.]);
            out.jq[n..n + 4].copy_from_slice(&[
                -cbc - d_qbe_d_vbc,
                cbe + cbc + d_qbe_d_vbc,
                -cbe,
                0.,
            ]);
            out.jq[2 * n..2 * n + 4].copy_from_slice(&[d_qbe_d_vbc, -cbe - d_qbe_d_vbc, cbe, 0.]);
            out.jq[terminal * n + terminal] += csub;
            out.jq[terminal * n + 3] = -csub;
            out.jq[3 * n + terminal] = -csub;
            out.jq[3 * n + 3] = csub;
            if intrinsic != m.cjc {
                let vbx = sign * (x[base] - x[0]);
                let (qbx, cbx) = bx.at(vbx, m.cjc - intrinsic, m.mjc, m.vjc, m.fc);
                out.q[base] += sign * qbx;
                out.q[0] -= sign * qbx;
                out.jq[0] += cbx;
                out.jq[base] -= cbx;
                out.jq[base * n] -= cbx;
                out.jq[base * n + base] += cbx;
            }
        }
        // Return Rb and its derivatives with respect to normalized Vbe and Vbc.
        let rbm = m.rbm.unwrap_or(m.rb);
        let span = m.rb - rbm;
        if m.rb == 0. || span == 0. {
            return (m.rb, 0., 0.);
        }
        if m.irb != 0. {
            let ib = ibe + ibc;
            let (weight, slope) = crowding(ib / m.irb);
            let dr_di = if slope == 0. { 0. } else { span * slope / ib };
            return (rbm + span * weight, dr_di * gbe, dr_di * gbc);
        }
        let d_early = -span * early_slope / rolloff;
        let d_q2 = if root > 0. {
            -span * inv_qb / (rolloff * denominator)
        } else {
            0.
        };
        (
            rbm + span * inv_qb,
            d_early / m.var + d_q2 * (gf / m.ikf),
            d_early / m.vaf + d_q2 * (gr / m.ikr),
        )
    }

    pub(crate) fn has_excess_phase(&self) -> bool {
        self.model.ptf != 0.
    }

    pub(crate) fn excess_delay(&self) -> f64 {
        self.model.tf * self.model.ptf.to_radians()
    }

    pub(crate) fn bind_phase(&mut self, rows: [Node; 2]) {
        self.nodes.extend(rows);
        self.phase_rows = Some(rows);
    }

    pub(crate) fn copies(&self) -> f64 {
        self.multiplier
    }

    pub(crate) fn phase_rows(&self) -> Option<[Node; 2]> {
        self.phase_rows
    }

    // SPICE delays gm + go, the intrinsic collector derivative with
    // respect to Vbe at fixed Vbc. Exclude all series and base currents.
    pub(crate) fn excess_stamp(&self, bias: &[f64]) -> [(Node, Node, f64); 4] {
        let mut stamp = LocalStamp::default();
        self.stamp_intrinsic(bias, &mut stamp, false);
        let gain = -stamp.jf[2] * self.multiplier;
        let (c, b, e) = (self.nodes[0], self.nodes[1], self.nodes[2]);
        [(c, b, gain), (c, e, -gain), (e, b, -gain), (e, e, gain)]
    }

    // Keep the intrinsic currents signed so HB can locate shot noise
    // crossings before taking absolute values. Return them in branch order.
    pub(crate) fn noise_bias(&self, bias: &[f64]) -> (f64, [f64; 3]) {
        let mut stamp = LocalStamp::default();
        let (rb, _, _) = self.stamp_intrinsic(bias, &mut stamp, false);
        // Separate the substrate shot source from the terminal current.
        stamp.f[self.substrate_terminal()] += stamp.f[3];
        (rb, [stamp.f[0], stamp.f[1], stamp.f[3]])
    }

    pub(crate) fn shot_branches(&self) -> impl Iterator<Item = (Node, Node)> {
        let (c, b, e) = (self.nodes[0], self.nodes[1], self.nodes[2]);
        [
            (c, e),
            (b, e),
            (self.nodes[3], self.nodes[self.substrate_terminal()]),
        ]
        .into_iter()
        .take(if self.model.iss == 0. { 2 } else { 3 })
    }

    pub(crate) fn shot_density(&self, current: f64) -> f64 {
        super::shot_noise(current) * self.multiplier
    }

    pub(crate) fn white_noise(&self, bias: &[f64]) -> Vec<(Node, Node, f64)> {
        let (rb, currents) = self.noise_bias(bias);
        let mut sources: Vec<_> = self
            .shot_branches()
            .zip(currents)
            .map(|((p, n), i)| (p, n, self.shot_density(i)))
            .collect();
        for (pin, r) in [self.model.rc, rb, self.model.re].into_iter().enumerate() {
            let ext = self.external[pin];
            if ext != pin {
                sources.push((
                    self.nodes[ext],
                    self.nodes[pin],
                    super::thermal_noise(self.kelvin, r) * self.multiplier,
                ));
            }
        }
        sources
    }

    fn transport_parameters(&self) -> [(f64, f64); 2] {
        [(self.be.isat, self.be.vt), (self.bc.isat, self.bc.vt)]
    }

    fn junctions(&self, x: &[f64]) -> [f64; 2] {
        let sign = self.kind.sign();
        [sign * (x[1] - x[2]), sign * (x[1] - x[0])]
    }
}

/// SPICE default junction temperature law (TLEVC=0). Translate the built-in
/// potential to the reference temperature before applying the operating shift.
fn scale_depletion(
    cap: &mut f64,
    potential: &mut f64,
    m: f64,
    nominal: f64,
    kelvin: f64,
) -> Result<()> {
    const REF: f64 = 300.15;
    const K_OVER_Q: f64 = 1.380649e-23 / 1.602176634e-19;
    let shift = |t: f64| {
        let ratio = t / REF;
        let eg = 1.16 - 7.02e-4 * t * t / (t + 1108.);
        eg - ratio * 1.1150877 - 3. * K_OVER_Q * t * detmath::log(ratio)
    };
    let p0 = (*potential - shift(nominal)) * REF / nominal;
    let scaled = (kelvin / REF) * p0 + shift(kelvin);
    let factor = |t, p| 1. + m * (4e-4 * (t - REF) - (p - p0) / p0);
    *cap *= factor(kelvin, scaled) / factor(nominal, *potential);
    *potential = scaled;
    if cap.is_finite() && *cap > 0. && scaled.is_finite() && scaled > 0. {
        Ok(())
    } else {
        Err(error(
            "invalid BJT depletion parameters after temperature scaling",
        ))
    }
}

#[derive(Clone, Debug)]
struct BaseJunction {
    isat: f64,
    vt: f64,
    g0: f64,
    critical: f64,
    leakage: f64,
    leak_vt: f64,
    leak_g0: f64,
}

impl BaseJunction {
    fn new(isat: f64, vt: f64, leakage: f64, leak_vt: f64) -> Self {
        Self {
            isat,
            vt,
            g0: isat / vt,
            critical: super::junction_critical(isat, vt),
            leakage,
            leak_vt,
            leak_g0: leakage / leak_vt,
        }
    }

    #[inline]
    fn at(&self, v: f64) -> (f64, f64, f64, f64) {
        let z = v / self.vt;
        if z > LOG_F64_MAX || !self.g0.is_finite() {
            let (i, g) = junction(v, self.isat, self.vt);
            let (il, gl) = junction(v, self.leakage, self.leak_vt);
            return (i, g, il, gl);
        }
        // Equal emission factors share both exponentials, never a rounded current.
        let (em1, e) = shockley_factors(z);
        let (il, gl) = if self.leakage == 0. {
            (0., 0.)
        } else if self.leak_vt == self.vt && self.leak_g0.is_finite() {
            (self.leakage * em1, self.leak_g0 * e)
        } else {
            junction(v, self.leakage, self.leak_vt)
        };
        (self.isat * em1, self.g0 * e, il, gl)
    }
}

fn junction(v: f64, isat: f64, vt: f64) -> (f64, f64) {
    let (_, i, g) = diode_tangent(v, isat, vt);
    (i, g)
}

/// Distributed base resistance weight and derivative w.r.t. ln(Ib/IRB).
fn crowding(ratio: f64) -> (f64, f64) {
    let x = ratio.max(1e-9);
    // The SGP coefficients sqrt(14.59025)/2.4317 approximate pi/2.
    // Use the limiting angle exactly: rounding it upward would drive Rb
    // negative at high Ib/IRB for RBM=0. Rationalize both z and pi/2-z.
    let half_pi = std::f64::consts::FRAC_PI_2;
    let t = detmath::sqrt(14.59025_f64) * detmath::sqrt(x);
    let root = detmath::hypot(t, 1.);
    let complement = half_pi * (1. + (root + t).recip()) / (1. + root);
    let z = if t <= 1. {
        half_pi * t / (1. + root)
    } else {
        half_pi - complement
    };
    let (weight, dw_dz) = if z < 0.01 {
        // Series of 3*cot(z)*(1/z - cot(z)), including its analytic slope.
        let z2 = z * z;
        (
            1. - z2 * (4. / 15. + z2 * 4. / 105.),
            -z * (8. / 15. + z2 * 16. / 105.),
        )
    } else {
        let cot = if t <= 1. {
            1. / detmath::tan(z)
        } else {
            detmath::tan(complement)
        };
        let u = 1. / z;
        (
            3. * cot * (u - cot),
            3. * ((1. + cot * cot) * (2. * cot - u) - cot * u * u),
        )
    };
    (
        weight,
        if ratio > 1e-9 {
            dw_dz * z / (2. * root)
        } else {
            0.
        },
    )
}

impl super::TransistorSensitivity for Bjt {
    fn parameters(&self) -> Vec<(&'static str, f64)> {
        let p = &self.nominal;
        let mut axes = vec![("is", p.isat), ("bf", p.bf), ("br", p.br)];
        // VAF=0 disables the Early term. A missing prime node changes
        // topology at R=0, so neither limit is a regular card coordinate.
        if self.model.vaf.is_finite() {
            axes.push(("vaf", self.model.vaf));
        }
        for (i, name) in ["rc", "rb", "re"].into_iter().enumerate() {
            if self.external[i] != i {
                axes.push((name, p.series[i]));
            }
        }
        axes
    }

    fn partial(&self, axis: &str, x: &[f64], out: &mut LocalStamp) -> Result<()> {
        out.clear(self.nodes.len());
        let m = &self.model;
        let p = &self.nominal;
        let sign = self.kind.sign();
        let [vbe, vbc] = self.junctions(x);
        let (ifwd, _, ile, _) = self.be.at(vbe);
        let (irev, _, ilc, _) = self.bc.at(vbc);
        let q = self.base_charge(vbe, vbc, ifwd, irev);
        // Both transport junctions scale with the same card IS, even
        // though BC has a second area factor. ISE and ISC are independent.
        let (df, dr) = if axis == "is" {
            (ifwd / p.isat, irev / p.isat)
        } else {
            (0., 0.)
        };
        let dbe = if axis == "bf" {
            -ifwd / m.bf / p.bf
        } else {
            df / m.bf
        };
        let dbc = if axis == "br" {
            -irev / m.br / p.br
        } else {
            dr / m.br
        };
        let de = if axis == "vaf" {
            q.early_slope * (vbc / m.vaf) / m.vaf
        } else {
            0.
        };
        if axis == "is" && 1. + 4. * q.q2 == 0. {
            return Err(error("non-differentiable BJT roll-off at zero root"));
        }
        let droll = if q.root > 0. && axis == "is" {
            (df / m.ikf + dr / m.ikr) / q.denominator
        } else {
            0.
        };
        let dinv = (de - q.inv_qb * droll) / q.rolloff;
        let dt = (df - dr) * q.inv_qb + (ifwd - irev) * dinv;
        out.f[0] = sign * (dt - dbc);
        out.f[1] = sign * (dbe + dbc);
        out.f[2] = -sign * (dt + dbe);

        // Only the diffusion charges depend directly on these parameters.
        if m.tf != 0. || m.tr != 0. {
            let dqe = if m.tf != 0. {
                let (tf, d_forward, _) = self.transit_time(vbe, vbc, ifwd);
                d_forward * df * q.inv_qb + tf * ifwd * dinv
            } else {
                0.
            };
            let dqc = m.tr * dr;
            out.q[0] = -sign * dqc;
            out.q[1] = sign * (dqe + dqc);
            out.q[2] = -sign * dqe;
        }

        for (pin, (name, r)) in [("rc", m.rc), ("rb", m.rb), ("re", m.re)]
            .into_iter()
            .enumerate()
        {
            let ext = self.external[pin];
            if ext == pin {
                continue;
            }
            let dr = if axis == name { r / p.series[pin] } else { 0. };
            let (r, dr) = if pin == 1 && (p.explicit_rbm || m.rbm != Some(m.rb)) {
                let rbm = m.rbm.unwrap_or(r);
                let span = r - rbm;
                // With implicit RBM, both endpoints track RB, including TRM.
                let dmin = if !p.explicit_rbm && axis == "rb" {
                    rbm / p.series[1]
                } else {
                    0.
                };
                let (weight, dw) = if m.irb != 0. {
                    let ib = (ifwd / m.bf + ile) + (irev / m.br + ilc);
                    let ratio = ib / m.irb;
                    if ratio == 1e-9 && span != 0. && dbe + dbc != 0. {
                        return Err(error("non-differentiable BJT base crowding floor"));
                    }
                    let (w, slope) = crowding(ratio);
                    (
                        w,
                        if slope == 0. {
                            0.
                        } else {
                            slope * (dbe + dbc) / ib
                        },
                    )
                } else {
                    (q.inv_qb, dinv)
                };
                (rbm + span * weight, dmin + (dr - dmin) * weight + span * dw)
            } else {
                (r, dr)
            };
            let di = -(x[ext] - x[pin]) / r * (dr / r);
            out.f[ext] += di;
            out.f[pin] -= di;
        }
        out.scale(self.multiplier);
        Ok(())
    }
}

impl DeviceEval for Bjt {
    fn noise_capability(&self) -> crate::NoiseCapability {
        if self.model.kf == 0. {
            crate::NoiseCapability::WhiteOnly
        } else {
            crate::NoiseCapability::Colored
        }
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        let m = self.model;
        h.bytes(b"Bjt");
        if m.kf != 0. {
            h.bytes(b"flicker");
            h.numbers(&[m.kf, m.af]);
        }
        h.numbers(&[
            self.kind.sign(),
            self.vt,
            m.isat,
            m.bf,
            m.br,
            m.nf,
            m.nr,
            m.vaf,
            m.var,
            m.ikf,
            m.ikr,
            m.ise,
            m.ne,
            m.isc,
            m.nc,
        ]);
        if self.excess_delay() != 0. {
            h.bytes(b"PTF");
            h.numbers(&[m.ptf]);
        }
        if self.multiplier != 1. {
            h.bytes(b"parallel");
            h.numbers(&[self.multiplier]);
        }
        if m.iss != 0. || m.nkf != 0.5 || m.xtf != 0. {
            h.bytes(b"sgp");
            h.numbers(&[m.iss, m.ns, m.nkf, m.xtf, m.itf, m.vtf]);
        }
        if m.xcjc != 1. && m.cjc != 0. && self.external[1] != 1 {
            h.bytes(b"xcjc");
            h.numbers(&[m.xcjc]);
        }
        if self.bc.isat != m.isat {
            h.numbers(&[self.bc.isat]);
        }
        if self.nodes.len() > 4 {
            h.numbers(&[m.rc, m.rb, m.rbm.unwrap_or(m.rb), m.irb, m.re, self.kelvin]);
        }
        if (m.cjs != 0. || m.iss != 0.) && self.substrate_terminal() == 1 {
            h.bytes(b"lateral");
        }
        if self.has_nonlinear_charge() {
            h.numbers(&[
                m.cje, m.vje, m.mje, m.cjc, m.vjc, m.mjc, m.cjs, m.vjs, m.mjs, m.fc, m.tf, m.tr,
            ]);
        }
        Some(h.0)
    }

    fn check_paired_ac_mismatch(&self) -> Result<()> {
        // Ordinary AC sweeps include the frequency-dependent PTF stamp.
        Ok(())
    }
    fn check_ac_sensitivity(&self) -> Result<()> {
        // The bias gradient omits the excess-phase stamp, and the STB
        // frequency derivative omits its delay.
        if self.has_excess_phase() {
            return Err(error(
                "AC, noise and STB sensitivity and mismatch do not support nonzero BJT PTF",
            ));
        }
        Ok(())
    }

    fn white_noise_sources(&self, bias: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(self.white_noise(bias))
    }
    fn model_flicker(&self) -> bool {
        true
    }
    fn flicker_noise_sources(&self, bias: &[f64]) -> Result<Vec<(Node, Node, super::PowerLaw)>> {
        if self.model.kf == 0. {
            return Ok(vec![]);
        }
        let (_, [_, ib, _]) = self.noise_bias(bias);
        let ib = ib.abs().max(1e-38);
        let pwr = self.multiplier * self.model.kf * detmath::exp(self.model.af * detmath::log(ib));
        Ok(vec![(
            self.nodes[1],
            self.nodes[2],
            super::PowerLaw { pwr, exp: 1. },
        )])
    }

    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.has_charge
    }
    fn charge_conserving_terminals(&self) -> bool {
        // The last two rows are state equations, outside terminal KCL.
        self.phase_rows.is_none()
    }
    fn charge_entry(&self, row: usize, col: usize) -> bool {
        if self.phase_rows.is_some() && row >= self.nodes.len() - 2 {
            return col >= self.nodes.len() - 2 && row != col;
        }
        let m = self.model;
        let pair = |a, b| (row == a || row == b) && (col == a || col == b);
        ((m.cje != 0. || m.tf != 0.) && pair(1, 2))
            || ((m.cjc != 0. || m.tr != 0.) && pair(1, 0))
            || (m.cjc != 0. && m.xcjc != 1. && pair(self.external[1], 0))
            || (m.cjs != 0. && pair(3, self.substrate_terminal()))
            || (m.tf != 0.
                && (m.vaf.is_finite() || m.ikr.is_finite() || (m.xtf != 0. && m.vtf != 0.))
                && matches!(row, 1 | 2)
                && col == 0)
    }
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        if self.phase_rows.is_some() {
            let y = self.nodes.len() - 2;
            if row >= y || col >= y {
                return (row == y && (col < 3 || col >= y))
                    || (row == y + 1 && col == row)
                    || (matches!(row, 0 | 2) && col == y);
            }
        }
        (row < 3 && col < 3)
            || (self.model.iss != 0.
                && [3, self.substrate_terminal()].contains(&row)
                && [3, self.substrate_terminal()].contains(&col))
            || (row == self.external[1] && col < 3 && self.model.rbm != Some(self.model.rb))
            || self
                .external
                .iter()
                .enumerate()
                .any(|(pin, &ext)| (row == pin || row == ext) && (col == pin || col == ext))
    }

    fn dc_junctions(&self, visit: &mut dyn FnMut(Node, Node, f64, f64)) {
        for ((p, n), (isat, vt)) in self
            .junction_pairs()
            .into_iter()
            .zip(self.transport_parameters())
        {
            let (anode, cathode) = match self.kind {
                BjtType::Npn => (p, n),
                BjtType::Pnp => (n, p),
            };
            visit(anode, cathode, isat, vt);
        }
    }

    fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        let prev = self.junctions(old);
        let next = self.junctions(new);
        let mut alpha = 1f64;
        for ((a, b), j) in prev.into_iter().zip(next).zip([&self.be, &self.bc]) {
            if a != b {
                alpha =
                    alpha.min(((pnjlim(b, a, j.vt, j.critical) - a) / (b - a)).clamp(1e-12, 1.));
            }
        }
        alpha
    }

    fn evaluate_ac(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        let flags = self.evaluate(point, out);
        if self.phase_rows.is_some() {
            // Frozen AC uses gm+go at fixed Vbc. Reserve the state rows for
            // the finite PZ pencil without loading the instantaneous stamp.
            let n = self.nodes.len();
            out.jf[(n - 2) * n..].fill(0.);
            for row in n - 2..n {
                out.f[row] = point.x[row];
                out.jf[row * n + row] = 1.;
            }
        }
        flags
    }

    fn evaluate(&self, p: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        let (rb, dr_be, dr_bc) = self.stamp_intrinsic(p.x, out, p.tran);
        let stride = self.nodes.len();
        for (pin, r) in [self.model.rc, rb, self.model.re].into_iter().enumerate() {
            let ext = self.external[pin];
            if ext == pin {
                continue;
            }
            let current = (p.x[ext] - p.x[pin]) / r;
            let g = 1. / r;
            for (row, dir) in [(ext, 1.), (pin, -1.)] {
                out.f[row] += dir * current;
                out.jf[row * stride + ext] += dir * g;
                out.jf[row * stride + pin] -= dir * g;
                if pin == 1 {
                    // d(V/R) = dV/R - (I/R) dR. Vbe and Vbc are polarity-normalized.
                    let factor = dir * self.kind.sign() * current / r;
                    let j = &mut out.jf[row * stride..];
                    j[0] += factor * dr_bc;
                    j[1] -= factor * (dr_be + dr_bc);
                    j[2] += factor * dr_be;
                }
            }
        }
        out.scale(self.multiplier);
        EvalFlags::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn conserving_stamp(device: &Bjt, x: &[f64; 4]) -> Result<LocalStamp> {
        let mut out = LocalStamp::default();
        device.evaluate(
            &EvalPoint {
                x,
                time: 0.,
                init_lim: false,
                enable_lim: false,
                tran: false,
            },
            &mut out,
        );
        out.validate(4, true)?;
        let scale: f64 = out.q.iter().map(|q| q.abs()).sum();
        assert!(out.q.iter().sum::<f64>().abs() <= 4. * f64::EPSILON * scale);
        Ok(out)
    }

    #[test]
    fn common_emitter_dc_and_transient_sensitivity() -> Result<()> {
        super::super::sensitivity::certify_transistor(
            [
                ("q1.is", 2e-16),
                ("q1.bf", 110.),
                ("q1.vaf", 48.),
                ("q1.rb", 36.),
                ("q1.rc", 25.),
                ("q1.re", 9.),
            ],
            |[isat, bf, vaf, rb, rc, re]| {
                format!(
                    "Vcc vcc 0 5
Vb base 0 SIN(0.82 0.045 35meg)
Rb base b 2k
Rc vcc out 1.8k
Re e 0 210
Cload out 0 3p
Q1 out b e 0 qmod 1.2 m=1.5
.model qmod NPN(IS={isat} BF={bf} VAF={vaf} RB={rb} RC={rc} RE={re} RBM=6 IRB=15u IKF=3m CJE=1p CJC=0.4p TF=450p XTF=0.7 VTF=4 ITF=0.4m)"
                )
            },
        )
    }

    #[test]
    fn reverse_pnp_sensitivity_includes_reverse_charge_and_scaled_beta() -> Result<()> {
        super::super::sensitivity::certify_transistor(
            [
                ("qrev.is", 1.4e-16),
                ("qrev.br", 9.),
                ("qrev.vaf", 32.),
                ("qrev.rb", 60.),
            ],
            |[isat, br, vaf, rb]| {
                format!(
                    "Vs v 0 -4.5
Vdrive in 0 SIN(-0.77 0.035 27meg)
Rin in b 1k
Rload v out 2k
Rbias c 0 170
Qrev c b out 0 m 1.5 m=1.3
.model m PNP(TNOM=14 IS={isat} BR={br} VAF={vaf} RB={rb} RBM=15 TRB1=0.002 XTB=0.8 IKR=2m NKF=0.65 CJC=1p TR=350p)"
                )
            },
        )
    }

    #[test]
    fn bjt_transit_time_bias_and_limits() -> Result<()> {
        let model = BjtModel {
            tf: 100e-12,
            xtf: 2.,
            vtf: 0.7,
            itf: 1e-4,
            ..Default::default()
        };
        let pins = [Node(0), Node(1), Node(2), Node(3)];
        let b = Bjt::new(BjtType::Npn, pins, model, 300.15)?;
        let (tf, d_if, d_bc) = b.transit_time(0.7, -0.5, model.itf);
        let extra = model.tf * 0.5 * (-0.5 / (1.44 * model.vtf)).exp();
        assert!((tf - model.tf - extra).abs() < 1e-25);
        assert!((d_if - model.tf - 2. * extra).abs() < 1e-25);
        assert!((d_bc - extra / (1.44 * model.vtf)).abs() < 1e-25);
        assert_eq!(
            b.transit_time(-0.2, 0., -model.itf),
            (model.tf, model.tf, 0.)
        );
        let b = Bjt::new(
            BjtType::Npn,
            pins,
            BjtModel {
                vtf: 0.,
                itf: 0.,
                ..model
            },
            300.15,
        )?;
        assert_eq!(
            b.transit_time(0.7, -0.5, 1e-4),
            (3. * model.tf, 3. * model.tf, 0.)
        );
        let b = Bjt::new(BjtType::Npn, pins, BjtModel { vtf: 1e-6, ..model }, 300.15)?;
        let (tf, d_if, d_bc) = b.transit_time(0.7, 0.5, model.itf);
        assert!(tf.is_finite() && d_if.is_finite());
        assert_eq!(d_bc, 0.);
        Ok(())
    }

    #[test]
    fn bjt_phase_kcl_and_state_jacobians() -> Result<()> {
        for kind in [BjtType::Npn, BjtType::Pnp] {
            let model = BjtModel {
                tf: 92e-12,
                ptf: 20.,
                xtf: 1.1,
                vtf: 0.7,
                itf: 1e-4,
                tr: 20e-12,
                vaf: 50.,
                var: 90.,
                ikf: 3e-4,
                ikr: 4e-4,
                cje: 5e-15,
                cjc: 18e-15,
                cjs: 30e-15,
                ..Default::default()
            };
            let mut b = Bjt::new(kind, [Node(0), Node(1), Node(2), Node(3)], model, 300.15)?
                .parallel(2.)?;
            b.bind_phase([Node(4), Node(5)]);
            let eval = |x: &[f64]| {
                let mut stamp = LocalStamp::default();
                b.evaluate(
                    &EvalPoint {
                        x,
                        time: 1e-12,
                        init_lim: false,
                        enable_lim: false,
                        tran: true,
                    },
                    &mut stamp,
                );
                stamp
            };
            let x = [0.1, 0.71, 0., -0.1, 6e-5, 1e-5].map(|v| v * kind.sign());
            let stamp = eval(&x);
            for (values, jac) in [(&stamp.f, &stamp.jf), (&stamp.q, &stamp.jq)] {
                let balanced = |v: &[f64]| {
                    v.iter().sum::<f64>().abs() <= 1e-14 * v.iter().map(|x| x.abs()).sum::<f64>()
                };
                assert!(balanced(&values[..4]));
                for j in 0..6 {
                    assert!(balanced(&[jac[j], jac[6 + j], jac[12 + j], jac[18 + j]]));
                }
            }
            for j in 0..6 {
                let h = if j < 4 { 1e-6 } else { 1e-9 };
                let mut delta = x;
                delta[j] += h;
                let hi = eval(&delta);
                delta[j] -= 2. * h;
                let lo = eval(&delta);
                for i in 0..6 {
                    for (deriv, plus, minus) in [
                        (stamp.jf[6 * i + j], hi.f[i], lo.f[i]),
                        (stamp.jq[6 * i + j], hi.q[i], lo.q[i]),
                    ] {
                        let fd = (plus - minus) / (2. * h);
                        let tol = 2e-7 * deriv.abs()
                            + 16. * f64::EPSILON * (plus.abs() + minus.abs()) / h;
                        assert!(
                            (fd - deriv).abs() <= tol,
                            "{kind:?} ({i},{j}) {fd:e} vs {deriv:e}"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bjt_ptf_and_xtf_must_be_nonnegative_even_without_tf() -> Result<()> {
        let zero = BjtModel::default();
        for (name, model) in [
            ("ptf", BjtModel { ptf: -1., ..zero }),
            ("xtf", BjtModel { xtf: -1., ..zero }),
        ] {
            let deck = format!("Q1 c b 0 qmod\n.model qmod npn({name}=-1)");
            let expected = format!("BJT {name} must be finite and nonnegative");
            let parse = crate::parse_netlist(&deck).expect_err("invalid model");
            let build = Bjt::new(BjtType::Npn, [Node(0); 4], model, 300.).unwrap_err();
            for err in [parse, build] {
                assert!(err.to_string().contains(&expected), "{err}");
            }
        }
        crate::parse_netlist("Q1 c b 0 qmod\n.model qmod npn(ptf=0 xtf=0)")?;
        Ok(())
    }

    #[track_caller]
    fn assert_ptf_refused<T, E: std::fmt::Display>(result: std::result::Result<T, E>) {
        let err = result.err().expect("expected nonzero PTF refusal");
        assert!(err.to_string().contains("BJT PTF"), "{err}");
    }

    #[test]
    fn bjt_ptf_refuses_shooting_and_hb_readouts() -> Result<()> {
        use crate::floquet::{
            AutonomousOrbit, AutonomousShooting, ForcedOrbit, PeriodicOrbit, Shooting,
        };
        use crate::{parse_netlist, Complex64, Simulator, GROUND};
        let shooting = Shooting {
            period: 1e-9,
            max_newton: 4,
            atol: 1e-9,
            rtol: 1e-6,
        };
        for tf in ["100p", "0"] {
            let c = parse_netlist(&format!("Vc v 0 2\nRc v c 100\nVb b 0 sin(0.7 5m 1g)\nQ1 c b 0 qmod\n.model qmod npn(tf={tf} ptf=20)"))?;
            let out = c.node("c").unwrap();
            let probe = (out, GROUND);
            let hb = c.harmonic_balance(1e9, 5)?;
            let mut rhs = vec![Complex64::default(); c.initial().len()];
            rhs[out.0] = Complex64::new(1., 0.);
            assert_ptf_refused(c.hb_pac(&hb, 1e6, &rhs));
            let plan = c.hb_pac_plan(&hb)?;
            assert_ptf_refused(plan.pac(1e6, &rhs));
            assert_ptf_refused(plan.sweep(&[1e6], &rhs));
            assert_ptf_refused(c.hb_pnoise(&hb, 1e6, probe, |_, _| panic!("sampled noise")));
            assert_ptf_refused(c.hb_pnoise_devices(&hb, 1e6, [probe; 2]));
            assert_ptf_refused(c.hb_pnoise_sweep(&hb, &[1e6], [probe; 2]));
            assert_ptf_refused(c.hb_auto_pnoise(&hb));

            // Shooting PAC and PNoise both require a successfully constructed orbit.
            let sim = Simulator::new(c, Default::default(), vec![], true)?;
            assert_ptf_refused(ForcedOrbit::shoot(&sim, shooting));
            assert_ptf_refused(PeriodicOrbit::shoot_events(&sim, shooting, None));
            let auto = AutonomousShooting {
                shooting,
                probe: out,
                v_cross: 1.,
                min_swing: 0.1,
                intervals: 32,
                mesh_rtol: 0.01,
            };
            assert_ptf_refused(AutonomousOrbit::shoot(&sim, auto));
        }
        Ok(())
    }

    #[test]
    fn bjt_ptf_refuses_transient_noise_at_start_and_after_reconfiguration() -> Result<()> {
        use crate::{parse_netlist, Config, Method, Simulator};
        let c = parse_netlist(
            "Vc c 0 1.2\nVb b 0 0.7\nQ1 c b 0 qmod\n.model qmod npn(tf=100p ptf=20)",
        )?;
        for noise_fmax in [Some(1e9), None] {
            let config = Config {
                method: Method::SpiceTrap,
                white_noise_seed: Some(1),
                noise_fmax,
                ..Default::default()
            };
            assert_ptf_refused(Simulator::new(c.clone(), config.clone(), vec![], true));
            let mut sim = Simulator::new(c.clone(), Config::default(), vec![], true)?;
            sim.config = config;
            assert_ptf_refused(sim.advance(1e-12));
            assert_eq!(sim.time, 0.);
        }
        Ok(())
    }

    #[test]
    fn bjt_phase_analytic_ac_hb_and_pz() -> Result<()> {
        use crate::{linear::Backend, parse_netlist, Complex64, XfSource, GROUND};
        let deck = |ptf| {
            format!("Vcc cc 0 2\nRc cc c 100\nVb b 0 sin(0.7 5m 1g)\nQ1 c b 0 qmod m=2\n.model qmod npn(is=1e-16 tf=100p ptf={ptf})")
        };
        let control = parse_netlist(&deck(0))?;
        let c = parse_netlist(&deck(20))?;
        let out = c.node("c").unwrap();
        let td = 100e-12 * 20_f64.to_radians();
        let gain = |c: &crate::Circuit| -> Result<_> {
            let table = c.xf_sweep(&[0., 1e9, 1e10], (out, GROUND), &Backend::Auto)?;
            let index = table
                .sources
                .iter()
                .position(|v| *v == XfSource::Voltage("vb".into()))
                .unwrap();
            Ok(table
                .points
                .into_iter()
                .map(|pt| (pt.frequency_hz, pt.gains[index]))
                .collect::<Vec<_>>())
        };
        let check = |hz: f64, actual: Complex64, reference: Complex64| {
            let angle = -std::f64::consts::TAU * hz * td;
            let expected = reference * Complex64::new(angle.cos(), angle.sin());
            assert!(
                (actual - expected).abs() < 2e-7 * expected.abs(),
                "{hz} {actual:?} {expected:?}"
            );
        };
        for ((hz, a), (_, b)) in gain(&c)?.into_iter().zip(gain(&control)?) {
            check(hz, a, b);
        }
        let hb = c.harmonic_balance(1e9, 5)?;
        let zero = control.harmonic_balance(1e9, 5)?;
        for h in 1..=3 {
            check(
                h as f64 * 1e9,
                hb.harmonics[h][out.0],
                zero.harmonics[h][out.0],
            );
        }
        let pz = c.pole_zero(Some(XfSource::Voltage("vb".into())), (out, GROUND))?;
        assert_eq!(pz.poles.len(), 2);
        for p in pz.poles {
            assert!((p.re * td + 1.5).abs() < 1e-9);
            assert!((p.im.abs() * td - 3_f64.sqrt() / 2.).abs() < 1e-9);
        }
        assert!(pz.max_relative_error.unwrap() < 1e-6);
        // Cbe also depends on Vbc. The two far zeros expose a tiny XF
        // feedthrough through the BC leakage above both phase poles.
        let modulated = parse_netlist("Vc v 0 1.2\nRc v c 50\nVb b 0 0.7\nQ1 c b 0 qmod\n.model qmod npn(is=1e-16 tf=100p ptf=20 xtf=2 vtf=.7 itf=40u)")?;
        let pz = modulated.pole_zero(
            Some(XfSource::Voltage("vb".into())),
            (modulated.node("c").unwrap(), GROUND),
        )?;
        assert!(pz.max_relative_error.unwrap() < 1e-6);
        Ok(())
    }

    #[test]
    fn bjt_phase_variable_step_recursion_checkpoint() -> Result<()> {
        use crate::{parse_netlist, Config, Method, Simulator};
        let deck = "Vc c 0 1.2\nVb b 0 PWL(0 0.68 200p 0.72)\nQ1 c b 0 qmod\n.model qmod npn(is=1e-16 tf=100p ptf=20 xtf=2 vtf=.7 itf=40u)";
        let td = 100e-12 * 20_f64.to_radians();
        let vt = 300.15 * (1.380649e-23 / 1.602176634e-19);
        for method in [
            Method::BackwardEuler,
            Method::SpiceTrap,
            Method::Gear2,
            Method::TrBdf2,
        ] {
            let config = Config {
                method,
                initial_step: 12e-12,
                max_step: 12e-12,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(parse_netlist(deck)?, config.clone(), vec![], true)?;
            sim.enable_charge_ledger();
            assert!(sim.circuit.passive_linear_decomposition().g_lin.is_empty());
            let pins = sim.circuit.bjt_nodes(0);
            let (b, y, z) = (pins[1].0, pins[4].0, pins[5].0);
            for i in [y, z] {
                assert!(sim.charge_ledger().unwrap().get(Node(i)).is_none());
            }
            let mut restored: Option<Simulator> = None;
            let mut older = sim.x[y];
            let mut previous_h = 1.;
            for step in 0..20 {
                let old = sim.x[y];
                let t = sim.time;
                let stop = t + [4e-12, 9e-12, 6e-12][step % 3];
                sim.step(stop)?;
                let h = sim.time - t;
                let r = h / td;
                // Only the base stores physical charge in this fixture.
                assert_eq!(
                    sim.source_charge_ledger().stored_charge,
                    sim.accepted_charge()[b]
                );
                let input = 1e-16 * (sim.x[b] / vt).exp_m1();
                let expected =
                    ((1. + 3. * r) * old + h / previous_h * (old - older) + 3. * r * r * input)
                        / (1. + 3. * r + 3. * r * r);
                assert!(
                    (sim.x[y] - expected).abs() < 2e-17,
                    "{method:?} step {step}: {} vs {expected}",
                    sim.x[y]
                );
                assert!((sim.x[z] - (sim.x[y] - old) / r).abs() < 2e-17);
                previous_h = h;
                older = old;
                if let Some(other) = &mut restored {
                    other.step(stop)?;
                    assert_eq!(sim.time.to_bits(), other.time.to_bits());
                    assert!(sim
                        .x
                        .iter()
                        .zip(other.x.iter())
                        .all(|(a, b)| a.to_bits() == b.to_bits()));
                    assert_eq!(sim.trajectory_hash, other.trajectory_hash);
                    assert_eq!(sim.source_charge_ledger(), other.source_charge_ledger());
                } else if step == 8 {
                    let mut data = Vec::new();
                    sim.save_analog_with_source_charge(&mut data)?;
                    restored = Some(
                        Simulator::from_analog_checkpoint(
                            parse_netlist(deck)?,
                            config.clone(),
                            true,
                            &data[..],
                        )?
                        .0,
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn excess_phase_delays_transport_only() -> Result<()> {
        let model = BjtModel {
            tf: 20e-12,
            ptf: 30.,
            bf: 5.,
            ..Default::default()
        };
        let bjt = Bjt::new(
            BjtType::Npn,
            [Node(0), Node(1), Node(2), Node(3)],
            model,
            300.15,
        )?
        .parallel(3.)?;
        let [(c, b, g), (_, e, neg), (_, _, neg2), (_, _, g2)] =
            bjt.excess_stamp(&[1., 0.6, 0., 0.]);
        assert_eq!((c, b, e), (Node(0), Node(1), Node(2)));
        let (isat, vt) = bjt.transport_parameters()[0];
        let expected = 3. * isat * (0.6 / vt).exp() / vt;
        assert!((g / expected - 1.).abs() < 1e-13);
        assert_eq!([neg, neg2, g2], [-g, -g, g]);
        assert!((bjt.excess_delay() - 20e-12 * std::f64::consts::PI / 6.).abs() < 1e-26);
        Ok(())
    }

    #[test]
    fn split_base_and_foundry_model_jacobians() -> Result<()> {
        let mut model = BjtModel::default();
        for (name, value) in [
            ("rb", 100.),
            ("cjc", 1e-12),
            ("xcjc", 0.35),
            ("iss", 1e-9),
            ("ns", 1.3),
            ("tf", 2e-9),
            ("xtf", 0.3),
            ("vtf", 3.),
            ("itf", 1e-5),
            ("nkf", 0.65),
            ("ikf", 1e-5),
            ("is", 1e-15),
        ] {
            model.set(name, value)?;
        }
        let pins = [Node(0), Node(1), Node(2), Node(3)];
        let device = Bjt::with_prime_nodes(BjtType::Npn, pins, model, 300.15, 1., || Node(4))?;
        let eval = |x: &[f64; 5]| -> Result<LocalStamp> {
            let mut out = LocalStamp::default();
            device.evaluate(
                &EvalPoint {
                    x,
                    time: 0.,
                    init_lim: false,
                    enable_lim: false,
                    tran: true,
                },
                &mut out,
            );
            out.validate(5, true)?;
            Ok(out)
        };
        let x = [0.8, 0.65, 0., 0.91, 0.67];
        let stamp = eval(&x)?;
        let h = 1e-6;
        for col in 0..5 {
            let mut y = x;
            y[col] += h;
            let hi = eval(&y)?;
            y[col] -= 2. * h;
            let lo = eval(&y)?;
            for row in 0..5 {
                let idx = row * 5 + col;
                for (slope, diff, present, tol) in [
                    (
                        stamp.jq[idx],
                        hi.q[row] - lo.q[row],
                        device.charge_entry(row, col),
                        1e-21,
                    ),
                    (
                        stamp.jf[idx],
                        hi.f[row] - lo.f[row],
                        device.resist_entry(row, col),
                        1e-12,
                    ),
                ] {
                    assert!(present || slope == 0.);
                    let numerical = diff / (2. * h);
                    assert!(
                        (slope - numerical).abs() <= tol + 1e-7 * slope.abs(),
                        "{row},{col}: {slope:e} vs {numerical:e}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn distributed_base_resistance_approaches_zero_from_above() {
        let mut last = 1.;
        for ratio in [1e-9_f64, 1e-6, 0.01, 1., 100., 1e6, 1e10, 1e30, 1e300] {
            let (weight, slope) = crowding(ratio);
            assert!(weight > 0. && weight < last && slope <= 0.);
            last = weight;
            // Compare to the SPICE angular formula within the precision
            // of its tabulated coefficients, including the half-current point.
            if (0.01..=1e6).contains(&ratio) {
                let z = ((1. + 14.59025 * ratio).sqrt() - 1.) / (2.4317 * ratio.sqrt());
                let tan = z.tan();
                let reference = 3. * (tan - z) / (z * tan * tan);
                assert!((weight - reference).abs() < 1.1e-5);
            }
        }
    }

    #[test]
    fn substrate_diode_charge_and_tangent_at_zero_and_beyond_vjs() -> Result<()> {
        let pins = [Node(0), Node(1), Node(2), Node(3)];
        for (kind, subs, terminal, polarity) in [
            (BjtType::Npn, 1., 0, 1.),
            (BjtType::Npn, -1., 1, -1.),
            (BjtType::Pnp, 1., 0, -1.),
            (BjtType::Pnp, -1., 1, 1.),
        ] {
            let mut model = BjtModel::default();
            model.set("subs", subs)?;
            model.set("cjs", 1e-12)?;
            model.set("vjs", 0.75)?;
            model.set("mjs", 1.)?;
            model.set("fc", 0.5)?;
            let device = Bjt::with_prime_nodes(kind, pins, model, 300.15, 2., || unreachable!())?
                .parallel(3.)?;
            let c0 = 6e-12; // CJS * AREA * M
            let mut direction = [0., 0., 0., 1.];
            direction[terminal] = -1.;
            // With u = Vsub/VJS, MJS=1 integrates to -ln(1-u) in reverse bias.
            // The substrate uses the tangent from zero even when FC is nonzero.
            for (u, integral, slope) in [
                (-1., -std::f64::consts::LN_2, 0.5),
                (-0., -0., 1.),
                (0., 0., 1.),
                (0.25, 0.28125, 1.25),
                (2., 4., 3.),
            ] {
                let vs = polarity * u * 0.75;
                let stamp = conserving_stamp(&device, &[0., 0., 0., vs])?;
                let q = stamp.q[3];
                let cap = stamp.jq[15];
                let expected_q = polarity * c0 * 0.75 * integral;
                assert!(
                    (q - expected_q).abs() <= 4. * f64::EPSILON * q.abs(),
                    "{kind:?} SUBS={subs} u={u}: Q={q:e}, expected {expected_q:e}"
                );
                if u == 0. {
                    assert_eq!(q.to_bits(), vs.to_bits());
                }
                assert!((cap - c0 * slope).abs() <= 4. * f64::EPSILON * cap);
                for (row, r) in direction.into_iter().enumerate() {
                    assert_eq!(stamp.q[row], r * q);
                    for (col, c) in direction.into_iter().enumerate() {
                        assert_eq!(device.charge_entry(row, col), r * c != 0.);
                        assert_eq!(stamp.jq[4 * row + col], r * c * cap);
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn terminal_charge_balances_under_large_forward_injection() -> Result<()> {
        let mut model = BjtModel::default();
        model.set("tf", 3e-9)?;
        model.set("tr", 8e-9)?;
        model.set("cjs", 1e-12)?;
        let device = Bjt::new(
            BjtType::Npn,
            [Node(0), Node(1), Node(2), Node(3)],
            model,
            300.15,
        )?;
        for substrate in [0., 0.4] {
            let op = conserving_stamp(&device, &[0., 1.6, 0.04, substrate])?;
            if substrate == 0. {
                assert_eq!(op.q[3], 0.);
            }
        }
        Ok(())
    }

    #[test]
    fn terminal_charge_is_conserved_and_jacobian_matches_finite_differences() -> Result<()> {
        let mut model = BjtModel::default();
        for (name, value) in [
            ("cje", 2e-12),
            ("cjc", 3e-12),
            ("cjs", 1e-12),
            ("mje", 1.),
            ("mjs", 0.4),
            ("tf", 3e-9),
            ("tr", 8e-9),
            ("fc", 0.25),
            ("ikf", 2e-4),
            ("ikr", 5e-5),
            ("vaf", 12.),
            ("var", 23.),
        ] {
            model.set(name, value)?;
        }
        for kind in [BjtType::Npn, BjtType::Pnp] {
            let device = Bjt::new(kind, [Node(0), Node(1), Node(2), Node(3)], model, 300.15)?;
            for (be, bc, sc) in [
                (-0.3, -0.2, 0.4),
                (0.1875, 0.1875, 0.),
                (0.68, -0.5, -1.),
                (-0.2, 0.71, -0.3),
                (0.78, 0.73, 0.2),
            ] {
                let x = [-bc, 0., -be, sc - bc].map(|v| 0.1 + kind.sign() * v);
                let op = conserving_stamp(&device, &x)?;
                for col in 0..4 {
                    let h = 1e-6;
                    let mut hi = x;
                    let mut lo = x;
                    hi[col] += h;
                    lo[col] -= h;
                    let hi = conserving_stamp(&device, &hi)?;
                    let lo = conserving_stamp(&device, &lo)?;
                    for row in 0..4 {
                        let c = op.jq[4 * row + col];
                        assert!(c == 0. || device.charge_entry(row, col));
                        let fd = (hi.q[row] - lo.q[row]) / (2. * h);
                        // The emitter charge is the sum of the other three terminals.
                        let scale = |s: &LocalStamp| {
                            if row == 2 {
                                s.q.iter().map(|q| q.abs()).sum()
                            } else {
                                s.q[row].abs()
                            }
                        };
                        let roundoff = f64::EPSILON * (scale(&hi) + scale(&lo)) / h;
                        assert!(
                            (c - fd).abs() <= 1e-7 * c.abs() + 4. * roundoff,
                            "{kind:?} at {x:?}, C[{row},{col}]={c:e}, dQ/dV={fd:e}"
                        );
                    }
                }
            }
        }
        Ok(())
    }
}
