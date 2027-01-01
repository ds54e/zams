//! Canonical numerical policy identity for post-optimization verification.
//! Checkpoints and incremental prefixes use the same validated representation.
use crate::AdapterMode;

mod sha256;
pub fn digest_bytes(bytes: &[u8]) -> [u8; 32] {
    sha256::digest(bytes)
}
#[cfg(test)]
mod tests;

const MAGIC: &[u8; 8] = b"SOLVPOL2";

// Assign wire tags here so a change in a solver enum's declaration order
// cannot silently change the serialized policy or admit an unknown tag.
macro_rules! policy_enum {
    ($(#[$attr:meta])* $name:ident { $($(#[$item:meta])* $variant:ident = $tag:literal),+ }) => {
        $(#[$attr])*
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        #[repr(u8)]
        pub enum $name {
            $($(#[$item])* $variant = $tag),+
        }

        impl $name {
            fn decode(tag: u8) -> Result<Self, &'static str> {
                match tag {
                    $($tag => Ok(Self::$variant),)+
                    _ => Err(concat!("invalid SOLVPOL2 ", stringify!($name))),
                }
            }
        }
    };
}

policy_enum!(#[derive(Default)] Preset { #[default] Cx = 0, Ax = 1, Mx = 2, Vx = 3 });
policy_enum!(Method { TrBdf2 = 0, BackwardEuler = 1, Trapezoidal = 2, SpiceTrap = 3, Gear2 = 4 });
policy_enum!(ErrPreset { Moderate = 0, Liberal = 1, Conservative = 2 });
policy_enum!(StepLadder { Off = 0, EighthOctave = 1, Sqrt2 = 2 });
policy_enum!(SparseLuMode { CrossStageRefactor = 0, FullFactorPerStage = 1, StaleLuGmres = 2 });
policy_enum!(OrderingPolicy { AmdDefault = 0, NestedDissection = 1, AutoPex = 2 });

/// The edge-resolution reference can differ from the actual step ceiling.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MxStepPolicy {
    Off,
    Ax,
    Mx { reference_max_step: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TralPolicy {
    pub rho_v: f64,
    pub max_latent_steps: u32,
    pub enable_incremental_scatter: bool,
    pub certify: bool,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ShuntPolicy {
    pub rshunt: Option<f64>,
    pub cshunt: Option<f64>,
}

/// Effective settings only. Execution parallelism, reporting and the origin
/// of a setting do not enter numerical identity. Fill the digests after
/// circuit optimization and selection of the native model artifacts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ResolvedSolverPolicy {
    pub preset: Preset,
    pub method: Method,
    pub errpreset: ErrPreset,
    pub reltol: f64,
    pub abstol: f64,
    pub vntol: f64,
    pub chgtol: Option<f64>,
    pub trtol: Option<f64>,
    pub max_step: f64,
    pub max_step_scale: f64,
    pub cmin: f64,
    pub uic: bool,
    pub v_bypass: f64,
    pub adapter_mode: AdapterMode,
    pub step_ladder: StepLadder,
    pub chord_depth: u8,
    pub mx_step_policy: MxStepPolicy,
    pub tighten_initial_dc: bool,
    pub mx_lumping: bool,
    pub tral: Option<TralPolicy>,
    pub reduced_newton: bool,
    pub fold: bool,
    pub prune_stubs: bool,
    pub rc_fmax: Option<f64>,
    pub dormancy: bool,
    pub sparse_lu_mode: SparseLuMode,
    pub ordering_policy: OrderingPolicy,
    pub fast_residual: bool,
    pub ngspice_compat: bool,
    pub strict_dc_float: bool,
    pub shunt_policy: ShuntPolicy,
    pub topology_digest: [u8; 32],
    pub artifact_digest: [u8; 32],
}

impl Default for ResolvedSolverPolicy {
    fn default() -> Self {
        Self {
            preset: Preset::Cx,
            method: Method::TrBdf2,
            errpreset: ErrPreset::Moderate,
            reltol: 1e-4,
            abstol: 1e-12,
            vntol: 1e-8,
            chgtol: None,
            trtol: None,
            max_step: 1e-9,
            max_step_scale: 1.,
            cmin: 0.,
            uic: false,
            v_bypass: 0.,
            adapter_mode: AdapterMode::Off,
            step_ladder: StepLadder::Off,
            chord_depth: 1,
            mx_step_policy: MxStepPolicy::Off,
            tighten_initial_dc: false,
            mx_lumping: false,
            tral: None,
            reduced_newton: false,
            fold: false,
            prune_stubs: false,
            rc_fmax: None,
            dormancy: false,
            sparse_lu_mode: SparseLuMode::CrossStageRefactor,
            ordering_policy: OrderingPolicy::AmdDefault,
            fast_residual: false,
            ngspice_compat: false,
            strict_dc_float: false,
            shunt_policy: ShuntPolicy::default(),
            topology_digest: [0; 32],
            artifact_digest: [0; 32],
        }
    }
}

impl ResolvedSolverPolicy {
    /// SHA-256 of exactly the canonical record, including its version tag.
    pub fn digest(&self) -> Result<[u8; 32], &'static str> {
        Ok(sha256::digest(&encode_solvpol2(self)?))
    }

    fn validate(&self) -> Result<(), &'static str> {
        let positive = |v: f64| v.is_finite() && v > 0.;
        let nonnegative = |v: f64| v.is_finite() && v >= 0.;
        if ![
            self.reltol,
            self.abstol,
            self.vntol,
            self.max_step,
            self.max_step_scale,
        ]
        .into_iter()
        .all(positive)
            || ![self.chgtol, self.trtol, self.rc_fmax]
                .into_iter()
                .flatten()
                .all(positive)
            || ![self.cmin, self.v_bypass].into_iter().all(nonnegative)
            || ![self.shunt_policy.rshunt, self.shunt_policy.cshunt]
                .into_iter()
                .flatten()
                .all(nonnegative)
            || self
                .tral
                .is_some_and(|t| !nonnegative(t.rho_v) || t.max_latent_steps == 0)
            || matches!(self.mx_step_policy, MxStepPolicy::Mx {reference_max_step} if !positive(reference_max_step))
            || !(1..=4).contains(&self.chord_depth)
        {
            return Err("invalid SOLVPOL2 numerical policy");
        }
        Ok(())
    }
}

fn optional_float(out: &mut Vec<u8>, value: Option<f64>) {
    out.push(u8::from(value.is_some()));
    if let Some(value) = value {
        out.extend(value.to_bits().to_le_bytes());
    }
}

/// Encode in declaration order. Tags, flags, presence markers and chord
/// depth occupy one byte each. Present values immediately follow their tag.
/// Integers and binary64 bits are little-endian. Digests are raw bytes.
pub fn encode_solvpol2(policy: &ResolvedSolverPolicy) -> Result<Vec<u8>, &'static str> {
    policy.validate()?;
    // Every new field must be considered here, including nested settings.
    let ResolvedSolverPolicy {
        preset,
        method,
        errpreset,
        reltol,
        abstol,
        vntol,
        chgtol,
        trtol,
        max_step,
        max_step_scale,
        cmin,
        uic,
        v_bypass,
        adapter_mode,
        step_ladder,
        chord_depth,
        mx_step_policy,
        tighten_initial_dc,
        mx_lumping,
        tral,
        reduced_newton,
        fold,
        prune_stubs,
        rc_fmax,
        dormancy,
        sparse_lu_mode,
        ordering_policy,
        fast_residual,
        ngspice_compat,
        strict_dc_float,
        shunt_policy: ShuntPolicy { rshunt, cshunt },
        topology_digest,
        artifact_digest,
    } = *policy;

    let mut out = Vec::with_capacity(224);
    out.extend(MAGIC);
    out.extend([preset as u8, method as u8, errpreset as u8]);
    for value in [reltol, abstol, vntol] {
        out.extend(value.to_bits().to_le_bytes());
    }
    optional_float(&mut out, chgtol);
    optional_float(&mut out, trtol);
    for value in [max_step, max_step_scale, cmin] {
        out.extend(value.to_bits().to_le_bytes());
    }
    out.push(uic.into());
    out.extend(v_bypass.to_bits().to_le_bytes());
    out.push(match adapter_mode {
        AdapterMode::Off => 0,
        AdapterMode::Ax => 1,
        AdapterMode::Mx => 2,
        AdapterMode::Vx => 3,
    });
    out.extend([step_ladder as u8, chord_depth]);
    match mx_step_policy {
        MxStepPolicy::Off => out.push(0),
        MxStepPolicy::Ax => out.push(1),
        MxStepPolicy::Mx { reference_max_step } => {
            out.push(2);
            out.extend(reference_max_step.to_bits().to_le_bytes());
        }
    }
    out.extend([
        tighten_initial_dc as u8,
        mx_lumping as u8,
        tral.is_some() as u8,
    ]);
    if let Some(TralPolicy {
        rho_v,
        max_latent_steps,
        enable_incremental_scatter,
        certify,
    }) = tral
    {
        out.extend(rho_v.to_bits().to_le_bytes());
        out.extend(max_latent_steps.to_le_bytes());
        out.extend([enable_incremental_scatter as u8, certify as u8]);
    }
    out.extend([reduced_newton as u8, fold as u8, prune_stubs as u8]);
    optional_float(&mut out, rc_fmax);
    out.extend([
        dormancy as u8,
        sparse_lu_mode as u8,
        ordering_policy as u8,
        fast_residual as u8,
        ngspice_compat as u8,
        strict_dc_float as u8,
    ]);
    optional_float(&mut out, rshunt);
    optional_float(&mut out, cshunt);
    out.extend(topology_digest);
    out.extend(artifact_digest);
    Ok(out)
}

struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N], &'static str> {
        let (bytes, rest) = self.0.split_first_chunk().ok_or("truncated SOLVPOL2")?;
        self.0 = rest;
        Ok(*bytes)
    }

    fn byte(&mut self) -> Result<u8, &'static str> {
        Ok(self.take::<1>()?[0])
    }

    fn flag(&mut self) -> Result<bool, &'static str> {
        match self.byte()? {
            0 => Ok(false),
            1 => Ok(true),
            _ => Err("invalid SOLVPOL2 boolean"),
        }
    }

    fn float(&mut self) -> Result<f64, &'static str> {
        let value = f64::from_bits(u64::from_le_bytes(self.take()?));
        if !value.is_finite() || value < 0. {
            return Err("invalid SOLVPOL2 numerical value");
        }
        Ok(value)
    }

    fn optional_float(&mut self) -> Result<Option<f64>, &'static str> {
        self.flag()?.then(|| self.float()).transpose()
    }
}

/// Decode one complete record. Legacy, noncanonical and partial records fail.
pub fn decode_solvpol2(bytes: &[u8]) -> Result<ResolvedSolverPolicy, &'static str> {
    let mut r = Reader(bytes.strip_prefix(MAGIC).ok_or("expected SOLVPOL2")?);
    let policy = ResolvedSolverPolicy {
        preset: Preset::decode(r.byte()?)?,
        method: Method::decode(r.byte()?)?,
        errpreset: ErrPreset::decode(r.byte()?)?,
        reltol: r.float()?,
        abstol: r.float()?,
        vntol: r.float()?,
        chgtol: r.optional_float()?,
        trtol: r.optional_float()?,
        max_step: r.float()?,
        max_step_scale: r.float()?,
        cmin: r.float()?,
        uic: r.flag()?,
        v_bypass: r.float()?,
        adapter_mode: match r.byte()? {
            0 => AdapterMode::Off,
            1 => AdapterMode::Ax,
            2 => AdapterMode::Mx,
            3 => AdapterMode::Vx,
            _ => return Err("invalid SOLVPOL2 adapter"),
        },
        step_ladder: StepLadder::decode(r.byte()?)?,
        chord_depth: match r.byte()? {
            depth @ 1..=4 => depth,
            _ => return Err("invalid SOLVPOL2 chord depth"),
        },
        mx_step_policy: match r.byte()? {
            0 => MxStepPolicy::Off,
            1 => MxStepPolicy::Ax,
            2 => MxStepPolicy::Mx {
                reference_max_step: r.float()?,
            },
            _ => return Err("invalid SOLVPOL2 step policy"),
        },
        tighten_initial_dc: r.flag()?,
        mx_lumping: r.flag()?,
        tral: if r.flag()? {
            Some(TralPolicy {
                rho_v: r.float()?,
                max_latent_steps: u32::from_le_bytes(r.take()?),
                enable_incremental_scatter: r.flag()?,
                certify: r.flag()?,
            })
        } else {
            None
        },
        reduced_newton: r.flag()?,
        fold: r.flag()?,
        prune_stubs: r.flag()?,
        rc_fmax: r.optional_float()?,
        dormancy: r.flag()?,
        sparse_lu_mode: SparseLuMode::decode(r.byte()?)?,
        ordering_policy: OrderingPolicy::decode(r.byte()?)?,
        fast_residual: r.flag()?,
        ngspice_compat: r.flag()?,
        strict_dc_float: r.flag()?,
        shunt_policy: ShuntPolicy {
            rshunt: r.optional_float()?,
            cshunt: r.optional_float()?,
        },
        topology_digest: r.take()?,
        artifact_digest: r.take()?,
    };
    if !r.0.is_empty() {
        return Err("trailing SOLVPOL2 bytes");
    }
    policy.validate()?;
    Ok(policy)
}
