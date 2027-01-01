use super::*;

fn populated() -> ResolvedSolverPolicy {
    ResolvedSolverPolicy {
        preset: Preset::Mx,
        method: Method::SpiceTrap,
        errpreset: ErrPreset::Liberal,
        reltol: 2.5e-4,
        abstol: 2e-12,
        vntol: 1e-6,
        chgtol: Some(1e-14),
        trtol: Some(7.),
        max_step: 6e-9,
        max_step_scale: 6.,
        cmin: 1e-18,
        uic: true,
        v_bypass: 1e-4,
        adapter_mode: AdapterMode::Mx,
        step_ladder: StepLadder::Sqrt2,
        chord_depth: 2,
        mx_step_policy: MxStepPolicy::Mx {
            reference_max_step: 4e-9,
        },
        tighten_initial_dc: true,
        mx_lumping: true,
        tral: Some(TralPolicy {
            rho_v: 2.5e-4,
            max_latent_steps: 0x01020304,
            enable_incremental_scatter: true,
            certify: true,
        }),
        reduced_newton: true,
        fold: true,
        prune_stubs: true,
        rc_fmax: Some(1e10),
        dormancy: true,
        sparse_lu_mode: SparseLuMode::StaleLuGmres,
        ordering_policy: OrderingPolicy::AutoPex,
        fast_residual: true,
        ngspice_compat: true,
        strict_dc_float: true,
        shunt_policy: ShuntPolicy {
            rshunt: Some(1e9),
            cshunt: Some(1e-15),
        },
        topology_digest: std::array::from_fn(|i| i as u8),
        artifact_digest: std::array::from_fn(|i| 32 + i as u8),
    }
}

fn round_trip(policy: &ResolvedSolverPolicy) -> Vec<u8> {
    let bytes = encode_solvpol2(policy).unwrap();
    assert_eq!(bytes, encode_solvpol2(policy).unwrap());
    let decoded = decode_solvpol2(&bytes).unwrap();
    assert_eq!(decoded, *policy);
    assert_eq!(encode_solvpol2(&decoded).unwrap(), bytes);
    assert_eq!(decoded.digest().unwrap(), policy.digest().unwrap());
    bytes
}

#[test]
fn solvpol2_canonical_records_include_defaults_and_match_sha256_vectors() {
    // Independent little-endian struct.pack and hashlib.sha256 vectors.
    for (policy, len, digest) in [
        (
            ResolvedSolverPolicy::default(),
            153,
            "d79b168ded96d7e7d1bbaf6f59d875a3f9c97614d1989dd9c5c28a3c867aef44",
        ),
        (
            populated(),
            215,
            "c4127a92790108fca35a866547ba8113c2590466c277a03ca120aec9eaa38fe5",
        ),
    ] {
        let bytes = round_trip(&policy);
        assert_eq!(bytes.len(), len);
        assert_eq!(&bytes[..8], b"SOLVPOL2");
        assert_eq!(&bytes[11..19], &policy.reltol.to_bits().to_le_bytes());
        assert_eq!(&bytes[len - 64..len - 32], &policy.topology_digest);
        assert_eq!(&bytes[len - 32..], &policy.artifact_digest);
        let hex: String = policy
            .digest()
            .unwrap()
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        assert_eq!(hex, digest);
    }
}

#[test]
fn solvpol2_digest_binds_each_field_and_nested_value() {
    let base = populated();
    let digest = base.digest().unwrap();
    let flip = |v: f64| f64::from_bits(v.to_bits() ^ 1);
    macro_rules! change {
        ($field:ident, $value:expr) => {{
            let mut other = base;
            other.$field = $value;
            round_trip(&other);
            assert_ne!(other.digest().unwrap(), digest, stringify!($field));
        }};
    }
    change!(preset, Preset::Vx);
    change!(method, Method::Gear2);
    change!(errpreset, ErrPreset::Conservative);
    change!(reltol, flip(base.reltol));
    change!(abstol, flip(base.abstol));
    change!(vntol, flip(base.vntol));
    change!(chgtol, base.chgtol.map(flip));
    change!(trtol, base.trtol.map(flip));
    change!(max_step, flip(base.max_step));
    change!(max_step_scale, flip(base.max_step_scale));
    change!(cmin, flip(base.cmin));
    change!(uic, false);
    change!(v_bypass, flip(base.v_bypass));
    change!(adapter_mode, AdapterMode::Vx);
    change!(step_ladder, StepLadder::EighthOctave);
    change!(chord_depth, 3);
    change!(mx_step_policy, MxStepPolicy::Ax);
    change!(
        mx_step_policy,
        MxStepPolicy::Mx {
            reference_max_step: flip(4e-9)
        }
    );
    change!(tighten_initial_dc, false);
    change!(mx_lumping, false);
    change!(tral, None);
    let tral = base.tral.unwrap();
    change!(
        tral,
        Some(TralPolicy {
            rho_v: flip(tral.rho_v),
            ..tral
        })
    );
    change!(
        tral,
        Some(TralPolicy {
            max_latent_steps: tral.max_latent_steps ^ 1,
            ..tral
        })
    );
    change!(
        tral,
        Some(TralPolicy {
            enable_incremental_scatter: false,
            ..tral
        })
    );
    change!(
        tral,
        Some(TralPolicy {
            certify: false,
            ..tral
        })
    );
    change!(reduced_newton, false);
    change!(fold, false);
    change!(prune_stubs, false);
    change!(rc_fmax, base.rc_fmax.map(flip));
    change!(dormancy, false);
    change!(sparse_lu_mode, SparseLuMode::FullFactorPerStage);
    change!(ordering_policy, OrderingPolicy::NestedDissection);
    change!(fast_residual, false);
    change!(ngspice_compat, false);
    change!(strict_dc_float, false);
    let shunt = base.shunt_policy;
    change!(
        shunt_policy,
        ShuntPolicy {
            rshunt: shunt.rshunt.map(flip),
            ..shunt
        }
    );
    change!(
        shunt_policy,
        ShuntPolicy {
            cshunt: shunt.cshunt.map(flip),
            ..shunt
        }
    );
    let mut topology = base.topology_digest;
    topology[0] ^= 1;
    change!(topology_digest, topology);
    let mut artifact = base.artifact_digest;
    artifact[31] ^= 1;
    change!(artifact_digest, artifact);
}

#[test]
fn solvpol2_preserves_signed_zero_and_distinguishes_absent_options() {
    let mut policy = ResolvedSolverPolicy::default();
    let original = policy.digest().unwrap();
    policy.cmin = -0.;
    round_trip(&policy);
    assert_ne!(original, policy.digest().unwrap());
    policy.cmin = 0.;
    policy.shunt_policy.cshunt = Some(0.);
    round_trip(&policy);
    assert_ne!(original, policy.digest().unwrap());
}

#[test]
fn solvpol2_rejects_legacy_truncated_trailing_and_malformed_records() {
    assert!(decode_solvpol2(b"SOLVPOL1").is_err());
    for policy in [ResolvedSolverPolicy::default(), populated()] {
        let mut bytes = encode_solvpol2(&policy).unwrap();
        for n in 0..bytes.len() {
            assert!(decode_solvpol2(&bytes[..n]).is_err(), "length {n}");
        }
        bytes.push(0);
        assert!(decode_solvpol2(&bytes).is_err());
    }
    let valid = encode_solvpol2(&ResolvedSolverPolicy::default()).unwrap();
    let mut old_tag = valid.clone();
    old_tag[..8].copy_from_slice(b"SOLVPOL1");
    assert!(decode_solvpol2(&old_tag).is_err());
    // Each tag, flag and presence marker in the default record.
    for index in (0..11).chain([35, 36, 61]).chain(70..89) {
        let mut bytes = valid.clone();
        bytes[index] = 0xff;
        assert!(decode_solvpol2(&bytes).is_err(), "offset {index}");
    }
    for index in [113, 114] {
        let mut bytes = encode_solvpol2(&populated()).unwrap();
        bytes[index] = 2;
        assert!(decode_solvpol2(&bytes).is_err());
    }
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.] {
        let mut bytes = valid.clone();
        bytes[11..19].copy_from_slice(&value.to_bits().to_le_bytes());
        assert!(decode_solvpol2(&bytes).is_err());
    }
}

#[test]
fn rejects_invalid_policy_before_encoding() {
    for value in [0., -1., f64::NAN, f64::INFINITY] {
        let policy = ResolvedSolverPolicy {
            reltol: value,
            ..populated()
        };
        assert!(encode_solvpol2(&policy).is_err());
        assert!(policy.digest().is_err());
    }
    // A stationary device is eligible at either signed zero radius.
    // The encoder must preserve its sign, as the solver's restart keys do.
    let radius = |value| {
        let mut policy = populated();
        policy.tral.as_mut().unwrap().rho_v = value;
        policy
    };
    assert_ne!(radius(0.).digest().unwrap(), radius(-0.).digest().unwrap());
    for value in [-1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(encode_solvpol2(&radius(value)).is_err());
        assert!(radius(value).digest().is_err());
    }
    for chord_depth in [0, 5] {
        assert!(encode_solvpol2(&ResolvedSolverPolicy {
            chord_depth,
            ..populated()
        })
        .is_err());
    }
}

#[test]
fn sha256_two_block_padding_vector() {
    let digest = sha256::digest(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq");
    let hex: String = digest.iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(
        hex,
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
    );
}
