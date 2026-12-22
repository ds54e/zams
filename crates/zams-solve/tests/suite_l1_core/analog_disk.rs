use zams_solve::{parse_spice_str, Result, Simulator};

#[test]
fn non_line_xamsckp2_wire_image() -> Result<()> {
    // Pre-Tline state at t=0 with the ZAMSCKP header and updated checksum.
    let original: Vec<u8> = include_str!("../support/analog-disk-v2.hex")
        .split_ascii_whitespace()
        .map(|byte| u8::from_str_radix(byte, 16).unwrap())
        .collect();
    assert_eq!(original.len(), 380);
    let context = b"TLINHST1";
    let mut image = Vec::new();
    simulator()?.save_analog_with_context(&mut image, context)?;
    // At time zero rc2 inserts the explicit startup mode before the
    // length-prefixed context. All other bytes except the checksum are fixed.
    let mut expected = original[..original.len() - 8].to_vec();
    let pos = expected.len() - context.len() - 8;
    expected.splice(pos..pos, *b"UICSTART\0");
    let checksum = zams_solve::fnv1a(zams_solve::FNV_OFFSET, &expected);
    expected.extend_from_slice(&checksum.to_le_bytes());
    assert_eq!(image, expected);
    for bytes in [&original, &image] {
        assert_eq!(
            simulator()?.restart_analog_with_context(&bytes[..])?,
            context
        );
    }
    Ok(())
}

fn simulator() -> Result<Simulator> {
    let deck = parse_spice_str("analog disk restart\nV1 in 0 SIN(0 1 1k)\nR1 in x 300\nC1 x 0 1u\n.option method=trap\n.tran 5u 2m 0 4u",None)?;
    Simulator::new(
        unsafe { deck.build_circuit()? },
        deck.transient_config()?,
        vec![],
        true,
    )
}

#[test]
fn exact_time_landings_preserve_every_subsequent_stage() -> Result<()> {
    let mut reference = simulator()?;
    let mut random = 0xc01dcafe_u32;
    let mut times: Vec<_> = (0..10)
        .map(|i| {
            random = random.wrapping_mul(1664525).wrapping_add(1013904223);
            (f64::from(i) + f64::from(random) / 4294967296.) * 0.0002
        })
        .collect();
    times.push(0.002);
    reference.advance(times[0])?;
    for pair in times.windows(2) {
        assert_eq!(reference.time.to_bits(), pair[0].to_bits());
        let mut image = Vec::new();
        reference.save_analog(&mut image)?;
        let mut resumed = simulator()?;
        resumed.restart_analog(image.as_slice())?;
        assert_eq!(resumed.time.to_bits(), pair[0].to_bits());
        assert_eq!(
            resumed.stats.rejection_reasons,
            reference.stats.rejection_reasons
        );
        while reference.time < pair[1] {
            let a = reference.step(pair[1])?.0;
            let b = resumed.step(pair[1])?.0;
            assert_eq!(a.end.to_bits(), b.end.to_bits());
            for (x, y) in [
                (&*a.first, &*b.first),
                (a.stage.as_slice(), b.stage.as_slice()),
                (&*a.last, &*b.last),
            ] {
                assert!(x
                    .iter()
                    .map(|v| v.to_bits())
                    .eq(y.iter().map(|v| v.to_bits())));
            }
            assert_eq!(reference.trajectory_hash, resumed.trajectory_hash);
        }
    }
    Ok(())
}
