//! Geometry selection and temperature handling for BSIM and TR-1um MOS1 cards.
use zams_solve::{linear::Backend, parse_netlist, Result, SpiceLine, SpiceTemplate};

#[test]
fn gf180mcu_and_bsim3v3_3_rebind_width_and_temperature_independently() -> Result<()> {
    let src = ".options scale=1u wnflag=1
         .step param width list 1 2 4
         .temp -40 27 125
         .model nmos_3p3.1 nmos level=54 lmin=.28u lmax=1u wmin=.5u wmax=2u
         .model nmos_3p3.2 nmos level=54 lmin=.28u lmax=1u wmin=2u wmax=4u
         .model pb.1 pmos level=8 version=3.3.0 lmin=.28u lmax=1u wmin=.5u wmax=2u \
         binunit=1 vtho=-.5 lvtho=.1 wvtho=.2 pvtho=.3
         .model pb.2 pmos level=53 version=3.3.0 lmin=.28u lmax=1u wmin=2u wmax=4u \
         binunit=2 vtho=-.6 lvtho=1e-7 wvtho=2e-7 pvtho=3e-13
         .subckt row d g
         Xn d g 0 0 gf180mcu_fd_pr__nfet_03v3 l=.5 w={width} nf=2
         Mp d g 0 0 pb l=.5 w={width} nf=2 dtemp={27-temp}
         .ends
         Xrow d g row";
    let cards = SpiceTemplate::from_lines(
        src.lines()
            .map(|line| SpiceLine {
                text: line.trim().into(),
                source: None,
            })
            .collect(),
    )?;
    // BSIM4 crosses the 2 um edge at total W=4, BSIM3 at W=2.
    // Visit the middle width again after the wide devices.
    for (row, nbin, pbin) in [(0, 1, 1), (1, 1, 2), (2, 2, 2), (1, 1, 2)] {
        for (offset, temp) in [-40, 27, 125].into_iter().enumerate() {
            let index = 3 * row + offset;
            for deck in [cards.point(index)?, cards.point_flat(index)?] {
                assert_eq!(deck.options["temp"], temp.to_string());
                let elements = deck.elements();
                assert_eq!(elements[0].args[0], format!("nmos_3p3%2e{nbin}"));
                let p = &elements[1].args;
                assert_eq!(p[0], format!("pb%2e{pbin}"));
                let width = ["1", "2", "4"][row];
                assert_eq!(p[1..8], ["l", ".5", "w", width, "nf", "2", "dtemp"]);
                assert_eq!(p[8], (27 - temp).to_string());
                let card = &deck.models[&p[0]];
                assert_eq!(card.strings, [("version".into(), "3.3.0".into())]);
                let values = if pbin == 1 {
                    [8., 1., -0.5, 0.1, 0.2, 0.3]
                } else {
                    [53., 2., -0.6, 1e-7, 2e-7, 3e-13]
                };
                let keys = ["level", "binunit", "vtho", "lvtho", "wvtho", "pvtho"];
                assert_eq!(
                    card.numeric,
                    keys.map(String::from)
                        .into_iter()
                        .zip(values)
                        .collect::<Vec<_>>()
                );
            }
        }
    }
    Ok(())
}

fn close(got: f64, expected: f64) {
    assert!(
        (got - expected).abs() <= 2e-12 * expected.abs(),
        "{got:e} vs {expected:e}"
    );
}

#[test]
fn tr1um_drawn_bin_and_effective_channel_match_ngspice47() -> Result<()> {
    // ngspice-47, unbinned SI cards with L=1.2u W=4u. Each pair is
    // (-I(Vd), @m[gm]) in A and S, with the PMOS biases mirrored.
    for (temp, n, p) in [
        (
            -40,
            [1.397772092850943e-4, 4.081694140415203e-4],
            [-1.3313983425523195e-4, 3.983605114514346e-4],
        ),
        (27, [1.1475000001e-4, 3.06e-4], [-1.1475000001e-4, 3.06e-4]),
        (
            125,
            [9.616317754194521e-5, 2.2662930641500025e-4],
            [-1.0284157600563205e-4, 2.343668414990457e-4],
        ),
    ] {
        for (kind, sign, [id, gm]) in [("nmos", 1., n), ("pmos", -1., p)] {
            // Drawn L selects .2 before LD reduces the channel to 1 um.
            // Card TNOM must override the deck default for both polarities.
            let run = |workers, model: &str, local: &str| -> Result<_> {
                let c = parse_netlist(&format!(
                    "* TR-1um drawn length boundary
                    .options scale=1u temp=27 tnom=50 gmin=1e-30
                    .model tr.1 {kind} level=1 lmin=.8u lmax=1.2u wmin=1u wmax=4u kp=10u
                    .model tr.2 {kind} level=1 lmin=1.2u lmax=2u wmin=1u wmax=4u
                    + tnom=27 vto={} kp=100u lambda=.02 tox=10n ld=.1u
                    Vd d 0 {sign}
                    Vg g 0 {} AC 1
                    M1 d g 0 0 {model} l=1.2 w=4 {local}",
                    sign * 0.45,
                    sign * 1.2
                ))?;
                c.set_osdi_workers(workers);
                let drain = c.branch("vd").unwrap().0;
                let x = c.dc(0., &Backend::Auto)?;
                close(-x[drain], id);
                let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e6).collect();
                let ac = c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| {
                    close(-p.x[drain].re, gm);
                    p.x.iter()
                        .map(|z| (z.re.to_bits(), z.im.to_bits()))
                        .collect::<Vec<_>>()
                })?;
                Ok((x.into_iter().map(f64::to_bits).collect::<Vec<_>>(), ac))
            };
            let reference = run(1, "tr.2", &format!("temp={temp} dtemp=10"))?;
            for workers in [1, 20] {
                assert_eq!(
                    run(workers, "tr", &format!("dtemp={}", temp - 27))?,
                    reference
                );
            }
        }
    }
    Ok(())
}

#[test]
fn tr1um_width_bins_scale_mobility_from_the_selected_nominal_temperature() -> Result<()> {
    // In saturation with no leakage or channel-length modulation,
    // gm² / (2 |Id|) isolates beta even as the threshold moves with T.
    for (width, mobility, nominal) in [(1, 400., 0.), (2, 600., 50.), (4, 600., 50.)] {
        for temp in [-40, 0, 50, 125] {
            let run = |workers| -> Result<_> {
                let c = parse_netlist(&format!(
                    "* TR-1um mobility
                     .options scale=1u temp=0 tnom=0 gmin=1e-30
                     .model tr.1 nmos level=1 lmin=1u lmax=2u wmin=1u wmax=2u
                     + u0=400 tox=10n ld=.1u vto=.45 is=0
                     .model tr.2 nmos level=1 lmin=1u lmax=2u wmin=2u wmax=4u
                     + uo=600 tox=10n ld=.1u vto=.45 is=0 tnom=50
                     Vd d 0 2
                     Vg g 0 1.2 AC 1
                     M1 d g 0 0 tr l=1.2 w={width} m=3 dtemp={temp}"
                ))?;
                c.set_osdi_workers(workers);
                let drain = c.branch("vd").unwrap().0;
                let id = -c.dc(0., &Backend::Auto)?[drain];
                assert!(id.is_finite() && id > 0.);
                let ratio = (f64::from(temp) + 273.15) / (nominal + 273.15);
                let cox = 3.9 * 8.854214871e-12 / 10e-9;
                let beta = 3. * f64::from(width) * mobility * 1e-4 * cox / ratio.powf(1.5);
                let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e3).collect();
                let ac = c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| {
                    let gm = -p.x[drain].re;
                    assert!(gm > 0.);
                    close(gm * gm / (2. * id), beta);
                    [gm, p.x[drain].im].map(f64::to_bits)
                })?;
                Ok((id.to_bits(), ac))
            };
            assert_eq!(run(1)?, run(20)?);
        }
    }
    Ok(())
}

#[test]
fn tr1um_noise_cannot_silently_return_only_the_load_resistor() -> Result<()> {
    let c = parse_netlist(
        "* TR-1um common source
         .model tr.1 pmos level=1 lmin=1u lmax=2u wmin=1u wmax=4u vto=-.5 kp=50u
         Vdd dd 0 -3
         Rd dd d 1k
         Vin g 0 -1 AC 1
         M1 d g 0 0 tr l=1u w=4u dtemp=-0.0",
    )?;
    let output = (c.node("d").unwrap(), zams_solve::GROUND);
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        for top_k in [0, 1] {
            let err = c
                .ranked_noise_sweep(&[1., 1e6], output, "vin", top_k, workers, &Backend::Auto)
                .unwrap_err()
                .to_string();
            assert!(
                err.contains("unsupported noise model") && err.contains("Mos1"),
                "{err}"
            );
        }
    }
    Ok(())
}

#[test]
fn tr1um_valid_drawn_bin_rejects_invalid_channel_or_temperature() {
    for (ld, local, reason) in [
        (".5u", "", "MOS1 l must be finite and positive"),
        (".6u", "", "MOS1 l must be finite and positive"),
        (
            ".1u",
            "temp=-273.15",
            "instance temperature must exceed absolute zero",
        ),
        (
            ".1u",
            "dtemp=-301",
            "instance temperature must exceed absolute zero",
        ),
    ] {
        let err = parse_netlist(&format!(
            "* TR-1um invalid setup
            .options scale=1u temp=27
            .model tr.1 nmos level=1 ld={ld} lmin=1u lmax=2u wmin=1u wmax=4u
            M1 d g 0 0 tr l=1 w=4 {local}"
        ))
        .expect_err("invalid MOS1 setup")
        .to_string();
        assert!(err.contains("<input>:4") && err.contains(reason), "{err}");
    }
}
