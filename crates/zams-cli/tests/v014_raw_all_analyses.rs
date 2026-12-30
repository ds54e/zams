//! Exercise the RAW API with the same deck bindings as the CLI.
use std::{fs, io};
use zams_cli::test_support::{wave, Scratch};

use wave::raw::{
    append_raw_plot_atomic, hb_plot, mc_multi_plot, noise_plot, pnoise_plot, pss_plot, sp_plot,
    stb_plot, write_raw_plots_atomic, Encoding, RawAnalysis, RawPlot,
    Sample::{Complex, Real},
};

// This reader sees only bytes. In particular, encoding, word count, scale and
// the start of the next plot are never supplied by the writer or the fixture.
mod spice3 {
    use std::collections::HashSet;
    use std::io::{BufRead, Read};

    #[derive(Debug, PartialEq)]
    pub struct Plot {
        pub title: String,
        pub name: String,
        pub flags: String,
        pub variables: Vec<(String, String)>,
        pub binary: bool,
        pub rows: Vec<Vec<u64>>,
    }

    fn line(input: &mut &[u8]) -> String {
        let mut s = String::new();
        input.read_line(&mut s).unwrap();
        assert_eq!(s.pop(), Some('\n'));
        s
    }

    fn field(input: &mut &[u8], key: &str) -> String {
        let s = line(input);
        let (label, value) = s.split_once(": ").unwrap();
        assert_eq!(label, key);
        value.trim_end().to_owned()
    }

    pub fn read(mut input: &[u8]) -> Vec<Plot> {
        let mut plots = Vec::new();
        while !input.is_empty() {
            let title = field(&mut input, "Title");
            assert_eq!(field(&mut input, "Date"), "Thu Jan  1 00:00:00 1970");
            assert_eq!(field(&mut input, "Command"), "ngspice compatible (Zams)");
            let name = field(&mut input, "Plotname");
            let flags = field(&mut input, "Flags");
            let components = match flags.as_str() {
                "real" => 1,
                "complex" => 2,
                _ => panic!("unknown flags {flags}"),
            };
            let width: usize = field(&mut input, "No. Variables").parse().unwrap();
            let points: usize = field(&mut input, "No. Points").parse().unwrap();
            assert!(width > 0 && points > 0);
            assert_eq!(line(&mut input), "Variables:");
            let mut seen = HashSet::new();
            let mut variables = Vec::new();
            for i in 0..width {
                let definition = line(&mut input);
                let mut parts = definition.split_whitespace();
                assert_eq!(parts.next().unwrap().parse::<usize>().unwrap(), i);
                let label = parts.next().unwrap();
                let unit = parts.next().unwrap();
                assert!(parts.next().is_none());
                assert_eq!(label, label.to_ascii_lowercase());
                assert!(seen.insert(label.to_owned()), "duplicate {label}");
                variables.push((label.to_owned(), unit.to_owned()));
            }
            let binary = match line(&mut input).as_str() {
                "Binary:" => true,
                "Values:" => false,
                marker => panic!("unknown RAW payload {marker}"),
            };
            let mut rows = Vec::new();
            for point in 0..points {
                let mut row = Vec::new();
                if binary {
                    for _ in 0..width * components {
                        let mut bytes = [0; 8];
                        input.read_exact(&mut bytes).unwrap();
                        row.push(u64::from_le_bytes(bytes));
                    }
                } else {
                    for col in 0..width {
                        let entry = line(&mut input);
                        let mut fields = entry.split_whitespace();
                        if col == 0 {
                            assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), point);
                        }
                        for value in fields.next().unwrap().split(',') {
                            row.push(value.parse::<f64>().unwrap().to_bits());
                        }
                        assert!(fields.next().is_none());
                        assert_eq!(row.len(), (col + 1) * components);
                    }
                    assert!(line(&mut input).is_empty());
                }
                rows.push(row);
            }
            plots.push(Plot {
                title,
                name,
                flags,
                variables,
                binary,
                rows,
            });
        }
        plots
    }
}

fn check_plot(
    plot: &spice3::Plot,
    title: &str,
    name: &str,
    flags: &str,
    variables: &[(&str, &str)],
    rows: &[&[f64]],
) {
    assert_eq!(plot.title, title);
    assert_eq!(plot.name, name);
    assert_eq!(plot.flags, flags);
    assert_eq!(plot.variables.len(), variables.len());
    for ((label, unit), &expected) in plot.variables.iter().zip(variables) {
        assert_eq!((label.as_str(), unit.as_str()), expected);
    }
    assert_eq!(plot.rows.len(), rows.len());
    for (i, (actual, expected)) in plot.rows.iter().zip(rows).enumerate() {
        let bits: Vec<_> = expected.iter().map(|x| x.to_bits()).collect();
        assert_eq!(actual, &bits, "{name} point {i}");
    }
}

const HZ: (&str, &str) = ("frequency", "frequency");
const NEXT: f64 = 1.0000000000000002;
const TINY: f64 = f64::from_bits(1);

#[test]
fn raw_six_sweeps_round_trip_and_append_in_both_encodings() {
    let dir = Scratch::new().unwrap();
    let path = dir.0.join("sweeps.raw");
    for encoding in [Encoding::Binary, Encoding::Ascii] {
        let plots = [
            noise_plot(
                "Resistors",
                encoding,
                &["R1", "X1.R2_THERMAL"],
                &[
                    &[Real(1.), Real(5e-9), Real(1e-8), Real(3e-9), Real(4e-9)],
                    &[Real(2.), Real(TINY), Real(2e-20), Real(TINY), Real(0.)],
                ],
            ),
            stb_plot(
                "Feedback",
                encoding,
                &[
                    &[Real(1.), Complex(3., 4.)],
                    &[Real(10.), Complex(-0., -NEXT)],
                ],
            ),
            sp_plot(
                "Two port",
                encoding,
                2,
                &[
                    &[
                        Real(1e6),
                        Complex(1., -2.),
                        Complex(3., -4.),
                        Complex(5., -6.),
                        Complex(7., -8.),
                    ],
                    &[
                        Real(2e6),
                        Complex(-0., TINY),
                        Complex(NEXT, 1.),
                        Complex(2., 3.),
                        Complex(4., 5.),
                    ],
                ],
            ),
            hb_plot(
                "Mixer",
                encoding,
                &["V(Out,Ref)", "Vin#BRANCH"],
                &[
                    &[Real(0.), Real(1.2), Complex(-1e-3, -0.)],
                    &[Real(1e9), Complex(-NEXT, 0.25), Complex(TINY, -1e-7)],
                ],
            ),
            pss_plot(
                "Orbit",
                encoding,
                &["OUT", "I(VDD)"],
                &[
                    &[Real(-0.), Real(1.2), Real(-1e-3)],
                    &[Real(5e-10), Real(NEXT), Real(-TINY)],
                    &[Real(1e-9), Real(1.2), Real(-1e-3)],
                ],
            ),
            pnoise_plot(
                "Oscillator",
                encoding,
                &[
                    &[Real(1e3), Real(2e-9), Real(-90.)],
                    &[Real(1e4), Real(2e-11), Real(-110.)],
                ],
            ),
        ];
        write_raw_plots_atomic(&path, &plots).unwrap();
        let bytes = fs::read(&path).unwrap();
        write_raw_plots_atomic(&path, &plots).unwrap();
        assert_eq!(fs::read(&path).unwrap(), bytes);
        write_raw_plots_atomic(&path, &plots[..1]).unwrap();
        for plot in &plots[1..] {
            append_raw_plot_atomic(&path, plot).unwrap();
        }
        assert_eq!(fs::read(&path).unwrap(), bytes);
        let decoded = spice3::read(&bytes);
        assert_eq!(decoded.len(), 6);
        assert!(decoded
            .iter()
            .all(|p| p.binary == (encoding == Encoding::Binary)));
        check_plot(
            &decoded[0],
            "Resistors",
            "Noise Spectral Density Curves",
            "real",
            &[
                HZ,
                ("onoise_spectrum", "voltage-density"),
                ("inoise_spectrum", "voltage-density"),
                ("onoise_r1", "voltage-density"),
                ("onoise_x1.r2_thermal", "voltage-density"),
            ],
            &[&[1., 5e-9, 1e-8, 3e-9, 4e-9], &[2., TINY, 2e-20, TINY, 0.]],
        );
        check_plot(
            &decoded[1],
            "Feedback",
            "Stability Analysis",
            "complex",
            &[
                HZ,
                ("loop_gain", "notype"),
                ("magnitude", "notype"),
                ("phase_deg", "phase"),
            ],
            &[
                &[1., 0., 3., 4., 5., 0., 53.13010235415598, 0.],
                &[10., 0., -0., -NEXT, NEXT, 0., -90., 0.],
            ],
        );
        check_plot(
            &decoded[2],
            "Two port",
            "SP Analysis",
            "complex",
            &[
                HZ,
                ("s(1,1)", "s-param"),
                ("s(2,1)", "s-param"),
                ("s(1,2)", "s-param"),
                ("s(2,2)", "s-param"),
            ],
            &[
                &[1e6, 0., 1., -2., 3., -4., 5., -6., 7., -8.],
                &[2e6, 0., -0., TINY, NEXT, 1., 2., 3., 4., 5.],
            ],
        );
        check_plot(
            &decoded[3],
            "Mixer",
            "Harmonic Balance Analysis",
            "complex",
            &[HZ, ("v(out,ref)", "voltage"), ("i(vin)", "current")],
            &[
                &[0., 0., 1.2, 0., -1e-3, -0.],
                &[1e9, 0., -NEXT, 0.25, TINY, -1e-7],
            ],
        );
        check_plot(
            &decoded[4],
            "Orbit",
            "Periodic Steady State Analysis",
            "real",
            &[
                ("time", "time"),
                ("v(out)", "voltage"),
                ("i(vdd)", "current"),
            ],
            &[
                &[-0., 1.2, -1e-3],
                &[5e-10, NEXT, -TINY],
                &[1e-9, 1.2, -1e-3],
            ],
        );
        check_plot(
            &decoded[5],
            "Oscillator",
            "Periodic Noise Analysis",
            "real",
            &[HZ, ("phase_psd", "notype"), ("l_dbc_per_hz", "decibel")],
            &[&[1e3, 2e-9, -90.], &[1e4, 2e-11, -110.]],
        );
    }
}

#[test]
fn raw_monte_carlo_preserves_individual_scales_lengths_and_encodings() {
    let dir = Scratch::new().unwrap();
    let path = dir.0.join("trials.raw");
    for encoding in [Encoding::Binary, Encoding::Ascii] {
        let trials = [
            pss_plot(
                "First",
                encoding,
                &["V(N)"],
                &[&[Real(0.), Real(-0.)], &[Real(1.), Real(NEXT)]],
            ),
            pss_plot("Second", encoding, &["V(N)"], &[&[Real(0.), Real(TINY)]]),
            sp_plot("Third", encoding, 1, &[&[Real(1e9), Complex(-0.125, NEXT)]]),
            RawPlot {
                title: "Fourth",
                analysis: RawAnalysis::Ac,
                encoding,
                signals: &["V(B)"],
                rows: &[&[Real(100.), Complex(-0., -TINY)]],
            },
        ];
        mc_multi_plot(&path, &trials).unwrap();
        let bytes = fs::read(&path).unwrap();
        mc_multi_plot(&path, &trials).unwrap();
        assert_eq!(fs::read(&path).unwrap(), bytes);
        let decoded = spice3::read(&bytes);
        assert_eq!(decoded.len(), 4);
        assert!(decoded
            .iter()
            .all(|p| p.binary == (encoding == Encoding::Binary)));
        let orbit = &[("time", "time"), ("v(n)", "voltage")];
        check_plot(
            &decoded[0],
            "First",
            "Monte Carlo Trial 0 (pss)",
            "real",
            orbit,
            &[&[0., -0.], &[1., NEXT]],
        );
        check_plot(
            &decoded[1],
            "Second",
            "Monte Carlo Trial 1 (pss)",
            "real",
            orbit,
            &[&[0., TINY]],
        );
        check_plot(
            &decoded[2],
            "Third",
            "Monte Carlo Trial 2 (sp)",
            "complex",
            &[HZ, ("s(1,1)", "s-param")],
            &[&[1e9, 0., -0.125, NEXT]],
        );
        check_plot(
            &decoded[3],
            "Fourth",
            "Monte Carlo Trial 3 (ac)",
            "complex",
            &[HZ, ("v(b)", "voltage")],
            &[&[100., 0., -0., -TINY]],
        );
    }
}

#[test]
fn raw_plot_boundaries_are_counted_even_with_newlines_in_binary_nan_payloads() {
    let dir = Scratch::new().unwrap();
    let path = dir.0.join("mixed.raw");
    let nan = f64::from_bits(0x7ff8_0000_0a00_000a);
    let row = [Real(9.), Complex(-0., nan)];
    let rows = [row.as_slice()];
    let plots = [
        hb_plot("A", Encoding::Binary, &["OUT"], &rows),
        noise_plot(
            "B",
            Encoding::Ascii,
            &[],
            &[&[Real(1.), Real(TINY), Real(f64::MAX)]],
        ),
        pnoise_plot(
            "C",
            Encoding::Binary,
            &[&[Real(2.), Real(0.), Real(f64::NEG_INFINITY)]],
        ),
    ];
    mc_multi_plot(&path, &plots).unwrap();
    let decoded = spice3::read(&fs::read(path).unwrap());
    assert_eq!(decoded.len(), 3);
    assert!(decoded[0].binary && !decoded[1].binary && decoded[2].binary);
    check_plot(
        &decoded[0],
        "A",
        "Monte Carlo Trial 0 (hb)",
        "complex",
        &[HZ, ("v(out)", "voltage")],
        &[&[9., 0., -0., nan]],
    );
    check_plot(
        &decoded[1],
        "B",
        "Monte Carlo Trial 1 (noise)",
        "real",
        &[
            HZ,
            ("onoise_spectrum", "voltage-density"),
            ("inoise_spectrum", "voltage-density"),
        ],
        &[&[1., TINY, f64::MAX]],
    );
    check_plot(
        &decoded[2],
        "C",
        "Monte Carlo Trial 2 (pnoise)",
        "real",
        &[HZ, ("phase_psd", "notype"), ("l_dbc_per_hz", "decibel")],
        &[&[2., 0., f64::NEG_INFINITY]],
    );
}

#[test]
fn raw_invalid_samples_names_and_late_trial_failures_are_atomic() {
    let dir = Scratch::new().unwrap();
    let path = dir.0.join("safe.raw");
    let stage = dir.0.join("safe.raw.zams-raw.tmp");
    let enc = Encoding::Binary;
    let good = || stb_plot("Valid", enc, &[&[Real(1.), Complex(1., 0.)]]);
    append_raw_plot_atomic(&path, &good()).unwrap();
    let original = fs::read(&path).unwrap();
    assert!(mc_multi_plot(&path, &[]).is_err());
    let three = &[&[Real(1.), Real(2.), Real(3.)][..]][..];
    let four = &[&[Real(1.), Real(2.), Real(3.), Real(4.)][..]][..];
    for bad in [
        noise_plot("Duplicate", enc, &["R1", "r1"], &[&[Real(1.); 5]]),
        noise_plot("Reserved", enc, &["Spectrum"], four),
        noise_plot("Invalid", enc, &["R1\nFlags:"], four),
        noise_plot("Missing density", enc, &["R1"], three),
        stb_plot("Gain", enc, &[&[Real(1.), Real(2.)]]),
        stb_plot("Scale", enc, &[&[Complex(1., 2.), Complex(3., 4.)]]),
        sp_plot("Zero", enc, 0, &[&[Real(1.)]]),
        sp_plot("Overflow", enc, usize::MAX, three),
        sp_plot("Short", enc, 2, four),
        sp_plot(
            "Ragged",
            enc,
            1,
            &[&[Real(1.), Complex(2., 3.)], &[Real(2.)]],
        ),
        hb_plot(
            "Axis",
            enc,
            &["V(Frequency)"],
            &[&[Real(1.), Complex(2., 3.)]],
        ),
        hb_plot(
            "Bad frequency",
            enc,
            &["N"],
            &[&[Complex(1., 2.), Complex(3., 4.)]],
        ),
        hb_plot("No signals", enc, &[], &[&[Real(1.)]]),
        pss_plot("Aliases", enc, &["Vin#branch", "i(VIN)"], three),
        pss_plot("Time", enc, &["TIME"], &[&[Real(0.), Real(1.)]]),
        pss_plot(
            "Late",
            enc,
            &["N"],
            &[&[Real(0.), Real(1.)], &[Real(1.), Complex(2., 0.)]],
        ),
        pnoise_plot("Empty", enc, &[]),
        pnoise_plot("Bad\nPlotname: injected", enc, three),
        pnoise_plot(
            "Complex",
            Encoding::Ascii,
            &[&[Real(1.), Real(2.), Complex(3., 4.)]],
        ),
    ] {
        assert!(
            append_raw_plot_atomic(&path, &bad).is_err(),
            "{}",
            bad.title
        );
        assert_eq!(fs::read(&path).unwrap(), original);
        let batch = [good(), bad];
        assert!(write_raw_plots_atomic(&path, &batch).is_err());
        assert_eq!(fs::read(&path).unwrap(), original);
        assert!(mc_multi_plot(&path, &batch).is_err());
        assert_eq!(fs::read(&path).unwrap(), original);
        assert!(!stage.exists());
    }
    fs::write(&stage, b"other writer").unwrap();
    let error = mc_multi_plot(&path, &[good(), good()]).unwrap_err();
    assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
    assert_eq!(fs::read(stage).unwrap(), b"other writer");
    assert_eq!(fs::read(path).unwrap(), original);
}
