//! Exercise the full netlist, step controller and measurement path.
use super::{run_with_stats, Result, Scratch};
use crate::machine::object;
use crate::zwf::Reader;
use std::{fs, io};

fn transient(deck: &str, probes: &str, max_steps: u64) -> Result<f64> {
    let dir = Scratch::new()?;
    let netlist = dir.0.join("circuit.sp");
    fs::write(&netlist, deck)?;
    let run = |threads: usize| -> Result<_> {
        let json = dir.0.join(format!("{threads}.json"));
        let wave = dir.0.join(format!("{threads}.zwf"));
        let args = vec![
            "--netlist".into(),
            netlist.display().to_string(),
            "--probe".into(),
            probes.into(),
            "--threads".into(),
            threads.to_string(),
            "--wave-grid".into(),
            "accepted".into(),
            "--wave-out".into(),
            wave.display().to_string(),
            "--json".into(),
        ];
        run_with_stats(args, || Ok(Box::new(io::sink())), Some(&json))?;
        let report = fs::read_to_string(json)?;
        let measures = object(object(&report)?["measurements"])?;
        assert_eq!(measures.len(), 1);
        let value = measures.values().next().unwrap().parse::<f64>()?;
        Ok((fs::read(wave)?, value.to_bits()))
    };
    let serial = run(1)?;
    // Lossless recording includes time zero and each accepted endpoint.
    let steps = Reader::open(io::Cursor::new(&serial.0))?.rows() - 1;
    assert!((1..=max_steps).contains(&steps), "{steps} steps for {deck}");
    assert!(serial == run(4)?, "1T and 4T differ for {deck}");
    Ok(f64::from_bits(serial.1))
}

#[test]
fn issue_2273_local_rails_match_grounded_stages() -> Result<()> {
    for (stage, expected) in [
        (
            "V1 vcc vee 5
V2 i vee pulse(0 3 1u 0.1u 0.1u 2u 5u)
Rb i b 1k
Q1 c b vee q
Rc vcc c 1k
.model q npn",
            2.5871249905693774,
        ),
        (
            "V1 vcc vee 5
V2 g vee pulse(0 3 1u 0.1u 0.1u 2u 5u)
M1 c g vee vee nm w=10u l=1u
Rd vcc c 1k
.model nm nmos vto=0.7 kp=100u",
            3.7758877395125,
        ),
        (
            "V2 i vee pulse(0 3 1u 0.1u 0.1u 2u 5u)
R1 i c 1k
D1 c vee dm
.model dm d is=1e-14",
            0.33363923394636047,
        ),
    ] {
        let body = format!("{stage}\n.tran 20n 2u\n.meas tran a avg v(c,vee)\n.end\n");
        let control = format!("Grounded stage\n{}", body.replace("vee", "0"));
        let ground = transient(&control, "v(c)", 300)?;
        assert!((ground - expected).abs() < 1e-10);
        for rail in [-5, 0] {
            let deck = format!("Stage with local return\nVss vee 0 {rail}\n{body}");
            let value = transient(&deck, "v(c,vee),i(Vss)", 300)?;
            assert!(
                (value - ground).abs() < 1e-4 * ground,
                "{value} vs {ground}"
            );
        }
    }
    Ok(())
}
