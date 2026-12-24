//! Replay sampled rail voltages through the power-domain FSM kernel and
//! check each domain's final state. All times are integer femtoseconds.
use crate::outcome::{self, Check, Exit};
use std::{
    io::{Read, Write},
    path::Path,
    process::ExitCode,
};
use zams_cli::cosim_config::reader::Json;
use zams_solve::power_fsm::{
    parse_ptl, power_state_digest, Action, DomainState, PowerDomain, PowerError, PowerFsm,
};

const MAX_INPUT: u64 = 64 << 20;

struct Domain {
    name: String,
    config: PowerDomain,
    expect: Option<DomainState>,
}

fn state(name: &str) -> Option<DomainState> {
    Some(match name {
        "OFF" => DomainState::Off,
        "RAMP" => DomainState::Ramp,
        "ON" => DomainState::On,
        "BROWNOUT" => DomainState::Brownout,
        _ => return None,
    })
}
fn label(s: DomainState) -> &'static str {
    match s {
        DomainState::Off => "OFF",
        DomainState::Ramp => "RAMP",
        DomainState::On => "ON",
        DomainState::Brownout => "BROWNOUT",
    }
}
fn femtoseconds(j: &mut Json) -> crate::Result<u64> {
    let token = j.number()?;
    token
        .parse::<u64>()
        .ok()
        .filter(|_| token.bytes().all(|b| b.is_ascii_digit()))
        .ok_or_else(|| format!("expected integer femtoseconds, got {token}").into())
}
fn volts(j: &mut Json) -> crate::Result<f64> {
    let v: f64 = j.number()?.parse()?;
    v.is_finite()
        .then_some(v)
        .ok_or_else(|| "expected finite volts".into())
}
fn kernel(e: PowerError) -> Box<dyn std::error::Error> {
    // Malformed sample rows come from the input file, not from execution.
    let exit = match e.exit_code {
        2 => Exit::Usage,
        _ => Exit::Input,
    };
    exit.error(format!("power_fsm: {}", e.reason_code))
}

fn domain(j: &mut Json) -> crate::Result<Domain> {
    let mut name = String::new();
    let mut expect = None;
    let [mut v_off, mut v_on, mut v_rec] = [None; 3];
    let mut config = PowerDomain {
        v_off: 0.,
        v_on: 0.,
        v_rec: 0.,
        t_min_dwell_fs: 0,
        ramp_fs: 0,
        por_release: vec![],
        isolation: vec![],
    };
    j.object(|key, j| {
        match key {
            "name" => name = j.string()?,
            "v_off" => v_off = Some(volts(j)?),
            "v_on" => v_on = Some(volts(j)?),
            "v_rec" => v_rec = Some(volts(j)?),
            "ramp_fs" => config.ramp_fs = femtoseconds(j)?,
            "t_min_dwell_fs" => config.t_min_dwell_fs = femtoseconds(j)?,
            "por_release" => config.por_release = j.array(|j| j.string())?,
            "isolation" => j.object(|port, j| {
                config.isolation.push((port.into(), j.boolean()?));
                Ok(())
            })?,
            "expect" => {
                let s = j.string()?;
                expect = Some(state(&s).ok_or_else(|| format!("unknown power state {s}"))?);
            }
            _ => return Err(format!("unknown power domain field {key}").into()),
        }
        Ok(())
    })?;
    if name.is_empty()
        || name.as_bytes()[0].is_ascii_digit()
        || !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
    {
        return Err(format!("invalid power domain name {name:?}").into());
    }
    let missing = || format!("power domain {name} needs v_off, v_on and v_rec");
    config.v_off = v_off.ok_or_else(missing)?;
    config.v_on = v_on.ok_or_else(missing)?;
    config.v_rec = v_rec.ok_or_else(missing)?;
    Ok(Domain {
        name,
        config,
        expect,
    })
}

fn read_input(path: &Path) -> crate::Result<String> {
    let file = std::fs::File::open(path)?;
    let meta = file.metadata()?;
    if !meta.is_file() || meta.len() > MAX_INPUT {
        return Err(format!(
            "{}: expected a regular file of at most 64 MiB",
            path.display()
        )
        .into());
    }
    let mut bytes = Vec::new();
    file.take(MAX_INPUT + 1).read_to_end(&mut bytes)?;
    if bytes.len() as u64 > MAX_INPUT {
        return Err(format!("{}: input exceeds 64 MiB", path.display()).into());
    }
    Ok(String::from_utf8(bytes).map_err(|_| "power FSM input is not UTF-8")?)
}

pub(super) fn run(input: &Path, args: &[String], help: &str) -> crate::Result<ExitCode> {
    let flags = crate::parse_flags(args.iter().cloned(), &["--out"])?.ok_or(help)?;
    let out = match flags.get("--out") {
        Some(p) => {
            let dest =
                zams_cli::publish::regular_output_path(Path::new(p)).map_err(outcome::output)?;
            if input.canonicalize().is_ok_and(|src| src == dest) {
                return Err(Exit::Usage.error("output would overwrite input"));
            }
            Some(dest)
        }
        None => None,
    };
    outcome::phase(Exit::Input);
    let src = read_input(input)?;
    let mut json = Json::new(&src, "power FSM");
    let mut schema = String::new();
    let mut domains = vec![];
    let mut samples: Vec<(u64, Vec<f64>)> = vec![];
    json.object(|key, j| {
        match key {
            "schema" => schema = j.string()?,
            "domains" => domains = j.array(domain)?,
            "samples" => {
                samples = j.array(|j| {
                    let mut t = None;
                    let mut v = vec![];
                    j.array(|j| {
                        if t.is_none() {
                            t = Some(femtoseconds(j)?);
                        } else {
                            v.push(volts(j)?);
                        }
                        Ok(())
                    })?;
                    Ok((t.ok_or("empty power sample row")?, v))
                })?
            }
            _ => return Err(format!("unknown power FSM field {key}").into()),
        }
        Ok(())
    })?;
    if schema != "zams.power_fsm/1" || !json.rest().is_empty() {
        return Err("expected one zams.power_fsm/1 object".into());
    }
    if domains.is_empty() || samples.is_empty() {
        return Err("power FSM needs nonempty domains and samples".into());
    }
    let mut names = std::collections::BTreeSet::new();
    if !domains.iter().all(|d| names.insert(d.name.as_str())) {
        return Err("duplicate power domain name".into());
    }
    let mut fsm =
        PowerFsm::new(domains.iter().map(|d| d.config.clone()).collect()).map_err(kernel)?;
    // Last state per (tick, domain) keeps the timeline strictly ordered.
    let mut timeline = std::collections::BTreeMap::new();
    let mut isolated = vec![false; domains.len()];
    let mut events = 0usize;
    for (t, v) in &samples {
        for e in fsm.tick(*t, v).map_err(kernel)? {
            events += 1;
            match e.action {
                Action::State(s) => {
                    timeline.insert((e.at_fs, domains[e.domain].name.as_str()), s);
                }
                Action::Clamp(_, level) => isolated[e.domain] = level.is_some(),
                Action::AssertPor | Action::ReleasePor(_) => (),
            }
        }
    }
    let states = fsm.states();
    let digest = power_state_digest(&states, &[], &isolated);
    if let Some(dest) = &out {
        outcome::phase(Exit::Output);
        let mut ptl = String::from("#zams.ptl/1 tick_fs=1\n");
        for ((t, name), s) in &timeline {
            ptl += &format!("{t} {name} {}\n", label(*s));
        }
        // The writer must stay readable by the strict timeline parser.
        parse_ptl(&ptl, 0..=u64::MAX).map_err(kernel)?;
        zams_cli::publish::write_atomic_synced(dest, ptl.as_bytes()).map_err(outcome::output)?;
        outcome::artifact(dest, dest, true)?;
    }
    outcome::field("power_sha256", crate::quoted(&digest));
    outcome::field("events", events.to_string());
    let mut w = outcome::stdout();
    for (d, &(s, since, _)) in domains.iter().zip(&states) {
        let exit = match d.expect {
            None => Exit::Ok,
            Some(want) if want == s => Exit::Ok,
            // A ramp still in progress may yet reach the expected state.
            Some(_) if s == DomainState::Ramp => Exit::Inconclusive,
            Some(_) => Exit::Fail,
        };
        let mut check = Check::new(d.name.clone(), "power_state", exit);
        check.binding = d.expect.is_some();
        check.value = Some(s as u8 as f64);
        check.object = Some(label(s).into());
        check.t_s = Some(since as f64 / 1e15);
        check.reason = d.expect.map(|want| format!("expect {}", label(want)));
        if !outcome::json() {
            writeln!(
                w,
                "{} {} {} since_fs={since}{}",
                exit.status(d.expect.is_some()),
                d.name,
                label(s),
                d.expect
                    .map_or(String::new(), |e| format!(" expect={}", label(e)))
            )?;
        }
        outcome::check(check);
    }
    if !outcome::json() {
        writeln!(w, "power_sha256 {digest} events={events}")?;
    }
    Ok(ExitCode::SUCCESS)
}
