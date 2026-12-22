#[path = "../../zams-osdi/tests/support/bsim4_ecl.rs"]
mod berkeley;
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use std::{path::Path, process::Command};
use zams_solve::{
    Circuit, CircuitBuilder, Config, ErrPreset, Method, ReducedPreset, Result, Simulator, Source,
    GROUND,
};

const H: f64 = 1. / (1u64 << 32) as f64;
// The solver budgets one evaluation worker per 64 devices.
const LANES: usize = 12 * 64;
const STEPS: usize = 16;

fn compile_limiter(dir: &Path) -> std::path::PathBuf {
    let limiter = dir.join("limiter.osdi");
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/support/mock_limiter.c");
    native::compile(&source, &limiter, &[]);
    limiter
}

fn circuit(path: &Path, limiter: Option<&Path>, sky: bool, tail: f64) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    // SAFETY: built from the in-tree fixture or pinned offline Berkeley bundle.
    unsafe { b.load_osdi_library(path)? };
    b.set_osdi_bypass(false);
    let [d, g] = ["d", "g"].map(|name| b.node(name));
    b.voltage(d, GROUND, Source::Dc(0.5));
    b.voltage(
        g,
        GROUND,
        Source::Pwl(vec![
            (0., 0.75),
            (7. * H, 0.75000014),
            (8. * H, 0.8),
            (16. * H, tail),
        ]),
    );
    let body = [("rbodymod".into(), 1.)];
    for _ in 0..LANES {
        b.add_osdi_instance(
            "bsim4_ecl",
            if sky { &body } else { &[] },
            &[],
            &[],
            &[d, g, GROUND, GROUND],
            27.,
        )?;
    }
    if let Some(limiter) = limiter {
        // Also replay a non-MX limiter in the same OSDILIM1 vector.
        // SAFETY: the in-tree one-state fixture implements the OSDI descriptor.
        unsafe { b.load_osdi_library(limiter)? };
        b.add_osdi_instance("limiter", &[], &[], &[], &[d, GROUND], 27.)?;
    }
    let mut c = b.build()?;
    if std::env::args().nth(1).as_deref() == Some("sim") {
        c.set_reduced_preset(Some(ReducedPreset::Mx {
            reference_max_step: H,
        }));
    }
    Ok(c)
}

fn bits(s: &Simulator) -> Vec<u64> {
    let mut v = vec![s.time.to_bits(), s.trajectory_hash];
    for row in [&s.x[..], s.accepted_charge(), s.accepted_qdot()]
        .into_iter()
        .chain((0..LANES).map(|i| s.accepted_osdi_states(i).unwrap()))
        .chain(s.accepted_osdi_states(LANES))
    {
        v.extend(row.iter().map(|x| x.to_bits()));
    }
    v
}

fn save(s: &Simulator) -> Result<Vec<u8>> {
    let mut image = Vec::new();
    s.save_analog(&mut image)?;
    Ok(image)
}

fn word(bytes: &[u8], at: usize) -> usize {
    u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap()) as usize
}

fn checksum(bytes: &mut [u8], at: usize) {
    let hash = zams_solve::fnv1a(zams_solve::FNV_OFFSET, &bytes[..at]);
    bytes[at..at + 8].copy_from_slice(&hash.to_le_bytes());
}

fn mx_body(image: &[u8]) -> usize {
    image.windows(8).position(|w| w == b"MXBYPAS1").unwrap() + 16
}

// Skip the endpoint flag, device count, first device index and lane length.
const FIRST_LANE: usize = 1 + 3 * 8;

fn reject_corruption(sim: &mut Simulator, image: &[u8], sky: bool) -> Result<()> {
    let before = save(sim)?;
    let body = mx_body(image);
    let tag = body - 16;
    let end = body + word(image, tag + 8);
    let mut reject = |mut bad: Vec<u8>| -> Result<()> {
        let tail = bad.len() - 8;
        checksum(&mut bad, tail);
        assert!(sim.restart_analog(&bad[..]).is_err());
        assert!(save(sim)? == before, "failed restore changed live state");
        Ok(())
    };
    // Repair the outer checksum so the section itself must catch damage.
    let mut bad = image.to_vec();
    bad[end - 1] ^= 1;
    reject(bad)?;
    let mut duplicate = image.to_vec();
    duplicate.splice(end + 8..end + 8, image[tag..end + 8].iter().copied());
    reject(duplicate)?;
    let mut wrong_limiters = image.to_vec();
    wrong_limiters[tag - 1] ^= 1;
    reject(wrong_limiters)?;
    let mut missing = image.to_vec();
    missing.drain(tag..end + 8);
    reject(missing)?;
    let mut truncated = image.to_vec();
    truncated.truncate(end - 1);
    truncated.extend([0; 8]);
    reject(truncated)?;

    // Also repair the section checksum to exercise semantic validation.
    let lane = body + FIRST_LANE;
    let first = lane - 16;
    let mut short = image.to_vec();
    let len = word(image, lane - 8) as u64;
    short[lane - 8..lane].copy_from_slice(&(len - 1).to_le_bytes());
    checksum(&mut short, end);
    reject(short)?;
    let reference = lane + 16 + 1 + 4;
    assert_eq!(image[lane + 16], 1);
    let hot = reference + word(image, lane + 8) * 8;
    assert_eq!(image[hot], sky as u8);
    let mut mutations = vec![
        (body, 2),
        (body + 1, image[body + 1] ^ 1),
        (first, 1),
        (lane + 17, 2),
        (lane, 0xff),
        (lane + 8, 0xff),
        (hot, 2),
    ];
    if sky {
        assert_ne!(image[hot + 1], 0, "expected a live SKY130 mirror");
        // Change one bit of a finite Taylor bias while leaving the mirror intact.
        mutations.push((reference + 24, image[reference + 24] ^ 1));
        // Reject an invalid layout or an out-of-bounds pin before prediction.
        mutations.extend([(hot + 2, 4), (hot + 4, 12)]);
    }
    for (at, value) in mutations {
        let mut bad = image.to_vec();
        bad[at] = value;
        checksum(&mut bad, end);
        reject(bad)?;
    }
    let mut bad = image.to_vec();
    bad[reference..reference + 8].copy_from_slice(&f64::NAN.to_le_bytes());
    checksum(&mut bad, end);
    reject(bad)?;
    Ok(())
}

fn parity(c: &Circuit, osdi_workers: usize, sky: bool) -> Result<()> {
    let cfg = Config {
        osdi_workers,
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        step_ladder: true,
        chord_depth: 2,
        errpreset: ErrPreset::Liberal,
        rtol: 2.5e-4,
        initial_step: H,
        max_step: H,
        adaptive: true,
        ..Default::default()
    };
    let start = || Simulator::new(c.worker_clone()?, cfg.clone(), vec![], true);
    let mut live = start()?;
    let mut writer = start()?;
    let mut trace = Vec::new();
    let mut images = Vec::new();
    let stop = 20. * H;
    for i in 1..=STEPS {
        live.step(stop)?;
        writer.step(stop)?;
        trace.push(bits(&live));
        assert_eq!(bits(&writer), trace[i - 1]);
        images.push(save(&writer)?);
    }
    // Startup and a rejected step can have cold banks. Exercise a
    // populated bank and require at least ten warm cuts per fixture.
    let warm: Vec<_> = images[..STEPS - 1]
        .iter()
        .filter(|image| image[mx_body(image) + FIRST_LANE + 16] == 1)
        .collect();
    assert!(warm.len() >= 10);
    if osdi_workers == 1 {
        reject_corruption(&mut writer, warm[0], sky)?;
        // Rewind a populated destination across the gate excursion too.
        writer.restart_analog(&warm[0][..])?;
        assert!(save(&writer)? == *warm[0]);
    }
    for (cut, image) in images.iter().enumerate().take(STEPS - 1) {
        let (mut restored, _) =
            Simulator::from_analog_checkpoint(c.worker_clone()?, cfg.clone(), true, &image[..])?;
        assert!(
            save(&restored)? == *image,
            "{osdi_workers}T cut {cut} round trip"
        );
        for (j, expected) in trace.iter().enumerate().skip(cut) {
            if j > cut {
                restored.step(stop)?;
            }
            let actual = bits(&restored);
            assert_eq!(actual.len(), expected.len());
            if let Some(k) = actual.iter().zip(expected).position(|(a, b)| a != b) {
                panic!(
                    "{osdi_workers}T cut {} step {} word {k}: {:x} != {:x}",
                    cut + 1,
                    j + 1,
                    actual[k],
                    expected[k]
                );
            }
        }
    }
    Ok(())
}

// The native policy is selected from argv once, independently of reduced Newton.
// Pass the preset as positional filters after libtest's option terminator.
fn run_mx() -> bool {
    if std::env::args().nth(1).as_deref() != Some("sim") {
        let status = Command::new(std::env::current_exe().unwrap())
            .args([
                "sim",
                "--exact",
                "--nocapture",
                "--",
                "--preset",
                "mx",
                std::thread::current().name().unwrap(),
            ])
            .status()
            .unwrap();
        assert!(status.success());
        return false;
    }
    true
}

const MOS: &str = r#"
// Four-terminal square-law MOS with a one-word native Taylor reference.
// Match the Berkeley V1 batch contract without an external model bundle.
#define MODEL_NAME "bsim4_ecl"
#define N 4
#define T 4
#define HAS_CHARGE 1
#define COLLAPSES 0
#define PARAMS 0
#define INST_PARAMS 0
#define STATES 12
#define BOUND X
#define state state[STATES]
#include "device.h"
#undef state

MOCK_EXPORT const uint32_t ZAMS_OSDI_STATELESS_INSTANCE=1;
MOCK_EXPORT const uint32_t ZAMS_OSDI_BYPASS_WORDS_V2=1;
MOCK_EXPORT const uint32_t ZAMS_OSDI_BYPASS_OFFSET_V2=OFF(hidden);
static char *node_names[]={"d","g","s","b"};
static OsdiParamOpvar params[]={PARAM("ids",PARA_KIND_OPVAR,PARA_TY_REAL)};
static void *access_param(void *inst,void *model,uint32_t id,uint32_t flags) {
    return &((Instance *)inst)->op;
}
static void configure(Model *m,OsdiInitInfo *out) {}
static void initialize(Instance *i,Model *m) {}
static uint32_t evaluate(Instance *i,Model *m,OsdiSimInfo *info) {
    double v=info->prev_solve[i->mapping[1]]-info->prev_solve[i->mapping[2]];
    for (int k=0;k<STATES;k++) info->next_state[i->state[k]]=v;
    double a=v;
    if (info->flags & (1u<<29)) {
        if ((info->flags & (1u<<28)) || fabs(v-i->hidden)>1e-4) i->hidden=v;
        a=i->hidden;
    }
    double gm=0.002*(a-0.4);
    i->op=gm*(0.5*(a-0.4)+(v-a));
    i->f[0]=i->op; i->f[2]=-i->op;
    i->g[1]=gm; i->g[2]=-gm; i->g[2*N+1]=-gm; i->g[2*N+2]=gm;
    return 0;
}
#define MOCK_BATCH
#include "descriptor.h"
"#;

fn compile_mos(dir: &Path) -> std::path::PathBuf {
    let mock = dir.join("mos.osdi");
    let source = dir.join("mos.c");
    std::fs::write(&source, MOS).unwrap();
    native::compile(&source, &mock, &[]);
    mock
}

fn offline_mos() -> Result<Circuit> {
    let dir = native::build_dir();
    let mock = compile_mos(&dir);
    let limiter = compile_limiter(&dir);
    circuit(&mock, Some(&limiter), false, 0.80000016)
}

#[test]
fn cx_disk_checkpoint_stays_untagged() -> Result<()> {
    let mut sim = Simulator::new(offline_mos()?, Config::default(), vec![], true)?;
    sim.advance(H)?;
    let bytes = save(&sim)?;
    assert!(bytes.windows(8).any(|w| w == b"OSDILIM1"));
    assert!(!bytes.windows(8).any(|w| w == b"MXBYPAS1"));
    sim.restart_analog(&bytes[..])?;
    assert!(save(&sim)? == bytes);
    Ok(())
}

#[test]
fn mx_disk_checkpoint_offline_mos() -> Result<()> {
    if !run_mx() {
        return Ok(());
    }
    let offline = offline_mos()?;
    for workers in [1, 4] {
        parity(&offline, workers, false)?;
    }
    Ok(())
}

#[test]
fn mx_disk_checkpoint_sky130() -> Result<()> {
    if !run_mx() {
        return Ok(());
    }
    if let Some(path) = berkeley::library() {
        let sky = circuit(&path, None, true, 0.80000016)?;
        for workers in [1, 4, 12] {
            parity(&sky, workers, true)?;
        }
    }
    Ok(())
}

#[test]
fn mx_prefix_preserves_the_bypass_checksum_after_a_tail_edit() -> Result<()> {
    use zams_solve::incremental_cache::{PrefixCacheStore, PrefixInputs};
    if !run_mx() {
        return Ok(());
    }
    let dir = native::build_dir();
    let mock = compile_mos(&dir);
    let limiter = compile_limiter(&dir);
    let store = PrefixCacheStore::new(&dir, 1)?;
    let inputs = PrefixInputs::default();
    let start = |tail| {
        Simulator::new(
            circuit(&mock, Some(&limiter), false, tail)?,
            Config {
                method: Method::SpiceTrap,
                reduced_newton: true,
                reduced_step_control: true,
                initial_step: H,
                max_step: H,
                ..Config::default()
            },
            vec![],
            true,
        )
    };
    let cut = 6. * H;
    let mut original = start(0.80000016)?;
    original.advance(cut)?;
    let key = store.save(&original, &inputs)?;
    let checkpoint = store.get(&key).unwrap().checkpoint;
    assert!(checkpoint.windows(8).any(|tag| tag == b"MXBYPAS1"));
    let mut resumed = start(0.825)?;
    assert!(resumed.restart_analog(&checkpoint[..]).is_err());
    assert!(store.resume(&mut resumed, cut, &inputs)?);
    let mut cold = start(0.825)?;
    cold.advance(cut)?;
    assert_eq!(bits(&resumed), bits(&cold));
    for sim in [&mut resumed, &mut cold] {
        sim.advance(16. * H)?;
    }
    assert_eq!(bits(&resumed), bits(&cold));
    Ok(())
}
