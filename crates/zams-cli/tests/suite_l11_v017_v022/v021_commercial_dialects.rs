//! Every benchmark has an independent physical oracle. A failure to compile,
//! report, execute or match even one deck fails the entire suite.
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{f64::consts::FRAC_1_SQRT_2 as POLE, fs, process::Command};
type Case = (
    &'static str,
    &'static str,
    &'static str,
    &'static str,
    &'static [f64],
);
const SPECTRE: [Case; 20] = [
    (
        "trimmed tap",
        "dc",
        "v(out)",
        "parameters trim=1 top=(trim>0?2kOhm:4kOhm)
drive (a 0) vsource dc=3V
upper (a out) resistor r=top
lower (out 0) resistor r=1k
save out
op dc",
        &[1.],
    ),
    (
        "feedback resistance",
        "dc",
        "i(vd)",
        "model sheet resistor r=4k
vd (d 0) vsource dc=2
feedback (d 0) sheet m=4",
        &[-0.002],
    ),
    (
        "integrator pole",
        "ac",
        "v(out)",
        "model polycap capacitor c=1nF
drive (a 0) vsource mag=1
r (a out) resistor r=1k
c (out 0) polycap
gain ac freq=159154.943",
        &[POLE],
    ),
    (
        "matching pad",
        "dc",
        "v(out)",
        r#"v (a 0) vsource dc=1
pad (a out) resistor r=50
load (out 0) nport file="match.s1p""#,
        &[0.5],
    ),
    (
        "loop break",
        "stb",
        "",
        "drive (a 0) vsource dc=1 mag=1
sense (a b) iprobe
feed (b x) resistor r=2k
load (x 0) resistor r=1k
s stb probe=sense freq=1k",
        &[0.],
    ),
    (
        "johnson floor",
        "noise",
        "",
        "v (in 0) vsource mag=1
source (in out) resistor r=1k
term (out 0) resistor r=1k
n (out 0) noise iprobe=v freq=1k",
        &[4. * 1.380649e-23 * 300.15 * 500.],
    ),
    (
        "bias ladder",
        "dc",
        "v(x)",
        "parameters bias=1
src (in 0) vsource dc=bias
a (in x) resistor r=1k
b (x y) resistor r=2k
c (y 0) resistor r=1k
scan dc param=bias start=0 stop=2 step=1",
        &[0., 0.75, 1.5],
    ),
    (
        "transimpedance trims",
        "dc",
        "v(o)",
        "parameters ib=1m
ref (0 o) isource dc=ib
r (o 0) resistor r=1k
base dc
raise alter param=ib value=2m
load altergroup {
r (o 0) resistor r=750
}",
        &[1., 2., 1.5],
    ),
    (
        "sample discharge",
        "sim",
        "v(x)",
        "ic x=1
hold (x 0) capacitor c=1n
leak (x 0) resistor r=1k
decay tran stop=1u maxstep=5n skipdc=yes",
        &[0.36787944117],
    ),
    (
        "inline termination",
        "dc",
        "i(bias)",
        "inline subckt tap (p n)
parameters unit=1k
tap (p n) resistor r=unit
dummy (p n) resistor r=2*unit
ends tap
bias (a 0) vsource dc=2
leg (a 0) tap unit=2k",
        &[-0.0015],
    ),
    (
        "thermal drift",
        "dc",
        "i(v)",
        "simulatorOptions options temp=75 tnom=25
v (in 0) vsource dc=3
hot (in 0) resistor r=1k tc1=0.01",
        &[-0.002],
    ),
    (
        "junction clamp",
        "dc",
        "v(o)",
        "model pn diode is=1p n=1
pull (0 o) isource dc=1m
clamp (o 0) pn
nodeset o=0.5",
        // Shockley voltage at 1 mA, Vt ln(1 + 1e9).
        &[0.5360],
    ),
    (
        "common source",
        "dc",
        "v(d)",
        "model nch mos1 type=n vto=0.5 kp=100u lambda=0
vdd (s 0) vsource dc=2
vin (g 0) vsource dc=1.5
load (s d) resistor r=1k
amp (d g 0 0) nch w=10u l=1u",
        &[1.5],
    ),
    (
        "current mirror",
        "dc",
        "i(vtest)",
        "model n mos1 type=n vto=0.4 kp=200u lambda=0
ref (0 g) isource dc=100u
diodeConnected (g g 0 0) n w=4u l=1u
copy (out g 0 0) n w=8u l=1u
vtest (out 0) vsource dc=2",
        &[-0.0002],
    ),
    (
        "cmos inverter",
        "dc",
        "v(y)",
        "model n mos1 type=n vto=0.4 kp=100u
model p mos1 type=p vto=-0.4 kp=50u
supply (vdd 0) vsource dc=1.8
gate (a 0) vsource dc=0
mn (y a 0 0) n w=1u l=1u
mp (y a vdd vdd) p w=2u l=1u
bleed (y 0) resistor r=1G",
        &[1.799987],
    ),
    (
        "nested attenuator",
        "dc",
        "v(y)",
        "subckt cell (a b)
subckt arm (a b)
r (a b) resistor r=2k
ends arm
top (a b) arm
base (b 0) resistor r=1k
ends cell
v (in 0) vsource dc=6
pad (in y) cell",
        &[2.],
    ),
    (
        "resonant shunt",
        "ac",
        "v(o)",
        "v (a 0) vsource mag=1
r (a o) resistor r=50
l (o 0) inductor l=1m
c (o 0) capacitor c=1n
resp ac freq=159154.943",
        &[1.],
    ),
    (
        "capacitive divider",
        "ac",
        "v(y)",
        "v (a 0) vsource mag=1
c1 (a y) capacitor c=1n m=3
c2 (y 0) capacitor c=1n
bias (y 0) resistor r=1G
a1 ac freq=1M",
        &[0.75],
    ),
    (
        "line regulation",
        "dc",
        "v(out)",
        "vin (a 0) vsource dc=0
r (a out) resistor r=500
sink (out 0) isource dc=1m
reg dc dev=vin param=dc start=1 stop=2 step=0.5",
        &[0.5, 1., 1.5],
    ),
    (
        "split rail summer",
        "dc",
        "v(m)",
        "vp (p 0) vsource dc=4
vn (n 0) vsource dc=-2
rp (p m) resistor r=2k
rn (n m) resistor r=1k
inject (0 m) isource dc=1.5m",
        &[1.],
    ),
];
const HSPICE: [Case; 20] = [
    (
        "quoted gain",
        "dc",
        "v(out)",
        ".option post accurate probe ingold=2
.param rf=9k ri=1k gain='1 + rf/ri'
Vin a 0 50m
Eamp out 0 vol='gain*v(a)'
Rl out 0 10k",
        &[0.5],
    ),
    (
        "ota",
        "dc",
        "v(out)",
        "Vp p 0 1.1
Vn n 0 1
Gm 0 out cur='2m*(v(p)-v(n))'
Ro out 0 5k",
        &[1.],
    ),
    (
        "temperature sensor",
        "dc",
        "v(t)",
        ".temp 77
.param rt='1k*(1+0.004*(temper-27))'
Ib 0 t 1m
Rtd t 0 'rt'",
        &[1.2],
    ),
    (
        "squarer",
        "dc",
        "v(y)",
        "Vin a 0 0.4
E1 y 0 poly(1) a 0 0.1 0 2
R1 y 0 5k",
        &[0.42],
    ),
    (
        "mixer",
        "dc",
        "v(y)",
        "Vrf a 0 2
Vlo b 0 3
Gmix 0 y poly(2) a 0 b 0 0 0 0 0 1m
Rload y 0 100",
        &[0.6],
    ),
    (
        "parallel bias bank",
        "dc",
        "i(vb)",
        ".subckt bank p
R1 p 0 6k m=2
R2 p 0 3k
.ends
Vb p 0 1
X1 p bank m=3",
        &[-0.002],
    ),
    (
        "load line",
        "dc",
        "v(y)",
        ".param pull=1k
Vcc s 0 3
Rup s y 'pull'
Rdn y 0 2k
.alter heavy
.param pull=4k",
        &[2., 1.],
    ),
    (
        "matched pair",
        "dc",
        "v(dp)",
        ".model n nmos level=1 kp=200u vto=0.4
Vdd d 0 3
Vcm g 0 1.5
M1 dp g s 0 n w=10u l=1u
M2 dn g s 0 n w=10u l=1u
R1 d dp 5k
R2 d dn 5k
Itail s 0 200u",
        &[2.5],
    ),
    (
        "parallel output mos",
        "dc",
        "i(vd)",
        ".model n nmos level=1 kp=100u vto=0.5
Vd d 0 2
Vg g 0 1
Mout d g 0 0 n w=4u l=1u m=4",
        &[-0.0002],
    ),
    (
        "bipolar sink",
        "dc",
        "i(vc)",
        ".model nb npn is=1e-15 bf=100
Vc c 0 3
Ib 0 b 1u
Q1 c b 0 nb m=2",
        &[-0.0001],
    ),
    (
        "ptat junctions",
        "dc",
        "v(delta)",
        ".model pn d is=1p
I1 0 a 1m
I2 0 b 1m
D1 a 0 pn
D2 b 0 pn m=8
Ediff delta 0 a b 1",
        // The area ratio gives a PTAT difference of Vt ln(8).
        &[0.053783],
    ),
    (
        "op amp feedback",
        "dc",
        "v(y)",
        "Vsig s 0 0.1
Eop y 0 s n 1e5
Rf y n 9k
Rg n 0 1k",
        &[10000. / 10001.],
    ),
    (
        "rc delay",
        "sim",
        "v(y)",
        "Vin a 0 pwl(0 0 1u 1 4u 1)
R1 a y 1k
C1 y 0 1n
.tran 10n 4u
.meas tran delay trig v(a) val=0.5 rise=1 targ v(y) val=0.5 rise=1",
        &[0.96853],
    ),
    (
        "window average",
        "sim",
        "v(out)",
        "Vs x 0 pwl(0 0 2u 4)
R1 x out 3k
R2 out 0 1k
.tran 20n 2u
.meas tran mean avg v(out) from=0.5u to=1.5u",
        &[1.],
    ),
    (
        "threshold",
        "dc",
        "v(o)",
        "Vin a 0 0
E1 o 0 vol='v(a)-0.25'
.dc Vin 0 1 0.25
.meas dc threshold when v(o)=0.5 rise=1",
        &[-0.25, 0., 0.25, 0.5, 0.75],
    ),
    (
        "transresistance",
        "dc",
        "v(out)",
        "Vsen a 0 0
Iphoto 0 a 25u
Htia out 0 Vsen 20k
Rf out 0 2k",
        &[0.5],
    ),
    (
        "diode limiter",
        "dc",
        "v(o)",
        ".model pin d is=1p
V1 a 0 1
Rlim a o 1k
D1 o 0 pin
D2 0 o pin",
        &[0.51717],
    ),
    (
        "current feedback",
        "dc",
        "v(y)",
        "Vs s 0 2
Rin s p 2k
Vsense p 0 0
Fcopy 0 y Vsense 3
Rout y 0 2k",
        &[6.],
    ),
    (
        "bandpass",
        "ac",
        "v(o)",
        "Vac a 0 ac 2
C1 a b 1n
L1 b o 1m
Rload o 0 100
.ac lin 1 159154.943 159154.943
.meas ac peak find vm(o) at=159154.943",
        &[2.],
    ),
    (
        "bridge",
        "dc",
        "v(delta)",
        "Vexc p 0 5
R1 p a 1k
R2 a 0 1k
R3 p b 3k
R4 b 0 2k
Ediff delta 0 a b 1",
        &[0.5],
    ),
];
const LTSPICE: [Case; 21] = [
    (
        "stepped source",
        "dc",
        "v(y)",
        ".param gain=1
.step param gain list 1 2 4
V1 x 0 0.25
BVgain y 0 V=V(x)*{gain}
R1 y 0 1k",
        &[0.25, 0.5, 1.],
    ),
    (
        "load sweep",
        "dc",
        "v(out)",
        ".param load=1k
.step param load list 1k 3k
Vb out 0 4 Rser=1k
Rload out 0 {load}",
        &[2., 3.],
    ),
    (
        "electrolytic esr",
        "ac",
        "v(o)",
        "V1 i 0 ac 1
Rs i o 10
C1 o 0 1u Rser=10
.ac lin 1 15915.4943 15915.4943",
        &[0.632455532],
    ),
    (
        "leaky bypass",
        "dc",
        "v(y)",
        "Ib 0 y 10u
C1 y 0 4.7u Rpar=100k
R1 y 0 100k",
        &[0.5],
    ),
    (
        "winding loss",
        "dc",
        "v(o)",
        "V1 in 0 5
L1 in o 10m Rser=2
RL o 0 8",
        &[4.],
    ),
    (
        "self resonance",
        "ac",
        "v(o)",
        "V1 in 0 ac 1
R1 in o 100
L1 o 0 1m Cpar=1n Rpar=100
.ac lin 1 159154.943 159154.943",
        &[0.5],
    ),
    (
        "probe capacitance",
        "ac",
        "v(x)",
        "V1 x 0 ac 1 Rser=100 Cpar=10n
.ac lin 1 159154.943 159154.943",
        &[POLE],
    ),
    (
        "cap bank",
        "ac",
        "v(o)",
        "V1 a 0 ac 1
R1 a o 500
Cbank o 0 500p m=2 Cpar=500p
.ac lin 1 159154.943 159154.943",
        &[POLE],
    ),
    (
        "nonlinear charge",
        "ac",
        "v(out)",
        "V1 a 0 dc 1 ac 1
R1 a out 1k
C1 out 0 Q=0.5n*x+0.25n*x*x
.ac lin 1 159154.943 159154.943",
        &[POLE],
    ),
    (
        "nonlinear flux",
        "ac",
        "v(o)",
        "V1 a 0 dc 1 ac 1
L1 a o flux=0.7m*x+100*x*x*x
Rload o 0 1k
.ac lin 1 159154.943 159154.943",
        &[POLE],
    ),
    (
        "current ramp",
        "sim",
        "v(y)",
        ".option plotwinsize=0
I1 0 y 1m
C1 y 0 Q=1n*x
.ic v(y)=0
.tran 10n 1u uic
.meas tran sample find v(y) at=1u",
        &[1.],
    ),
    (
        "decaying field",
        "sim",
        "i(L1)",
        "V1 a 0 1
L1 a b 1m ic=2m
R1 b 0 1k
.tran 5n 1u uic",
        &[0.0013678794],
    ),
    (
        "transformer",
        "ac",
        "v(b)",
        "V1 a 0 ac 1
L1 a 0 1m Rser=1m
L2 b 0 4m
K1 L1 L2 0.99
R2 b 0 1G
.ac lin 1 1000 1000",
        &[1.98],
    ),
    (
        "foldback load",
        "dc",
        "i(v1)",
        "V1 a 0 5
BIload a 0 I=if(V(a)>3,2m,1m)
Rsh a 0 10k",
        &[-0.0025],
    ),
    (
        "window comparator",
        "dc",
        "v(y)",
        "V1 a 0 0
BVwindow y 0 V=if(abs(V(a))<1,3.3,0)
.dc V1 -2 2 1
.meas dc center find v(y) at=0",
        &[0., 0., 3.3, 0., 0.],
    ),
    (
        "damped output",
        "ac",
        "v(y)",
        "V1 a 0 ac 1
L1 a y 1m Rser=50
C1 y 0 1n Rpar=100
.ac lin 1 159154.943 159154.943
.meas ac pass find vm(y) at=159154.943",
        // |1 + (50+j1000)(0.01+j0.001)| = hypot(0.5,10.05).
        &[1. / 10.0623059],
    ),
    // Successive rising edges at C lag A by two inverter delays out of six.
    (
        "CMOS ring",
        "sim",
        "v(a)",
        ".model n nmos level=1 kp=200u vto=0.4
.model p pmos level=1 kp=100u vto=-0.4
.subckt inv a y vdd
mn y a 0 0 n w=2u l=1u
mp y a vdd vdd p w=4u l=1u
cl y 0 100f
.ends
vdd vdd 0 1.8
x1 c a vdd inv
x2 a b vdd inv
x3 b c vdd inv
.ic v(a)=0 v(b)=1.8 v(c)=0
.tran 10p 10n uic
.meas tran period trig v(a) val=0.9 rise=2 targ v(a) val=0.9 rise=3
.meas tran high max v(a)
.meas tran stagger trig v(a) val=0.9 rise=2 targ v(c) val=0.9 rise=2",
        &[3.],
    ),
    // At one time constant, y = 2 - (2 - Vcap(0)) / (2e).
    // The terminal .ic seeds the private plate unless the capacitor
    // specifies its own initial voltage.
    (
        "snubber",
        "sim",
        "v(y)",
        "V1 a 0 2
R1 a y 100
C1 y 0 10n Rser=100
.ic v(y)=1
.tran 5n 2u uic",
        &[2. - 0.5 / std::f64::consts::E],
    ),
    (
        "snubber with uncharged capacitor",
        "sim",
        "v(y)",
        "V1 a 0 2
R1 a y 100
C1 y 0 10n Rser=100 ic=0
.ic v(y)=1
.tran 5n 2u uic",
        &[1.63212056],
    ),
    (
        "rl high pass",
        "ac",
        "v(y)",
        "V1 a 0 ac 1
R1 a y 1k
L1 y 0 flux=2m*x m=2
.ac lin 1 159154.943 159154.943",
        &[POLE],
    ),
    (
        "rectified sine",
        "sim",
        "v(out)",
        "V1 in 0 sin(0 2 1k)
BVrect out 0 V=abs(V(in))
Rl out 0 100
.tran 1u 750u
.meas tran peak max v(out) from=0 to=750u",
        &[2.],
    ),
];

// Parse the JSON envelope, check every card status and independently
// account for every statement, including header and brace lines.
fn verify_report(text: &str, dialect: &str, src: &str) {
    use zams_cli::cosim_config::reader::Json;
    let mut json = Json::new(text, "compat");
    let mut lines = std::collections::BTreeSet::new();
    let mut saw_dialect = false;
    let mut saw_ignores = false;
    let mut schema = None;
    json.object(|key, field| match key {
        "schema" => {
            schema = Some(field.string()?);
            Ok(())
        }
        "exit_code" => {
            assert_eq!(field.number()?, "0");
            Ok(())
        }
        "summary" => field.object(|key, j| {
            match key {
                "dialect" => {
                    assert_eq!(j.string()?, dialect);
                    saw_dialect = true;
                }
                "status" => assert_eq!(j.string()?, "supported", "{text}"),
                "silent_ignores" => {
                    assert_eq!(j.number()?, "0");
                    saw_ignores = true;
                }
                "unsupported_count" => assert_eq!(j.number()?, "0"),
                "supported_idioms" => assert!(!j.array(|v| v.string())?.is_empty()),
                "cards" => {
                    j.array(|v| {
                        let mut status = String::new();
                        v.object(|k, f| {
                            match k {
                                "line" => {
                                    lines.insert(f.number()?.parse::<usize>()?);
                                }
                                "status" => status = f.string()?,
                                "diagnostic" => assert!(f.string()?.is_empty()),
                                "suggestion" | "file" | "card" => assert!(!f.string()?.is_empty()),
                                _ => panic!("unexpected card field {k}"),
                            }
                            Ok(())
                        })?;
                        assert_eq!(status, "supported");
                        Ok(())
                    })?;
                }
                _ => panic!("unexpected report field {key}"),
            }
            Ok(())
        }),
        _ => field.skip_value(64),
    })
    .unwrap();
    assert_eq!(schema.as_deref(), Some("zams.result/3"));
    assert!(json.rest().is_empty() && saw_dialect && saw_ignores);
    for (line, statement) in src.lines().enumerate() {
        if !statement.starts_with('*') && statement != ".end" {
            assert!(lines.contains(&(line + 1)), "missing {statement} in {text}");
        }
    }
}

fn run(dialect: &str, ext: &str, cases: &[Case]) {
    let dir = test_dir::create("commercial");
    fs::write(dir.join("match.s1p"), "# Hz S RI R 50\n1e3 0 0\n").unwrap();
    let mut failed = Vec::new();
    for (i, &(name, cmd, probe, body, expected)) in cases.iter().enumerate() {
        let path = dir.join(format!("case{i}.{ext}"));
        let src = if ext == "scs" {
            format!("simulator lang=spectre\nglobal 0\n{body}\n")
        } else {
            format!("* {name}\n{body}\n.end\n")
        };
        fs::write(&path, &src).unwrap();
        let compat = Command::new(env!("CARGO_BIN_EXE_zams"))
            .arg("compat")
            .arg(&path)
            .arg("--json")
            .output()
            .unwrap();
        let json = String::from_utf8(compat.stdout).unwrap();
        if compat.status.success() {
            verify_report(&json, dialect, &src);
        }
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        command.arg(cmd).arg(&path);
        if !probe.is_empty() {
            command.args(["--probe", probe]);
        }
        let sim = command.output().unwrap();
        let log = String::from_utf8(sim.stderr).unwrap();
        let csv = String::from_utf8(sim.stdout).unwrap();
        let column = match cmd {
            "ac" | "stb" => Some(3),
            "noise" => Some(1),
            _ => None,
        };
        let mut rows: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|row| {
                let mut fields = row.split(',');
                column
                    .map_or_else(|| row.rsplit(',').next(), |n| fields.nth(n))
                    .and_then(|v| v.parse::<f64>().ok())
                    .unwrap_or(f64::NAN)
            })
            .collect();
        if name == "CMOS ring" {
            let reading = |label: &str| {
                log.lines()
                    .find_map(|l| l.strip_prefix(label)?.parse::<f64>().ok())
                    .unwrap_or(f64::NAN)
            };
            assert!(reading("high = ") > 1.7 && reading("period = ") > 0.);
            rows = vec![reading("period = ") / reading("stagger = ")];
        } else if cmd == "sim" {
            rows = rows.into_iter().rev().take(1).collect();
        }
        let close = |actual: f64, want: f64| {
            (actual - want).abs()
                <= if want == 0. {
                    1e-8
                } else {
                    want.abs()
                        * if cmd == "sim" || body.contains("diode") || body.contains(".model p") {
                            1e-3
                        } else {
                            2e-5
                        }
                }
        };
        let measure = match name {
            "rc delay" => Some(("delay", 0.734472e-6)),
            "window average" => Some(("mean", 0.5)),
            "threshold" => Some(("threshold", 0.75)),
            "bandpass" | "rectified sine" => Some(("peak", 2.)),
            "current ramp" => Some(("sample", 1.)),
            "window comparator" => Some(("center", 3.3)),
            "damped output" => Some(("pass", expected[0])),
            _ => None,
        };
        let measured = measure.is_none_or(|(key, want)| {
            log.lines().any(|l| {
                l.strip_prefix(&format!("{key} = "))
                    .and_then(|v| v.parse().ok())
                    .is_some_and(|x| close(x, want))
            })
        });
        if !sim.status.success()
            || !compat.status.success()
            || !measured
            || rows.len() != expected.len()
            || !rows.iter().zip(expected).all(|(&x, &want)| close(x, want))
        {
            failed.push(format!(
                "{name}: {log} rows={rows:?} expected={expected:?} {json}"
            ));
        }
    }
    fs::remove_dir_all(dir).unwrap();
    assert!(
        failed.is_empty(),
        "{}/{} passed\n{}",
        cases.len() - failed.len(),
        cases.len(),
        failed.join("\n")
    );
}
#[test]
fn spectre() {
    run("spectre", "scs", &SPECTRE)
}
#[test]
fn hspice() {
    run("hspice", "hsp", &HSPICE)
}
#[test]
fn ltspice() {
    run("ltspice", "net", &LTSPICE)
}

#[test]
fn rejected_inputs_are_located_and_never_run() {
    let dir = test_dir::create("unsupported");
    fs::write(dir.join("bad.inc"), "* corner\n.option physicsX=1").unwrap();
    // Each element is below unity. Equal-phase drive of both ports has gain 1.2.
    fs::write(
        dir.join("active.s2p"),
        "# Hz S RI R 50\n1e6 0.6 0 0.6 0 0.6 0 0.6 0\n",
    )
    .unwrap();
    for (ext, src, file, line, reason) in [
        (
            "sp",
            "simulator nonsense=1\nV1 x 0 1",
            "input.sp",
            1,
            "unsupported simulator",
        ),
        (
            "sp",
            "* bad MOS model\nV1 x 0 1\n.model nm nmos level=1 mystery=3",
            "input.sp",
            3,
            "mystery",
        ),
        (
            "sp",
            "* preset\nV1 x 0 1\n.option errpreset=bogus",
            "input.sp",
            3,
            "errpreset",
        ),
        (
            "sp",
            ".protect\n!encrypted\n.unprotect",
            "input.sp",
            1,
            "encrypted",
        ),
        (
            "hsp",
            "* block\n.protect\n000011ABCDEF\n.unprotect",
            "input.hsp",
            2,
            "encrypted",
        ),
        (
            "sp",
            "* option\nV1 x 0 1\n.include bad.inc",
            "bad.inc",
            2,
            "physicsx",
        ),
        (
            "net",
            "* viewer\nV1 x 0 1\n.option plotwinsize=4",
            "input.net",
            3,
            "plotwinsize",
        ),
        (
            "sp",
            "* bogus model\nV1 x 0 1\n.model ghost unobtainium x=2",
            "input.sp",
            3,
            "unobtainium",
        ),
        (
            "sp",
            "* duplicate field on an unused passive\nV1 x 0 1\n.model film R(res=1k ibad=5 IBAD=3)",
            "input.sp",
            3,
            "ibad",
        ),
        (
            "sp",
            "* bogus device\nV1 x 0 1\nC1 x 0 1u Rser=1 fictitious=1",
            "input.sp",
            3,
            "fictitious",
        ),
        (
            "scs",
            "simulator lang=spectre\nV (x 0) vsource dc=1\nbad simulatorPhysics fake=1",
            "input.scs",
            3,
            "simulatorPhysics",
        ),
        (
            "scs",
            "simulator lang=spectre\nV (x 0) vsource dc=1\nN (x 0 y 0) nport file=\"active.s2p\"",
            "input.scs",
            3,
            "NPORT_NON_PASSIVE",
        ),
        (
            "sp",
            "* multi\nV1 a 0 1\n.option bogus=1\n.invalid statement\n.model unused unknown",
            "input.sp",
            3,
            "bogus",
        ),
    ] {
        let path = dir.join(format!("input.{ext}"));
        fs::write(&path, src).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .arg("compat")
            .arg(&path)
            .arg("--json")
            .output()
            .unwrap();
        let json = String::from_utf8(out.stdout).unwrap();
        assert_eq!(out.status.code(), Some(3), "{src} {json}");
        assert!(
            json.contains(r#""silent_ignores":0"#)
                && json.contains(reason)
                && json.contains(&format!(r#"{file}","line":{line},"#))
                && json.contains(r#""status":"unsupported""#)
                && json.contains(r#""suggestion":""#),
            "{json}"
        );
        if reason == "NPORT_NON_PASSIVE" {
            assert!(
                json.contains(r#""frequency_hz":1000000"#) && json.contains(r#""sigma_max":1.2"#),
                "{json}"
            );
        }
        if reason == "bogus" {
            assert!(json.contains(r#""unsupported_count":3"#), "{json}");
        }
        let sim = Command::new(env!("CARGO_BIN_EXE_zams"))
            .arg("dc")
            .arg(&path)
            .args(["--probe", "v(x)"])
            .output()
            .unwrap();
        assert!(
            !sim.status.success()
                && sim.stdout.is_empty()
                && String::from_utf8_lossy(&sim.stderr).contains(reason),
            "{sim:?}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn unused_passive_preserves_unknown_operands_without_evaluation() {
    let dir = test_dir::create("unused-passive");
    let path = dir.join("input.sp");
    for operand in ["5", "{unbound}"] {
        fs::write(
            &path,
            format!("* unused passive\nV1 x 0 1\n.model film R(res=1k ibad={operand})"),
        )
        .unwrap();
        for (command, args) in [
            ("compat", &["--json"][..]),
            ("dc", &["--probe", "v(x)"][..]),
        ] {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .arg(command)
                .arg(&path)
                .args(args)
                .output()
                .unwrap();
            let warnings = String::from_utf8_lossy(&out.stderr);
            assert!(out.status.success(), "{out:?}");
            assert_eq!(
                warnings.matches("unknown r model parameter ibad").count(),
                1
            );
            assert!(warnings.contains("input.sp:3:"), "{warnings}");
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn dialect_inference_uses_syntax_with_neutral_filenames() {
    let dir = test_dir::create("dialects");
    let path = dir.join("input.sp");
    for (body, dialect, idiom) in [
        ("R1 x 0 2k", "spice", "resistor"),
        ("E1 a 0 vol='V(x)*2'", "hspice", "vol="),
        ("C1 x 0 1u Rser=2", "ltspice", "rser="),
        ("C1 x 0 1u\n+ Rser=2", "ltspice", "rser="),
    ] {
        fs::write(&path, format!("* title\nV1 x 0 1\n{body}")).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["compat", "--json"])
            .arg(&path)
            .output()
            .unwrap();
        let report = String::from_utf8(out.stdout).unwrap();
        assert!(
            out.status.success()
                && report.contains(&format!(r#""dialect":"{dialect}""#))
                && report.contains(&format!("\"{idiom}\"")),
            "{report}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn guarded_directives_and_noninitial_sweep_points_are_checked() {
    let dir = test_dir::create("compat-guards");
    let path = dir.join("bias.sp");
    for (body, reason) in [
        (".if 0\n.model ghost exotic\n.endif", "exotic"),
        (".if 0\n.badcard\n.endif", "badcard"),
        (".if 0\n.option hiddenPhysics=1\n.endif", "hiddenphysics"),
        (".step param bias list 1 0\nR1 x 0 {1k/bias}", "R1"),
    ] {
        fs::write(&path, format!("* guarded\nV1 x 0 1\n{body}\n.end")).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .arg("compat")
            .arg(&path)
            .output()
            .unwrap();
        let report = String::from_utf8(out.stdout).unwrap();
        assert!(
            !out.status.success()
                && report.contains("bias.sp:4 unsupported")
                && report.contains(reason),
            "{report}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

fn compat_report(path: &std::path::Path, src: &str, expected: i32) -> String {
    fs::write(path, src).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("compat")
        .arg(path)
        .output()
        .unwrap();
    let report = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        out.status.code(),
        Some(expected),
        "{src}\n{report}\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(report.contains("0 silent ignores"), "{report}");
    assert!(!report.contains(":1 unsupported"), "{report}");
    report
}

#[test]
fn inactive_devices_and_masters_are_checked_in_lexical_scope() {
    let dir = test_dir::create("compat-inactive");
    let report = compat_report(
        &dir.join("dead.sp"),
        "* unused\nV1 x 0 1
.if 0
A1 a b digital
X1 a 0 missing
.endif
.subckt unused a
A2 a b digital
M1 a a 0 0 ghost
D1 a 0 good
.model good d
.ends
.if 0
D2 x 0 good
.endif
.end",
        3,
    );
    for line in [4, 5, 8, 9, 14] {
        assert!(
            report.contains(&format!("dead.sp:{line} unsupported")),
            "{report}"
        );
    }
    assert!(report.contains("dead.sp:10 supported"), "{report}");
    let report = compat_report(
        &dir.join("dead.scs"),
        "simulator lang=spectre
V (x 0) vsource dc=1
if (0) {
  osc pss fund=1G
  bad (x 0) mystery
  model m fakeModel
} else {
  load (x 0) resistor r=1k
}
if (0) { bad2 (x 0) nonexistent }
subckt unused (x)
  d (x 0) ghost
ends unused",
        3,
    );
    for line in [4, 5, 6, 10, 12] {
        assert!(
            report.contains(&format!("dead.scs:{line} unsupported")),
            "{report}"
        );
    }
    assert!(report.contains("dead.scs:8 supported"), "{report}");
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn inactive_passive_models_respect_scope_and_parameter_values() {
    let dir = test_dir::create("compat-passives");
    let report = compat_report(
        &dir.join("models.sp"),
        "* passive models
V1 x 0 1
.subckt unused d g params: local_r=1k
R2 d g nosuchr L=1u W=1u
R3 d g local_r
C3 d g local L=1u W=1u
.model local c (cj=1p)
.ends
.if (0)
C2 x 0 ghostc L=1u W=1u
C4 x 0 local L=1u W=1u
R4 x 0 2k missing
R5 x 0 sheet L=1u W=1u
C5 x 0 cv
R6 x 0 {2*rv}
C6 x 0 1p
C7 x 0 missingc 1p
C8 x 0 1p missingc2
.endif
.model sheet r (rsh=10)
.param cv=1p rv=1k
.end",
        3,
    );
    for (line, name) in [
        (4, "nosuchr"),
        (10, "ghostc"),
        (11, "local"),
        (12, "missing"),
        (17, "missingc"),
        (18, "missingc2"),
    ] {
        assert!(
            report.contains(&format!("models.sp:{line} unsupported")),
            "{report}"
        );
        assert!(
            report.contains(&format!("unknown model {name}")),
            "{report}"
        );
    }
    assert!(
        report.ends_with("6 unsupported, 0 silent ignores\n"),
        "{report}"
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn compat_checks_output_operands_and_preserves_error_sites() {
    let dir = test_dir::create("compat-sites");
    let path = dir.join("sites.sp");
    for card in [
        ".probe v(nonexist)",
        ".probe mystery(nonexist)",
        ".save @nonexist[id]",
        ".save v(x,nonexist)",
        ".print ac vm(nonexist)",
        ".probe tran i(nonexist)",
        ".meas tran m find v(nonexist) at=1u",
        ".meas find v(nonexist)",
        ".measure tran delay trig v(x) val=1 rise=1 targ v(nonexist) val=1 rise=1",
        ".ic v(nonexist)=1",
        ".nodeset v(nonexist)=1",
        ".four 1k v(nonexist)",
        ".four 1k v(x) v(x,nonexist)",
        ".four 1k i(nonexist)",
        "C1 x 0 1u Rser={esr}",
    ] {
        let report = compat_report(
            &path,
            &format!("* site\n.param esr=-1\nV1 x 0 1\n{card}\n.tran 1u 2m\n.end"),
            3,
        );
        assert!(
            report.contains(&format!("sites.sp:4 unsupported {card}")),
            "{report}"
        );
        assert!(!report.contains("sites.sp:4 supported"), "{report}");
    }
    let report = compat_report(
        &path,
        "* unbound references
V1 x 0 1
.if 0
.ic v(absent)=1
.meas tran m find v(missing) at=1u
.four 1k v(absent)
.nodeset v(absent)=1
.endif
.subckt unused p
.probe v(nonexist)
.save v(p)
.ends
.end",
        3,
    );
    for line in [4, 5, 6, 7, 10] {
        assert!(
            report.contains(&format!("sites.sp:{line} unsupported")),
            "{report}"
        );
    }
    assert!(report.contains("sites.sp:11 supported"), "{report}");
    let report = compat_report(
        &path,
        "* combined
.param esr=-1
V1 x 0 1
C1 x 0 1u Rser={esr}
.probe v(nonexist)
.ic v(absent)=1
.meas tran m find v(missing) at=1u
.end",
        3,
    );
    for line in 4..=7 {
        assert!(
            report.contains(&format!("sites.sp:{line} unsupported")),
            "{report}"
        );
    }
    fs::write(
        dir.join("outputs.inc"),
        "* output\n.save v(x)\n+ v(nonexist)",
    )
    .unwrap();
    let report = compat_report(&path, "* include\nV1 x 0 1\n.include outputs.inc\n.end", 3);
    assert!(report.contains("outputs.inc:2 unsupported"), "{report}");
    compat_report(
        &path,
        "* valid
V1 x 0 1
.tran 1u 2m
.probe v(x) i(V1)
.save v(x,0)
.tran 1u 2m
.four 1k v(x,0) i(V1)
.nodeset v(x)=1
.print ac vm(x)
.meas tran m find v(x) at=1u
.end",
        0,
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1915_compat_keeps_shared_power_syntax_in_plain_spice() {
    let dir = test_dir::create("compat-spice-power");
    for body in [
        "Bias out 0 V=V(in)^3",
        ".param rser=1\nB1 out 0 V=V(in)^3",
        "Bvar out 0 V=V(in)^3",
        "B1 out 0 V=V(in)^3\n.CoNtRoL\nop\nlet flux = v(out)\nprint flux\n.ENDC",
        "B1 out 0 V=V(in)^3\n.step param rr list 1k 2k",
        "C1 out 0 Q={1n*V(out)^3}",
    ] {
        let deck = format!("* cubic\nV1 in 0 2\n.param rr=1k\n{body}\nR1 out 0 {{rr}}\n.op\n.end");
        let report = compat_report(&dir.join("power.sp"), &deck, 0);
        assert!(report.contains("Dialect spice (supported)"), "{report}");
        let report = compat_report(&dir.join("power.net"), &deck, 3);
        assert!(report.contains("Boolean XOR"), "{report}");
    }
    fs::remove_dir_all(dir).unwrap();
}

fn check_divider(path: &std::path::Path, src: &str, expected: f64) {
    compat_report(path, src, 0);
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("sim")
        .arg(path)
        .args(["--probe", "v(out)"])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    let csv = String::from_utf8(out.stdout).unwrap();
    let v = csv
        .lines()
        .last()
        .unwrap()
        .split_once(',')
        .unwrap()
        .1
        .parse::<f64>()
        .unwrap();
    assert!((v - expected).abs() < 1e-10, "{src}\n{csv}");
}

#[test]
fn issue_1466_hspice_ground_aliases_bind_inside_cells() {
    let dir = test_dir::create("hspice-ground");
    let path = dir.join("load.sp");
    for (option, name, declaration, expected) in [
        (".option post", "gnd!", ".global GND!", 0.5),
        (".option post", "GrOuNd", ".global ground", 0.5),
        (".option post", "GROUND", "", 0.5),
        (".option post", "gnd", "", 0.5),
        ("", "ground", ".global ground", 1.),
        ("", "gnd!", "", 1.),
    ] {
        let src = format!(
            "* divider
{option}
{declaration}
.param ground=1k
V1 in 0 1
R1 in out {{ground}}
X1 out load
.subckt load a
R2 a {name} 1k
.ends
.tran 1n 10n
.end"
        );
        check_divider(&path, &src, expected);
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1466_hspice_control_pairs_bind_ground_aliases() {
    let dir = test_dir::create("hspice-controls");
    let path = dir.join("controls.sp");
    for (card, expected) in [
        ("E1 out 0 POLY(2) a gnd! b ground 0 1 2", 5.),
        ("G1 0 out POLY(2) (a,GROUND) (b,GND!) 0 1m 2m", 5.),
        ("E1 out 0 VCVS a ground 2", 2.),
        ("G1 0 out VCCS b gnd! 2m", 4.),
        ("E1 out 0 vcvs GND! 2", 6.),
    ] {
        let src = format!(
            "* controlled sources
.option post
Va a 0 1
Vb b 0 2
Vc vcvs 0 3
{card}
R1 out 0 1k
.tran 1n 10n
.end"
        );
        check_divider(&path, &src, expected);
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1466_hspice_formal_ground_port_uses_callers_node() {
    let dir = test_dir::create("hspice-ports");
    let path = dir.join("ports.sp");
    for (formal, other) in [("gnd!", "ground"), ("GROUND", "GND!")] {
        let src = format!(
            "* the other alias still denotes zero, including after .ends
.option post
V1 in 0 3
X1 out in cell
.subckt cell a {formal}
R1 a {formal} 1k
R2 a {other} 1k
.ends
R3 out {formal} 1k
.tran 1n 10n
.end"
        );
        check_divider(&path, &src, 1.);
    }
    // The same deferred file is lowered once per distinct port binding.
    fs::write(dir.join("leg.inc"), "R1 a gnd! 1k\n").unwrap();
    check_divider(
        &path,
        "* shared include
.option post
V1 in 0 2
X1 out in upper
X2 out lower
.subckt upper a GND!
.include leg.inc
.ends
.subckt lower a
.include leg.inc
.ends
.tran 1n 10n
.end",
        1.,
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1466_hspice_voltage_probes_resolve_ground_aliases() {
    let dir = test_dir::create("hspice-probes");
    let path = dir.join("probes.sp");
    fs::write(&path, "* probes\n.option post\nV1 x 0 2\n.tran 1n 2n\n.end").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("sim")
        .arg(&path)
        .args(["--probe", "v(gnd!),v(x,GROUND)"])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    let csv = String::from_utf8(out.stdout).unwrap();
    assert_eq!(csv.lines().count(), 3, "{csv}");
    for row in csv.lines().skip(1) {
        let values: Vec<_> = row
            .split(',')
            .skip(1)
            .map(|s| s.parse::<f64>().unwrap())
            .collect();
        assert_eq!(values, [0., 2.]);
    }
    fs::write(
        &path,
        "* AC references
.option post
V1 out 0 AC 2
.ac lin 2 1k 2k
.meas ac db find vdb(out,gnd!) at=1k
.meas ac mag find vm(out,ground) at=2k
.end",
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("ac")
        .arg(&path)
        .args(["--probe", "v(out,gnd!)"])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&out.stderr);
    assert!(
        out.status.success() && log.contains("db = 6.0205999") && log.contains("mag = 2."),
        "{out:?}"
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1467_ltspice_dollar_g_nodes_are_global_by_name() {
    let dir = test_dir::create("ltspice-global");
    let path = dir.join("rail.sp");
    for (option, declaration, expected) in [
        (".options plotwinsize=0", "", 0.5),
        (".options plotwinsize=0", ".global $G_VCC $comment", 0.5),
        (".options plotwinsize=0", ".global vss\n+ $g_vcc", 0.5),
        ("", ".global $G_VCC", 0.5),
        ("", "", 0.),
    ] {
        let src = format!(
            "* shared supply
{option}
{declaration}
V1 $G_VCC 0 1
X1 out sub
R3 out 0 1k
.subckt sub o
R1 $g_vcc o 1k
.ends
.tran 1n 10n
.end"
        );
        check_divider(&path, &src, expected);
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1465_symbolic_pow_in_unused_library_warns_without_stopping_simulation() {
    let dir = test_dir::create("hspice-library");
    fs::write(
        dir.join("unused.inc"),
        ".subckt unused a b x=3 n=2\n.param y='pow(x,n)'\nR1 a b {y}\n.ends\n",
    )
    .unwrap();
    let path = dir.join("input.sp");
    let src =
        "* library\n.option post\n.include unused.inc\n.param k='pow(2,3)'\nV1 a 0 {k}\n.op\n.end";
    assert!(compat_report(&path, src, 3).contains("HSPICE pow"));
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg(&path)
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{out:?}");
    assert!(
        log.contains("unused.inc:2") && log.contains("HSPICE pow"),
        "{log}"
    );
    assert!(!log.contains("input.sp:4"), "{log}");
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1465_symbolic_tran_intervals_warn() {
    let dir = test_dir::create("hspice-intervals");
    let path = dir.join("intervals.sp");
    let src = "* HSPICE\n.param dt1=1n t1=10n dt2=2n t2=20n\nV1 a 0 1\n.tran dt1 t1 dt2 t2\n.end";
    assert!(compat_report(&path, src, 3).contains("multiple intervals"));
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg(&path)
        .output()
        .unwrap();
    assert!(
        out.status.success() && String::from_utf8_lossy(&out.stderr).contains("multiple intervals"),
        "{out:?}"
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1465_ambiguous_dialect_cards_are_reported_before_simulation() {
    let dir = test_dir::create("dialect-ambiguities");
    fs::write(dir.join("relative.txt"), "0 0\n+1n 1\n+1n 1\n+2n 3\n").unwrap();
    let path = dir.join("input.sp");
    for (dialect, card, reason) in [
        ("LTspice", "V2 x 0 PWL(0 0 +1n 1 +1n 1 +2n 3)", "relative"),
        ("LTspice", "V2 x 0 PWL file=relative.txt", "relative"),
        ("LTspice", "B1 b 0 V=PWR(V(a),2)", "pwr"),
        ("LTspice", "B1 b 0 V=!V(a)", "0.5"),
        ("HSPICE", ".param p='pow(2,2.7)'", "pow"),
        ("HSPICE", ".param q='pwr(-2,3)'", "pwr"),
        ("HSPICE", ".tran 1n 100n 10n 1u", "interval"),
    ] {
        let analysis = if card.starts_with(".tran") {
            ""
        } else {
            ".tran 1n 10n"
        };
        let src = format!("* {dialect}\nV1 a 0 0.3\n{card}\nR1 a 0 1k\n{analysis}\n.end");
        let report = compat_report(&path, &src, 3);
        assert!(
            report.contains(reason) && report.contains(dialect),
            "{report}"
        );
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .arg(&path)
            .output()
            .unwrap();
        let log = String::from_utf8(out.stderr).unwrap();
        assert_eq!(out.status.code(), Some(3), "{src}\n{log}");
        assert!(log.contains(reason) && log.contains(dialect), "{log}");
    }
    for (dialect, card) in [
        ("LTspice", "V2 x 0 PWL(0 0 1n +1 2n 1 4n 3)"),
        ("LTspice", "B1 b 0 V=!(V(a)>0.5)"),
        ("LTspice", "B1 b 0 V=V(a)!=0"),
        ("HSPICE", ".tran 1n 100n 0 1n"),
        ("spice", "B1 b 0 V=!V(a)+pwr(V(a),2)"),
        ("spice", "V2 x 0 PWL file=relative.txt"),
    ] {
        let src = format!("* {dialect}\nV1 a 0 0.3\n{card}\nR1 a 0 1k\n.end");
        compat_report(&path, &src, 0);
    }
    let symbolic = "* HSPICE\n.param x=-2 y=pwr(x,3)\nV1 a 0 {y}\n.op\n.end";
    assert!(compat_report(&path, symbolic, 3).contains("pwr"));
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg(&path)
        .output()
        .unwrap();
    assert!(
        out.status.success() && String::from_utf8_lossy(&out.stderr).contains("HSPICE pwr"),
        "{out:?}"
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn ltspice_behavioral_differences_are_explicit_and_dialect_specific() {
    let dir = test_dir::create("compat-laws");
    let laws = "* sources\nV1 x 0 0.25\nB1 a 0 V=V(x)^2\nB2 b 0 V=1+IF(V(x),2,3)\nB3 c 0 V=if(V(x)>0.5,2,3)\n.end";
    let report = compat_report(&dir.join("laws.net"), laws, 3);
    assert!(
        report.contains(":3 unsupported")
            && report.contains("XOR")
            && report.contains(":4 unsupported")
            && report.contains("x > 0.5")
            && report.contains(":5 supported"),
        "{report}"
    );
    compat_report(&dir.join("laws.sp"), laws, 0);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn ltspice_function_bodies_and_passive_laws_are_checked_at_their_definitions() {
    let dir = test_dir::create("compat-passive-laws");
    let laws = "* expressions
V1 x 0 0.25
.func f(x) {x^2}
.func g(x) {if(x,1,2)}
.func safe(x) {if(x>0.5,1,2)}
B1 out 0 V=f(V(x))+g(V(x))
R1 x 0 R = IF(V(x),1k,2k) m=2
C1 x 0 Q=1n*x^2
L1 x 0 flux=if(x,2m*x,1m*x)
R2 x 0 R=if(V(x)>0.5,1k,2k)
.func double(x) {x*2}
.func pick(x) {if(double(x)>0.5,1,2)}
.func nested(x) {if(x>0.5,if(x,1,2),3)}
.end";
    let report = compat_report(&dir.join("laws.net"), laws, 3);
    for line in [3, 4, 7, 8, 9, 13] {
        assert!(
            report.contains(&format!("laws.net:{line} unsupported")),
            "{report}"
        );
    }
    assert_eq!(report.matches("XOR").count(), 2, "{report}");
    assert_eq!(report.matches("x > 0.5").count(), 4, "{report}");
    assert!(
        report.ends_with("6 unsupported, 0 silent ignores\n"),
        "{report}"
    );
    // flux= would select LTspice even with a neutral extension.
    let spice = laws
        .lines()
        .filter(|line| !line.starts_with('L'))
        .collect::<Vec<_>>()
        .join("\n");
    compat_report(&dir.join("laws.sp"), &spice, 0);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn ltspice_e_source_laws_check_value_and_vol() {
    check_ltspice_laws(
        &[
            ("E1 o 0 value={V(a)^2}", "XOR"),
            ("E1 o 0 VOL = V(a)^2", "XOR"),
        ],
        "E1 o 0 value={V(a)*V(a)}",
    );
}

#[test]
fn ltspice_g_source_laws_check_value_and_cur() {
    check_ltspice_laws(
        &[
            ("G1 o 0 value={if(V(a),1,2)}", "x > 0.5"),
            ("G1 o 0 CuR = if(V(a),1,2)", "x > 0.5"),
        ],
        "G1 o 0 cur=if(V(a)>0.5,1,2)",
    );
}

#[test]
fn ltspice_parameter_laws_check_unbraced_assignments() {
    check_ltspice_laws(
        &[
            (".param p=2^3", "XOR"),
            (".params q=0.25 p=if(q,2,3)", "x > 0.5"),
        ],
        ".param p=if(2>1,2,3)",
    );
}

#[test]
fn ltspice_braced_values_are_checked_on_device_cards() {
    check_ltspice_laws(
        &[
            ("R1 o 0 {2^3}", "XOR"),
            ("V2 o 0 {2 ^ 3}", "XOR"),
            ("C1 o 0 {if(0.25,1n,2n)}", "x > 0.5"),
        ],
        "R1 o 0 {if(2>1,1k,2k)}",
    );
}

fn check_ltspice_laws(cards: &[(&str, &str)], safe: &str) {
    let dir = test_dir::create("compat-expressions");
    let deck = |card: &str| format!("* expressions\nV1 a 0 0.25\n{card}\n.end");
    for &(card, reason) in cards {
        let report = compat_report(&dir.join("laws.net"), &deck(card), 3);
        assert!(
            report.contains("laws.net:3 unsupported") && report.contains(reason),
            "{report}"
        );
        compat_report(&dir.join("laws.sp"), &deck(card), 0);
    }
    compat_report(&dir.join("laws.net"), &deck(safe), 0);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn touchstone_passivity_allows_six_digit_rounding_only() {
    let dir = test_dir::create("compat-rounding");
    let path = dir.join("network.scs");
    let deck = "simulator lang=spectre\nV (x 0) vsource dc=1\nN (x 0 y 0) nport file=\"ports.s2p\"";
    let data = dir.join("ports.s2p");
    fs::write(
        &data,
        "# Hz S RI R 50\n1e6 0.707107 0 0.707107 0 0.707107 0 -0.707107 0\n",
    )
    .unwrap();
    compat_report(&path, deck, 0);
    fs::write(&data, "# Hz S RI R 50\n1e6 0 0 1.001 0 1.001 0 0 0\n").unwrap();
    let report = compat_report(&path, deck, 3);
    assert!(
        report.contains("NPORT_NON_PASSIVE") && report.contains("1.001"),
        "{report}"
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn issue_1479_spectre_capacitor_scale_overrides_geometry_only() {
    // At 1 V and 1 Mrad/s, |I| = 1e6 C. Only drawn dimensions are scaled.
    run(
        "spectre",
        "scs",
        &[
            (
                "drawn capacitor",
                "ac",
                "i(v1)",
                "v1 (a 0) vsource mag=1
model cm capacitor cj=1e-3
c1 (a 0) cm w=10 l=10 scale=1u
a1 ac freq=159154.943091895",
                &[1e-7],
            ),
            (
                "override option scale before area and sidewall terms",
                "ac",
                "i(v1)",
                "parameters grid=1u
o options scale=2u
v1 (a 0) vsource mag=1
model cm capacitor cj=1e-3 cjsw=1n
c1 (a 0) cm w=10 l=10 scale=grid m=2
a1 ac freq=159154.943091895",
                &[2.8e-7],
            ),
            (
                "nominal capacitance",
                "ac",
                "i(v1)",
                "v1 (a 0) vsource mag=1
model cm capacitor c=1p
c1 (a 0) cm scale=2
a1 ac freq=159154.943091895",
                &[1e-6],
            ),
            (
                "instance capacitance overrides geometry",
                "ac",
                "i(v1)",
                "v1 (a 0) vsource mag=1
model cm capacitor cj=1e-3 cjsw=1n
c1 (a 0) cm c=2p w=10 l=10 scale=3 m=2
a1 ac freq=159154.943091895",
                &[4e-6],
            ),
            (
                "explicit capacitance without a model",
                "ac",
                "i(v1)",
                "parameters grid=3
v1 (a 0) vsource mag=1
c1 (a 0) capacitor c=2p scale=grid m=2
a1 ac freq=159154.943091895",
                &[4e-6],
            ),
            (
                "initial voltage with explicit capacitance",
                "sim",
                "v(a)",
                "c1 (a 0) capacitor c=1n ic=1 scale=3
r1 (a 0) resistor r=1k
t1 tran stop=1u maxstep=5n skipdc=yes",
                &[0.36787944117],
            ),
            (
                "SPICE capacitance multiplier in mixed deck",
                "ac",
                "i(v1)",
                "v1 (a 0) vsource mag=1
a1 ac freq=159154.943091895
simulator lang=spice
.model cm C cj=1e-3
C1 a 0 cm w=10 l=10 scale=1u",
                &[0.1],
            ),
        ],
    );
}

#[test]
fn issue_1479_capacitor_scale_checks_unsupported_dimensions_and_invalid_factors() {
    let dir = test_dir::create("cap-geometry");
    for (instance, reason) in [
        ("cm area=20p scale=2", "unsupported Spectre parameter area"),
        (
            "cm perim=10u scale=2",
            "unsupported Spectre parameter perim",
        ),
        ("cm c=1p scale=0", "scale"),
        ("capacitor c=1p scale=-1", "scale"),
    ] {
        let deck = format!(
            "simulator lang=spectre
model cm capacitor cj=1e-3
v1 (a 0) vsource mag=1
c1 (a 0) {instance}
a1 ac freq=1k"
        );
        let report = compat_report(&dir.join("cap.scs"), &deck, 3);
        assert!(report.contains(reason), "{report}");
    }
    fs::remove_dir_all(dir).unwrap();
}
