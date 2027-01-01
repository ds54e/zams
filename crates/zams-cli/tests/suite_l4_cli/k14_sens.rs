#[allow(unused_imports)]
use crate::osdi_dir;
use std::{fs, process::Command};

fn run(command: &str, name: &str, body: &str, flags: &[&str]) -> std::process::Output {
    let file = std::env::temp_dir().join(format!("k14-{name}-{}.sp", std::process::id()));
    fs::write(&file, body).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args([command, "--netlist"])
        .arg(&file)
        .args(flags)
        .output()
        .unwrap();
    fs::remove_file(file).unwrap();
    out
}

#[test]
fn gain_and_hierarchical_resistance_on_a_stepped_dc_card() {
    let out = run("sens","step","divider\n.subckt divider p n\nRtop p out 100\nRbot out n 300\n.ends\nV1 in 0 2\nE1 buf 0 in 0 {gain}\nX1 buf 0 divider\n.step param gain list 1 2\n.sens V(buf,x1.out) DC",&["--json"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let table = crate::table(std::str::from_utf8(&out.stdout).unwrap());
    let columns: Vec<_> = table["columns"]
        .array()
        .iter()
        .map(|c| c["name"].string())
        .collect();
    assert_eq!(columns, ["gain", "parameter", "value", "derivative"]);
    let rows = table["rows"].array();
    assert!(rows.iter().any(|r| r.array()[1].string() == "x1.rtop"));
    let gains: Vec<_> = rows
        .iter()
        .filter(|r| r.array()[1].string() == "e1")
        .map(|r| r.at(3))
        .collect();
    assert_eq!(gains, [0.5, 0.5]);
}

#[test]
fn ac_control_card_uses_phase_even_at_zero_magnitude() {
    let out = run(
        "sens",
        "phase",
        "phase\nV1 p 0 DC 2 AC 0 90\nR1 p 0 4\n.control\nsens I(V1) AC LIN 2 0 1k\n.endc",
        &[],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let csv = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        csv.lines().next().unwrap(),
        "frequency_hz,parameter,value,derivative_real,derivative_imag"
    );
    let mut hz = Vec::new();
    for line in csv.lines().filter(|l| l.contains("\"v1.acmag\"")) {
        let cols: Vec<_> = line.split(',').collect();
        hz.push(cols[0].parse::<f64>().unwrap());
        assert_eq!(cols[2], "0");
        assert!(cols[3].parse::<f64>().unwrap().abs() < 1e-14);
        assert_eq!(cols[4], "-0.25");
    }
    assert_eq!(hz, [0., 1000.]);
}

#[test]
fn rejects_bad_sensitivity_cards_without_partial_output() {
    for card in [
        ".sens V(p) AC bad 1 0 1",
        ".sens V(p,q,r)",
        ".sens I(missing)",
        ".sens V(p) junk",
    ] {
        let out = run(
            "sens",
            "bad",
            &format!("bad\nV1 p 0 2\nR1 p 0 4\n{card}"),
            &[],
        );
        assert!(!out.status.success(), "{card}");
        assert!(out.stdout.is_empty());
    }
}

#[test]
fn coupled_inductors_and_behavioral_bias_against_ac_forward() {
    use zams_solve::Complex64 as Z;
    let deck = |[v, g, l1, l2, k]: [f64; 5]| {
        format!(
            "coupled windings
V1 in 0 DC {v} AC 1 25
B1 drive 0 V=v(in)*v(in)
R1 drive a 2
L1 a 0 {l1}
L2 out 0 {l2}
R2 out 0 4
G1 out 0 drive 0 {g}
K1 L1 L2 {k}
.sens V(out) AC LIN 1 1k 1k
"
        )
    };
    let nominal = [1.5, 0.02, 1e-3, 3e-3, -0.4];
    let csv = |cmd, values, flags: &[&str]| {
        let out = run(cmd, "coupled", &deck(values), flags);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    };
    let table = csv("sens", nominal, &[]);
    let forward = |p| {
        let output = csv("ac", p, &["--probe", "v(out)", "--start", "1000"]);
        let fields: Vec<_> = output.lines().nth(1).unwrap().split(',').collect();
        Z::new(fields[1].parse().unwrap(), fields[2].parse().unwrap())
    };
    for (i, name) in ["v1.dc", "g1", "l1", "l2", "k1"].iter().enumerate() {
        let fields: Vec<_> = table
            .lines()
            .map(|l| l.split(',').collect::<Vec<_>>())
            .find(|fields| fields[1].trim_matches('"') == *name)
            .unwrap();
        let derivative = Z::new(fields[3].parse().unwrap(), fields[4].parse().unwrap());
        let mut hi = nominal;
        let mut lo = nominal;
        hi[i] += nominal[i].abs() * 1e-5;
        lo[i] -= nominal[i].abs() * 1e-5;
        let fd = (forward(hi) - forward(lo)) * (1. / (hi[i] - lo[i]));
        assert!(
            (derivative - fd).abs() <= 1e-6 * fd.abs(),
            "{name}: {derivative:?} vs {fd:?}"
        );
    }
}

#[test]
fn hot_diode_derivative_is_with_respect_to_the_card_value() {
    let result = run(
        "sens",
        "hot-is",
        "hot diode\nV1 a 0 .3\nD1 a 0 1e-14 .026\n.temp 77\n.sens I(V1)",
        &[],
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let csv = String::from_utf8(result.stdout).unwrap();
    let row: Vec<_> = csv
        .lines()
        .find(|s| s.contains("d1.is"))
        .unwrap()
        .split(',')
        .collect();
    assert_eq!(row[1].parse::<f64>().unwrap(), 1e-14);
    assert!((row[2].parse::<f64>().unwrap() / -13892924.53 - 1.).abs() < 1e-7);
}

#[test]
fn nonlinear_bias_resolves_submicrovolt_curvature() {
    let result = run("sens", "curvature", "nonlinear\nV1 in 0 DC 1e-7 AC 1\nB1 out 0 V=1e-7*sin(1e7*v(in))\nR1 out 0 1k\n.sens V(out) AC LIN 1 1k 1k", &[]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let csv = String::from_utf8(result.stdout).unwrap();
    let row: Vec<_> = csv
        .lines()
        .find(|s| s.contains("v1.dc"))
        .unwrap()
        .split(',')
        .collect();
    let expected = -1e7 * 1_f64.sin();
    assert!((row[3].parse::<f64>().unwrap() / expected - 1.).abs() < 1e-6);
}

#[test]
#[ignore = "requires third_party/osdi PSP103 library and IHP TT model card"]
fn psp103_geometry_matches_independent_dc_and_ac_solves() {
    use zams_solve::Complex64 as Z;

    let root = zams_api::clean_canonicalize(&osdi_dir::osdi_dir()).unwrap();
    let library = root.join("osdi/psp103.osdi");
    let model = root.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod");
    let csv = |gate, command, [w, l]: [f64; 2], card, flags: &[&str]| {
        let deck = format!(
            "PSP103 inverter
.include \"{}\"
pre_osdi {}
.option temp=27 tnom=27 reltol=1e-9 abstol=1e-15 vntol=1e-12
.subckt stage d g
M1 d g 0 0 sg13g2_lv_nmos_psp W={w} L={l}
.ends
Mp out in rail rail sg13g2_lv_pmos_psp w=1u l=0.13u
Xamp out in stage
Vrail rail 0 1.2
Vgate in 0 DC {gate} AC 1 23
{card}",
            model.display(),
            library.display()
        );
        let out = run(command, "psp103", &deck, flags);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    };
    let nominal = [5e-7, 1.3e-7];
    let mut worst = 0.0_f64;
    for gate in [0.65, 1.2] {
        let dc = csv(gate, "sens", nominal, ".sens V(out)", &[]);
        let ac = csv(gate, "sens", nominal, ".sens V(out) AC LIN 2 1meg 10g", &[]);
        let forward = |geometry| {
            let dc = csv(gate, "dc", geometry, "", &["--probe", "v(out)"]);
            let ac = csv(
                gate,
                "ac",
                geometry,
                ".ac LIN 2 1meg 10g",
                &["--probe", "v(out)"],
            );
            let voltage = dc.lines().nth(1).unwrap().parse().unwrap();
            let mut responses = vec![Z::new(voltage, 0.)];
            for row in ac.lines().skip(1) {
                let cols: Vec<_> = row.split(',').collect();
                responses.push(Z::new(cols[1].parse().unwrap(), cols[2].parse().unwrap()));
            }
            assert_eq!(responses.len(), 3);
            responses
        };
        for (i, param) in ["\"xamp.m1.w\"", "\"xamp.m1.l\""].into_iter().enumerate() {
            let mut plus = nominal;
            let mut minus = nominal;
            plus[i] *= 1. + 3e-4;
            minus[i] *= 1. - 3e-4;
            let mut adjoint = Vec::new();
            for row in dc.lines().chain(ac.lines()) {
                let cols: Vec<_> = row.split(',').collect();
                if let Some(index) = cols.iter().position(|&field| field == param) {
                    assert_eq!(cols[index + 1].parse::<f64>().unwrap(), nominal[i]);
                    let real = cols[index + 2].parse().unwrap();
                    let imag = cols.get(index + 3).map_or(0., |s| s.parse().unwrap());
                    adjoint.push(Z::new(real, imag));
                }
            }
            assert_eq!(adjoint.len(), 3);
            for ((d, hi), lo) in adjoint.into_iter().zip(forward(plus)).zip(forward(minus)) {
                let fd = (hi - lo) * (1. / (plus[i] - minus[i]));
                let relative = (d - fd).abs() / fd.abs();
                assert!(
                    relative <= 1e-5,
                    "{param} at Vg={gate}: {d:?} vs {fd:?}, relative {relative:e}"
                );
                worst = worst.max(relative);
            }
        }
    }
    println!("PSP103 W/L maximum DC/AC relative error {worst:.3e}");
}

#[test]
#[ignore = "requires third_party/osdi PSP103 library"]
fn psp103_rejects_a_geometry_dependent_node_collapse() {
    let library =
        zams_api::clean_canonicalize(&osdi_dir::osdi_dir().join("osdi/psp103.osdi")).unwrap();
    // Rgate = max(0, RINT / (W * L) + RGO). At the nominal geometry the
    // internal gate collapses, while a narrower channel has a finite Rgate.
    for sweep in ["DC", "AC LIN 1 1meg 1meg"] {
        let deck = format!(
            "PSP103 gate resistance boundary
pre_osdi {}
.model mos PSP103VA swgeo=1 rint=1e-12 rgo=-1
M1 d g 0 0 mos w=1u l=1u
Vd d 0 0.2
Vg g 0 DC 0.8 AC 1
.sens I(Vd) {sweep}",
            library.display()
        );
        let out = run("sens", "collapse", &deck, &[]);
        assert!(!out.status.success() && out.stdout.is_empty());
        let message = String::from_utf8(out.stderr).unwrap();
        assert!(message.contains("node collapse for m1.w"), "{message}");
    }
}

#[test]
fn laplace_preserves_physical_parameter_sensitivities() {
    use zams_solve::Complex64 as Z;
    let deck = "Loaded RC
V1 in 0 DC 1 AC 1
Rseries in tap 3
Cload tap 0 1u
Ef out 0 LAPLACE tap 0 2 / 1,1u
.sens v(out) AC lin 1 100k 100k";
    let result = run("sens", "laplace", deck, &[]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let csv = String::from_utf8(result.stdout).unwrap();
    let s = Z::new(0., std::f64::consts::TAU * 1e5);
    let one = Z::new(1., 0.);
    let h = Z::new(2., 0.) / (one + s * 1e-6);
    let load = one / (one + s * 3e-6);
    let slope = h * load * load * s * (-1.);
    let params = [
        ("v1.dc", Z::default()),
        ("v1.acmag", h * load),
        ("v1.acphase", h * load * Z::new(0., 1f64.to_radians())),
        ("rseries", slope * 1e-6),
        ("cload", slope * 3.),
    ];
    assert_eq!(csv.lines().count(), params.len() + 1);
    for (name, expected) in params {
        let row = csv
            .lines()
            .find(|l| l.contains(&format!("\"{name}\"")))
            .unwrap();
        let cols: Vec<_> = row.split(',').collect();
        let actual = Z::new(cols[3].parse().unwrap(), cols[4].parse().unwrap());
        assert!(
            (actual - expected).abs() <= 1e-12 * expected.abs().max(1.),
            "{row}"
        );
    }
}
