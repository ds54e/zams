use super::*;

#[test]
fn all_workloads_pass_the_selected_lu_mode_once_to_zams_only() {
    let f = fixture();
    f.write("deck.sp", "core\n.tran 1p 8p\n.end\n");
    f.write("core-1.csv", "time_s,v(out)\n0,0\n4e-12,1\n8e-12,0\n");
    f.program(
        "sim",
        r#"
[ "$1" = sim ]
shift
mode=omitted
while [ "$#" -gt 0 ]; do
  case "$1" in
    --netlist) read -r name < "$2" ;;
    --raw-out) output=$2 ;;
    --sparse-lu-mode) [ "$mode" = omitted ]; mode=$2 ;;
    --probe|--preset|--threads|--wave-grid) ;;
    *) exit 99 ;;
  esac
  shift 2
done
[ "$mode" = "$expected" ]
cat "$name-1.csv" > "$output"
"#,
    );
    f.program(
        "ng",
        r#"
[ "$#" = 5 ]
[ "$1 $2 $3" = "-n -b -r" ]
read -r name < "$5"
cat "${0%/*}/$name-1.csv" > "$4"
echo 'Using KLU as Direct Linear Solver'
"#,
    );
    let run = || {
        let mut cmd = f.cli();
        cmd.args(["--suite", "all", "--netlist", "deck.sp", "--runs", "1"])
            .args(["--zams", "./sim", "--presets", "cx,ax,mx", "--threads", "1"])
            .args(["--ngspice", "./ng", "--ngspice-modes", "klu"])
            .args(["--reference", "ngspice-klu-1t", "--max-ps", "0"]);
        cmd
    };
    let (mut previous, _) = success(run().env("expected", "omitted"));
    for mode in ["cross-stage", "stale-lu-gmres", "full"] {
        f.write("previous.json", previous);
        let (json, md) = success(run().env("expected", mode).args([
            "--zams-sparse-lu-mode",
            mode,
            "--baseline-json",
            "previous.json",
        ]));
        assert!(json.contains(&format!(r#""zams_sparse_lu_mode":"{mode}""#)));
        assert!(md
            .split("## ")
            .next()
            .unwrap()
            .contains(&format!("`{mode}`")));
        assert_eq!(json.matches(r#""accuracy_gate":"PASS""#).count(), 36);
        assert_eq!(json.matches(r#""speedup_pct":"#).count(), 36);
        assert_eq!(json.matches(r#""paired_speedup":{"#).count(), 27);
        previous = json;
    }
}
