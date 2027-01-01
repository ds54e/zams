"""Exercise the release gate's scheduling and executable checks without a live PDK."""
import os
from pathlib import Path
import shutil
import signal
import subprocess
import tempfile
import time
import unittest


ROOT = Path(__file__).resolve().parents[2]

# Both jobs must reach the rendezvous before either can finish. Record the
# actual environment inherited by Cargo, including calls from zams-bench.sh.
CARGO = r'''#!/usr/bin/env bash
set -eu
echo "$CARGO_TARGET_DIR|$*" >> calls
if [[ ${ZAMS_PARALLEL_T3:-0} == 1 ]]; then
  [[ ${RUSTC_WRAPPER-unset} == "" ]] || exit 96
  [[ ! -v ZAMS_BIN ]] || exit 97
fi
if [[ $1 == metadata ]]; then
  printf '{"workspace_members":["cli"],"packages":[{"id":"cli","name":"zams-cli","version":"%s"}],"target_directory":"%s"}\n' "$VERSION" "$CARGO_TARGET_DIR"
  exit
fi
if [[ ${ZAMS_PARALLEL_T3:-0} == 1 ]]; then
  [[ $CARGO_INCREMENTAL == 0 && $CARGO_BUILD_BUILD_DIR == "$CARGO_TARGET_DIR" ]] || exit 98
fi
if [[ $* == "build --offline --locked --workspace --release" || $1 == clippy ]]; then
  if [[ -n ${HOLD:-} ]]; then
    trap 'touch "$1.$HOLD.stopped"; exit 143' TERM
    touch "$1.$HOLD.ready"
    sleep 10
    exit 95
  fi
  if [[ ${ZAMS_PARALLEL_T3:-0} == 1 ]]; then
    touch "$1"
    for ((i = 0; i < 200; i++)); do
      if [[ -f build && -f clippy ]]; then break; fi
      sleep 0.02
    done
    [[ -f build && -f clippy ]] || exit 99
  fi
  if [[ $1 == clippy ]]; then exit "${DEV_RC:-0}"; fi
  mkdir -p "$CARGO_TARGET_DIR/release"
  printf '#!/bin/sh\necho "zams %s"\n' "$VERSION" > "$CARGO_TARGET_DIR/release/zams"
  chmod +x "$CARGO_TARGET_DIR/release/zams"
  exit "${REL_RC:-0}"
fi
if [[ $1 == run && -n ${TAMPER:-} ]]; then
  echo '# changed' >> "$CARGO_TARGET_DIR/release/zams"
fi
if [[ $1 == test && " $* " == *" --release "* ]]; then
  if [[ -n ${REPLACE_EARLY:-} ]]; then
    echo '# changed' >> "$CARGO_TARGET_DIR/release/zams"
  fi
  exit "${LIVE_RC:-0}"
fi
'''


class ReleaseGate(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        scripts = self.root / "scripts"
        scripts.mkdir()
        for name in ("check_release.sh", "zams-bench.sh"):
            shutil.copy2(ROOT / "scripts" / name, scripts)
        for name, body in {
            "cargo": CARGO,
            "setup_osdi_toolchain.sh": "#!/bin/sh\nexit 0\n",
            "check_docs.sh": '#!/bin/sh\necho "$CARGO_TARGET_DIR|docs ${ZAMS_BIN-unset}" >> calls\n',
        }.items():
            (scripts / name).write_text(body)
            (scripts / name).chmod(0o755)
        for name in ("decks/ihp_sg13g2_lv_flat.mod", "oracle/decks/psp103_inv_tran_0p5ps.sp",
                     "oracle/models/ihp_sg13g2_lv_flat_tt.mod"):
            path = self.root / "third_party/osdi" / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("fixture")
        self.target = self.root / "slot a"
        self.calls = self.root / "calls"

    def gate_args(self, **overrides):
        env = {"PATH": f"{self.root}/scripts:{os.environ['PATH']}", "TMPDIR": str(self.root),
               "VERSION": (ROOT / "VERSION").read_text().strip(),
               "CARGO_TARGET_DIR": self.target.name, "CARGO_BUILD_BUILD_DIR": "shared",
               "CARGO_INCREMENTAL": "0", "ZAMS_PARALLEL_T3": "1", **overrides}
        return dict(args=["bash", "scripts/check_release.sh"], cwd=self.root, text=True,
                    env={k: v for k, v in env.items() if v is not None})

    def gate(self, rc=0, **overrides):
        result = subprocess.run(**self.gate_args(**overrides), timeout=20, capture_output=True)
        self.assertEqual(result.returncode, rc, result.stdout + result.stderr)
        return result.stdout + result.stderr

    def test_overlap_and_release_verification(self):
        output = self.gate(ZAMS_BIN="/stale")
        rel = self.target / "target-t3-rel"
        dev = self.target / "target-t3-dev"
        calls = self.calls.read_text().splitlines()[1:]  # skip metadata
        docs = [line for line in calls if "|docs " in line]
        self.assertEqual(docs, [f"{dev}|docs ", f"{rel}|docs {rel}/release/zams"])
        self.assertIn(f"{dev}|test --offline --locked -p zams-solve --features legacy-islands", calls)
        self.assertIn("--verify", calls[-1])
        for line in calls:
            target, args = line.split("|")
            self.assertEqual(target, str(rel if "--release" in args or line == docs[1] else dev))
        self.assertIn("SHA-256 verified", output)

    def test_barrier_reports_both_outcomes_and_blocks_verification(self):
        for rel, dev in [(21, 0), (0, 22), (21, 22)]:
            with self.subTest(rel=rel, dev=dev):
                output = self.gate(rc=rel or dev, REL_RC=str(rel), DEV_RC=str(dev))
                self.assertIn(f"release={rel} dev={dev}", output)
                self.assertNotIn("release/zams", self.calls.read_text())
                self.assertNotIn("test --offline --locked --release", self.calls.read_text())
                self.assertNotIn("--verify", self.calls.read_text())

    def test_guardrails_and_binary_replacement(self):
        for override in ({"CARGO_INCREMENTAL": "1"}, {"CARGO_INCREMENTAL": None},
                         {"RUSTC_WRAPPER": "wrap"}):
            self.gate(rc=2, **override)
            self.assertFalse(self.calls.exists())
        self.assertIn("SHA-256 verified", self.gate(RUSTC_WRAPPER=""))
        self.assertIn("SHA-256 changed", self.gate(rc=1, TAMPER="1"))

    def test_post_barrier_stops_on_first_failure_or_change(self):
        self.gate(rc=23, LIVE_RC="23")
        for rc in ("0", "23"):
            output = self.gate(rc=1, REPLACE_EARLY="1", LIVE_RC=rc)
            self.assertIn("SHA-256 changed", output)
            self.assertNotIn("release gate passed", output)
        calls = self.calls.read_text()
        self.assertIn("--test workflow", calls)
        self.assertNotIn("--test suite_l6_pdk", calls)
        self.assertNotIn("--verify", calls)

    def test_empty_digest_cannot_pass_by_matching_itself(self):
        checksum = self.root / "scripts/sha256sum"
        checksum.write_text("#!/bin/sh\nexit 0\n")
        checksum.chmod(0o755)
        self.assertIn("Invalid SHA-256", self.gate(rc=1))
        checksum.write_text("#!/bin/sh\nprintf '%064d  -\\n' 0\nexit 1\n")
        self.gate(rc=1)
        self.assertNotIn("--test workflow", self.calls.read_text())

    def test_interrupt_stops_both_cargo_jobs(self):
        for sig in (signal.SIGINT, signal.SIGTERM):
            with self.subTest(signal=sig):
                jobs = [f"{cmd}.{sig.name}" for cmd in ("build", "clippy")]
                with subprocess.Popen(**self.gate_args(HOLD=sig.name), stdout=subprocess.PIPE,
                                      stderr=subprocess.PIPE) as gate:
                    deadline = time.monotonic() + 5
                    while not all((self.root / f"{job}.ready").exists() for job in jobs):
                        self.assertIsNone(gate.poll())
                        self.assertLess(time.monotonic(), deadline)
                        time.sleep(0.01)
                    gate.send_signal(sig)  # Only the gate receives the interrupt directly.
                    stdout, stderr = gate.communicate(timeout=5)
                    self.assertEqual(gate.returncode, 128 + sig, stdout + stderr)
                for job in jobs:
                    self.assertTrue((self.root / f"{job}.stopped").exists(), job)
                self.assertNotIn("--verify", self.calls.read_text())

    def test_disallow_aliased_targets(self):
        self.target.mkdir()
        (self.target / "target-t3-dev").symlink_to("target-t3-rel")
        self.assertIn("distinct target directories", self.gate(rc=1))
        self.assertEqual(len(self.calls.read_text().splitlines()), 1)

    def test_disallow_redirected_binary(self):
        release = self.target / "target-t3-rel/release"
        release.mkdir(parents=True)
        (release / "zams").symlink_to(self.root / "other")
        self.assertIn("redirected release executable", self.gate(rc=1))
        self.assertNotIn("--verify", self.calls.read_text())

    def test_sequential_preserves_target_and_docs_override(self):
        self.gate(ZAMS_PARALLEL_T3=None, ZAMS_BIN="caller", CARGO_INCREMENTAL="1")
        calls = self.calls.read_text().splitlines()
        self.assertTrue(all(line.startswith(f"{self.target}|") for line in calls))
        self.assertEqual([line for line in calls if "|docs " in line], [f"{self.target}|docs caller"])
        self.assertIn("--verify", calls[-1])
