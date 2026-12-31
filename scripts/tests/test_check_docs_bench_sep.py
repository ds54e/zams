"""Regression cases for the v0.77.0 benchmark boundary in check_docs.sh."""

from pathlib import Path
import unittest

from scripts.check_docs_bench_sep import check_links, check_release, parse_version


ROOT = Path(__file__).resolve().parents[2]
POINTER = "Benchmarks: public cross-simulator benchmarks live in oss-spice-bench; see docs/benchmarks.md."
NOTE = f"# Zams v0.77.0\n\n{POINTER}\n"
CHANGELOG = "## v0.77.0 (2026-12-31)\n\n"
REPO = "https://github.com/ds54e/oss-spice-bench"


def check(note=NOTE, changelog=CHANGELOG, version="0.77.0"):
    check_release(parse_version(version), f".github/release-notes/v{version}.md", note, changelog)


class VersionTests(unittest.TestCase):
    def test_numeric_boundary_and_pointer_gate(self):
        for version, expected, gated in (
            ("0.76.0", (0, 76, 0), False),
            ("0.76.9", (0, 76, 9), False),
            ("0.77.0", (0, 77, 0), True),
            ("0.77.0-rc1", (0, 77, 0), True),
            ("0.77.0-rc.1+build.02", (0, 77, 0), True),
            ("0.100.0", (0, 100, 0), True),
            ("1.0.0", (1, 0, 0), True),
        ):
            with self.subTest(version=version):
                self.assertEqual(parse_version(version), expected)
                if gated:
                    with self.assertRaisesRegex(ValueError, "exactly one"):
                        check(note="", version=version)
                else:
                    check(note="", version=version)

    def test_malformed_version_fails_closed(self):
        for version in ("", "v0.77.0", "0.77", "0.77.x", "0.77.0.1", "0.077.0", "0.77.0\n",
                        "0.77.0rc1", "0.77.0-", "0.77.0-rc..1", "0.77.0-01", "0.76.0+"):
            with self.subTest(version=version), self.assertRaisesRegex(ValueError, "invalid semantic version"):
                check(version=version)


class ReleaseTests(unittest.TestCase):
    def test_legacy_note(self):
        note = (ROOT / ".github/release-notes/v0.76.0.md").read_text(encoding="utf-8")
        self.assertIn("## Benchmarks (v0.67.0", note)
        check(note, version="0.76.0")

    def test_exact_pointer_once_in_note_only(self):
        check()
        for note in ("", POINTER + "\n" + POINTER, "- " + POINTER, POINTER + " ", POINTER[:-1],
                     POINTER.replace("public ", "public\n"), NOTE + "> " + POINTER):
            with self.subTest(note=note), self.assertRaisesRegex(ValueError, "exactly one"):
                check(note, CHANGELOG + POINTER)

    def test_circuit_details_and_correctness_metrics(self):
        text = (
            "Memory layout for an 11×11 matrix, 2×2 tiles and 2 x 2 blocks.\n"
            "Agreement with ngspice at 0 ULP, 1T==4T==8T. Error below 0.25%.\n"
            "Conductance `0.0 S`, supply 1.8 V and a `1 ms` hold canary.\n"
            "The hold canary runs for 1 ms. The F2 threshold is defined externally.\n"
            "The pulse lasts 350 ns. Each output record contains 32 bytes.\n"
            "simulation time 350 ns. The ngspice-compatible fast path is enabled.\n"
            "The memory layout changed. Coverage reached 90%.\n"
        )
        check(NOTE + text, CHANGELOG + text)

    def test_only_new_changelog_sections_are_scanned(self):
        history = ("## v0.76.9 (2026-12-31)\n9.75× faster than ngspice\n"
                   "## [0.75.0] - 2026-12-31\n20% faster and 295.9 MiB RSS\n"
                   "## 0.67.0 (2026-12-30)\n1510 ms and met F2 threshold\n")
        check(changelog=CHANGELOG + "No solver changes.\n" + history)
        for heading in ("[0.77.0] - 2026-12-31", "v0.77.0 (2026-12-31)", "0.77.0 (2026-12-31)",
                        "v0.77.0-rc1 (2026-12-31)", "[0.100.0]", "v1.0.0"):
            log = f"## v1.1.0 (2026-12-31)\nClean.\n## {heading}\n### Solver\n20% faster\n{history}"
            with self.subTest(heading=heading), self.assertRaisesRegex(ValueError, "CHANGELOG.md"):
                check(changelog=log, version="1.1.0")

    def assert_rejected_in_both(self, claim):
        with self.subTest(note=claim), self.assertRaisesRegex(ValueError, "release-notes/v0.77.0.md"):
            check(NOTE + claim)
        with self.subTest(changelog=claim), self.assertRaisesRegex(ValueError, "CHANGELOG.md v0.77.0"):
            check(changelog=CHANGELOG + claim)

    def test_legacy_boilerplate(self):
        for claim in ("## Benchmarks (v0.67.0 AWS EC2 `c8a.2xlarge`)", "No v0.77.0 benchmark was run",
                      "No v0.76.0 benchmark was run for this table."):
            self.assert_rejected_in_both(claim)

    def test_competitors_and_implied_results(self):
        for claim in ("faster than ngspice", "slower than Xyce", "outperforms LTspice",
                      "2x vs ngspice-47", "less peak memory than Spectre", "twice as fast as ngspice",
                      "met F2 threshold", "cleared F2 gate", "passed the F2 gate", "F2 threshold was met",
                      "F2 gate: PASS", "meets F2", "F2: PASS"):
            self.assert_rejected_in_both(claim)

    def test_performance_ratios_and_percentages(self):
        for claim in ("9.75× faster", "20% faster", "2x slower", "speedup of 3×", "memory fell by 15%",
                      "RSS declined 25 percent", "wall time dropped 30%", "**9.75×**\nfaster",
                      "wall-clock ratio 4:1", "2.5X throughput", "2× as fast as v0.76.0", "20% quicker",
                      "solve time fell 20%", "CPU time fell 20%", "solver time fell 20%",
                      "simulation time fell 20%", "execution time ratio 2:1"):
            self.assert_rejected_in_both(claim)

    def test_absolute_measurements(self):
        for claim in ("1510 ms", "295.9 MiB", "40.39 s", "1510ms", "elapsed 3 seconds", "RSS: 0.5 GiB",
                      "wall time for the hold canary was 1 ms", "1 ms hold took 1510 ms",
                      "The hold canary took 1510 ms", "elapsed 250 µs", "RSS was 120000 bytes",
                      "RSS 295.9 megabytes", "1 mebibyte", "wall time 1m23s"):
            self.assert_rejected_in_both(claim)


class LinkTests(unittest.TestCase):
    def test_scope_and_archive_anchor(self):
        guide = (ROOT / "docs/benchmarks.md").read_text(encoding="utf-8")
        self.assertTrue(guide.startswith("# Benchmark evidence\n\n## Scope\n"))
        scope, archive = guide.split("\n## v0.67.0 SKY130 11-bit SAR ADC\n")
        self.assertIn(f"[`oss-spice-bench`]({REPO})", scope)
        self.assertEqual(archive.splitlines()[0],
                         "> Historical AWS archive — describes v0.67.0 only, not current performance.")

    def test_repository_root(self):
        check_links("docs/benchmarks.md", f"[`oss-spice-bench`]({REPO})")
        check_links("README.md", "https://github.com/ds54e/zams/releases/tag/v0.76.0")

    def test_offline_lint_is_version_independent(self):
        for suffix in ("/tree/main", "/blob/main/README.md", "/releases", "/releases/tag/v0.1",
                       "/RELEASES/latest", "/%74ree/main"):
            link = f"[evidence]({REPO}{suffix})"
            with self.subTest(suffix=suffix), self.assertRaisesRegex(ValueError, "repository root"):
                check_links("docs/benchmarks.md", link)
            for version in ("0.76.0", "0.77.0"):
                with self.subTest(version=version, suffix=suffix), self.assertRaisesRegex(ValueError, "repository root"):
                    check(NOTE + link, version=version)


if __name__ == "__main__":
    unittest.main()
