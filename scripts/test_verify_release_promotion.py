# SPDX-License-Identifier: Apache-2.0
"""Check the exact final version and the platform-specific promotion inventory."""
import unittest
from unittest.mock import patch

from scripts import verify_release_promotion as promotion


class PromotionVersion(unittest.TestCase):
    def test_linux_xezim_has_its_own_cold_build_and_archive(self):
        with patch.object(promotion, "git", return_value=""):
            inventory = dict(promotion.inventory("v0.78.0"))
        linux = ("linux-x86_64", "linux-aarch64")
        self.assertCountEqual([name for name in inventory if name.startswith("intermediate-cosim-xezim-")],
                              [f"intermediate-cosim-xezim-{target}" for target in linux])
        for target in linux:
            self.assertEqual(inventory[f"intermediate-cosim-xezim-{target}"], (
                f"build (cosim-xezim, {target})", f"cosim-xezim-{target}.tar.gz", {"zams-xezim", "xezim-LICENSE"}))
            self.assertEqual(inventory[f"intermediate-cosim-celox-{target}"][2], {"celox-cosim"})
        self.assertFalse(any("cosim-veryl" in name for name in inventory))

    def test_exact_versions_reach_remote_ref_checks(self):
        for version in ("0.78.0", "0.100.0", "1.2.3", "12.34.567", "0.0.0"):
            tag = "v" + version
            ref = "refs/tags/" + tag
            sha = "a" * 40
            with self.subTest(version=version), patch.object(
                    promotion.Path, "read_bytes", return_value=version.encode()), patch.object(
                    promotion, "git", side_effect=[f"{sha}\t{ref}", "", sha, sha, sha]) as git:
                promotion.check_refs(tag, sha)
                git.assert_any_call("rev-parse", "--verify", ref + "^{commit}")

    def test_mismatch_and_invalid_versions_fail_before_fetch(self):
        cases = [("1.2.3", "v1.2.4"), ("0.100.0", "v0.10.0"), ("0.78.0\n", "v0.78.0"),
                 ("0.78.0", "0.78.0"), ("v0.78.0", "vv0.78.0")]
        for version in ("", "0.78", "0.78.0.0", "0.78.0-rc.0", "0.78.0+build", "0.78.0\n",
                        "00.78.0", "0.078.0", "0.78.00", "0.x.0", "0.７８.0"):
            cases.append((version, "v" + version))
        for version, tag in cases:
            with self.subTest(version=version, tag=tag), patch.object(
                    promotion.Path, "read_bytes", return_value=version.encode()), patch.object(
                    promotion, "git") as git:
                with self.assertRaisesRegex(ValueError, "VERSION"):
                    promotion.check_refs(tag, "a" * 40)
                git.assert_not_called()


if __name__ == "__main__":
    unittest.main()
