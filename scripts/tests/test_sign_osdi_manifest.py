# SPDX-License-Identifier: Apache-2.0
"""Exercise optional and mandatory OSDI release signing with a disposable key."""

import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "sign_osdi_manifest.sh"


class SigningTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.manifest = self.root / "SHA256SUMS"
        self.manifest.write_text("test manifest\n")
        self.signature = self.root / "SHA256SUMS.asc"

    def sign(self, required, key="", success=True):
        env = dict(os.environ, RELEASE_SIGNED=required, OSDI_GPG_PRIVATE_KEY=key,
                   OSDI_GPG_PASSPHRASE="")
        result = subprocess.run([SCRIPT], cwd=self.root, env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode == 0, success, result.stderr)

    def test_missing_and_invalid_key(self):
        self.sign("false")
        self.sign("true", success=False)
        self.sign("false", key="invalid key", success=False)
        self.assertFalse(self.signature.exists())

    @unittest.skipUnless(shutil.which("gpg"), "requires GPG")
    def test_detached_signature(self):
        def gpg(*args, check=True):
            return subprocess.run(["gpg", "--homedir", self.root, "--batch", *args],
                                  check=check, capture_output=True, text=True)

        gpg("--pinentry-mode", "loopback", "--passphrase", "", "--quick-generate-key",
            "OSDI test <osdi@example.invalid>", "ed25519", "sign", "1d")
        self.sign("true", gpg("--armor", "--export-secret-keys").stdout)
        gpg("--verify", self.signature, self.manifest)
        self.manifest.write_text("modified\n")
        self.assertNotEqual(gpg("--verify", self.signature, self.manifest, check=False).returncode, 0)
