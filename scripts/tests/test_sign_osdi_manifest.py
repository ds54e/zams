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
        self.script = SCRIPT
        self.signature = self.root / "SHA256SUMS.asc"

    def sign(self, required, key="", success=True, **release):
        env = dict(os.environ, RELEASE_SIGNED=required, OSDI_GPG_PRIVATE_KEY=key,
                   OSDI_GPG_PASSPHRASE="")
        for name in list(env):
            if name.startswith("RELEASE_GPG_"):
                del env[name]
        env.update(release)
        result = subprocess.run([self.script], cwd=self.root, env=env, capture_output=True, text=True)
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
        key = gpg("--armor", "--export-secret-keys").stdout
        self.sign("true", key, success=False)
        self.assertFalse(self.signature.exists())
        self.script = self.root / SCRIPT.name
        shutil.copy(SCRIPT, self.script)
        pin = next(line.split(":")[9] for line in gpg("--with-colons", "--list-keys").stdout.splitlines()
                   if line.startswith("fpr:"))
        release = dict(RELEASE_GPG_PRIVATE_KEY=key, RELEASE_GPG_FINGERPRINT=pin)
        gpg("--pinentry-mode", "loopback", "--passphrase", "", "--quick-generate-key",
            "Wrong key <wrong@example.invalid>", "ed25519", "sign", "1d")
        wrong = gpg("--armor", "--export", "wrong@example.invalid").stdout
        self.sign("true", success=False, RELEASE_GPG_PUBLIC_KEY=wrong, **release)
        self.assertFalse(self.signature.exists())
        public = self.root / "release.asc"
        public.write_text(gpg("--armor", "--export", pin).stdout)
        self.sign("true", RELEASE_GPG_PUBLIC_KEY=str(public), **release)
        gpg("--verify", self.signature, self.manifest)
        self.signature.unlink()
        (self.root / "osdi-release.fingerprint").write_text(pin)
        gpg("--output", self.root / "osdi-release.gpg", "--export")
        (self.root / "osdi-release.gpg.hex").write_text(
            (self.root / "osdi-release.gpg").read_bytes().hex())
        self.sign("true", key)
        gpg("--verify", self.signature, self.manifest)
        self.manifest.write_text("modified\n")
        self.assertNotEqual(gpg("--verify", self.signature, self.manifest, check=False).returncode, 0)
