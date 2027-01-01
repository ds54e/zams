# SPDX-License-Identifier: Apache-2.0
"""Replay contracts, private evidence, simulator controls and public Git firewall."""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
import math
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

from scripts.dev import replay_manifest as inputs
from scripts.dev import replay_scoreboard as board
from scripts.dev import verify_replay
from scripts.tests.test_charter_gates import GateTest, SCRIPTS


WARM = Path(os.environ.get("ZAMS_BIN", Path.home() / "zams-work/slot-targets/slot-a/debug/zams"))
NGSPICE = shutil.which("ngspice")
TOP = "* voltage divider\nV1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n"
ATTEST = dict(auditor="external-reviewer", off_host_custody=True)


def write(path, obj):
    path.write_text(json.dumps(obj), encoding="utf-8")


def precheck(binary, deck):
    return dict(id=deck.spec["id"], exit_code=0, raw_sha256="a"*64, stderr_sha256="b"*64)


def op_output(binary, deck, threads, timing):
    raw = (b"Flags: real\nNo. Variables: 1\nNo. Points: 1\nVariables:\n"
           b"0 v(out) voltage\nBinary:\n" + struct.pack("<d", 0.5))
    doc = dict(schema="zams.result/2", command="op", status="COMPLETED", exit_code=0,
               provenance=dict(threads=threads), summary={}, checks=[], runs=[dict(analysis="op")],
               total_rows=1, truncated=False,
               artifacts=[dict(format="raw", complete=True, bytes=len(raw), sha256=inputs.sha256(raw))])
    return dict(exit_code=0, stdout=json.dumps(doc), stderr=""), raw


class Corpus(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name).resolve()
        self.root = self.directory / "corpus"
        self.root.mkdir()
        self.top = self.root / "top.sp"
        self.top.write_text(TOP)
        (self.root / "LICENSE").write_text("SPDX-License-Identifier: MIT")
        self.record = dict(id="d1", org="privatecorp", repo="privaterepo", fork_root="project",
                           prior_zams_exposure=False, path="top.sp", spdx="MIT",
                           extraction_class="schematic_only", command="op")
        self.data = dict(schema="replay.manifest/1", corpus_class=inputs.DEV, decks=[self.record])
        self.draft = self.directory / "draft.json"
        self.frozen = self.directory / "manifest.frozen.json"
        self.out = self.directory / "score.json"
        self.blocked = self.directory / "quarantine.json"
        self.freeze_args = ["--freeze", self.draft, "--corpus-root", self.root, "--out", self.frozen]
        self.replay_args = ["--manifest", self.frozen, "--corpus-root", self.root,
                            "--zams", sys.executable, "--out", self.out]
        self.verify_args = ["--manifest", self.frozen, "--corpus-root", self.root,
                            "--scoreboard", self.out]

    def cli(self, args, expected, main=board.main):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            code = main(list(map(str, args)))
        self.assertEqual(code, expected, (out.getvalue(), err.getvalue()))
        self.assertNotIn("Traceback", err.getvalue())
        return out.getvalue() + err.getvalue()

    def freeze(self, expected=0, **changes):
        write(self.draft, dict(self.data, **changes))
        with mock.patch.object(inputs, "precheck", side_effect=precheck) as runner:
            message = self.cli([*self.freeze_args, "--ngspice", sys.executable], expected)
        if expected == 2:
            runner.assert_not_called()
            self.assertFalse(self.frozen.exists())
        return message

    def replay(self, expected=0, simulate=op_output):
        with mock.patch.object(board, "simulate", side_effect=simulate):
            self.cli(self.replay_args, expected)
        return inputs.read_json(self.out)

    def verify(self, expected=0, extra=()):
        msg = self.cli([*self.verify_args, *extra], expected, verify_replay.main)
        if expected != 2:
            return json.loads(msg)

    def test_usage_and_top_level_exception(self):
        for args in (["--out", self.out], [*self.replay_args, "--self-test"],
                     [*self.freeze_args, "--zams", sys.executable], ["--self-test", "--out", self.out],
                     ["--ab-ba", "--out", self.out], [*self.replay_args, "--pairs", "5"]):
            self.cli(args, 2)
        with mock.patch.object(board, "run", side_effect=RuntimeError("privatecorp")):
            self.assertNotIn("privatecorp", self.cli([], 2))
        with mock.patch.object(verify_replay, "verify", side_effect=RuntimeError()):
            self.verify(2)
        with self.assertRaises(inputs.ContractError):
            board.summary([])

    def test_docs_and_output_aliases(self):
        docs = inputs.ROOT / "docs" / "forbidden.json"
        self.cli(["--self-test", "--zams", sys.executable, "--out", docs], 2)
        self.assertFalse(docs.exists())
        self.freeze()
        for path in (docs, self.frozen, self.top, self.root / "LICENSE", sys.executable):
            self.cli([*self.replay_args[:-1], path], 2)
        self.assertEqual(self.top.read_text(), TOP)

    def test_publish_cleans_temporary_file_on_failure(self):
        inputs.publish(self.out, {"old": True})
        before = set(self.directory.iterdir())
        with mock.patch.object(os, "replace", side_effect=OSError), self.assertRaises(OSError):
            inputs.publish(self.out, {"new": True})
        self.assertEqual(set(self.directory.iterdir()), before)
        self.assertEqual(inputs.read_json(self.out), {"old": True})
        inputs.publish(self.out, {"new": True})
        self.assertEqual(set(self.directory.iterdir()), before)
        self.assertEqual(inputs.read_json(self.out), {"new": True})

    def test_unique_keys_and_unfrozen_input(self):
        for obj in (dict(self.data, frozen=False), dict(self.data, frozen=True), self.data):
            write(self.frozen, obj)
            self.cli(self.replay_args, 2)
        self.frozen.unlink()
        self.draft.write_text(json.dumps(self.data).replace('"d1"', '"d1", "id": "d2"'))
        self.cli([*self.freeze_args, "--ngspice", sys.executable], 2)
        for changes in (dict(eligible_for_rev3_claim=False), dict(corpus_class="synthetic_selftest"),
                        dict(corpus_class=inputs.BLIND), dict(frozen=True), dict(decks=[]),
                        dict(decks=[dict(self.record, eligible_for_rev3_claim=True)]),
                        dict(decks=[dict(self.record, id="synthetic_selftest")]),
                        dict(decks=[dict(self.record, extra=True)])):
            self.freeze(2, **changes)

    def test_prior_exposure_and_blind_custody(self):
        self.record["prior_zams_exposure"] = True
        self.freeze(2, corpus_class="open_pdk_heldout")
        self.freeze(2, corpus_class=inputs.BLIND, auditor_attestation=ATTEST)
        self.record["prior_zams_exposure"] = False
        self.freeze(2, corpus_class=inputs.BLIND, auditor_attestation=dict(ATTEST, off_host_custody=False))
        self.freeze(corpus_class=inputs.BLIND, auditor_attestation=ATTEST)
        score = self.replay()
        self.assertIs(score["eligible_for_rev3_claim"], False)
        self.assertIs(self.verify()["eligible_for_rev3_claim"], False)
        path = self.directory / "custody.json"
        extra = ["--attestation", path]
        write(path, ATTEST)
        self.verify(2, extra)
        write(path, dict(ATTEST, manifest_sha256=score["manifest_sha256"],
                         scoreboard_sha256=inputs.file_sha256(self.out)))
        zams, ngspice = ["--zams", sys.executable], ["--ngspice", sys.executable]
        for supplied in ([], zams, ngspice):
            report = self.verify(extra=extra + supplied)
            self.assertIs(report["eligible_for_rev3_claim"], False)
            self.assertEqual("unverified Zams binary" in report["ineligible_reasons"],
                             "--zams" not in supplied)
            self.assertEqual("unverified ngspice binary" in report["ineligible_reasons"],
                             "--ngspice" not in supplied)
        self.verify(2, extra + zams + ["--ngspice", self.top])
        self.verify(2, extra + ngspice + ["--zams", self.top])
        self.assertIs(self.verify(extra=extra + zams + ngspice)["eligible_for_rev3_claim"], True)

    def test_immutable_receipt_and_salt(self):
        self.freeze()
        receipt = inputs.read_json(self.frozen)
        self.assertIs(receipt["frozen"], True)
        self.assertEqual(len(receipt["precheck_log"]), 1)
        for key in inputs.RECEIPT - {"precheck_log"}:
            self.assertRegex(receipt[key], inputs.SHA)
        self.assertEqual(self.frozen.stat().st_mode & 0o222, 0)
        self.cli([*self.freeze_args, "--ngspice", sys.executable], 2)
        second = self.directory / "second.json"
        with mock.patch.object(inputs, "precheck", side_effect=precheck):
            self.cli([*self.freeze_args[:-1], second, "--ngspice", sys.executable], 0)
        self.assertNotEqual(inputs.read_json(second)["heldout_commitment_sha256"],
                            receipt["heldout_commitment_sha256"])
        second = self.directory / "tampered.json"
        for key in inputs.RECEIPT | {"frozen", "eligible_for_rev3_claim", "unknown"}:
            with self.subTest(key=key):
                write(second, dict(receipt, **{key: [] if key == "precheck_log" else False}))
                self.cli(["--manifest", second, *self.replay_args[2:]], 2)
        changed = dict(receipt, decks=[dict(receipt["decks"][0], extraction_class="real_rc_pex")])
        write(second, changed)
        self.cli(["--manifest", second, *self.replay_args[2:]], 2)

    def test_quarantine_is_fail_closed_and_never_echoes_names(self):
        self.record["id"] = self.record["repo"]
        self.freeze()
        norm = inputs.read_json(self.frozen)["decks"][0]["norm_sha256"]
        args = [*self.replay_args, "--quarantine", self.blocked]
        for selector in ([], {}, [None], [dict(org="")], [dict(norm_sha256="abc")], [dict(typo="x")],
                         [dict(org="PRIVATEcorp")], [dict(repo="privaterepo")],
                         [dict(repo="privatecorp/privaterepo")], [dict(norm_sha256=norm)]):
            write(self.blocked, selector)
            msg = self.cli(args, 2)
            for name in ("privatecorp", "privaterepo", norm):
                self.assertNotIn(name, msg.lower())
            self.assertFalse(self.out.exists())
        self.blocked.write_text('{"privatecorp"')
        self.assertNotIn("privatecorp", self.cli(args, 2))
        write(self.blocked, [dict(org="unrelated")])
        with mock.patch.object(board, "simulate", side_effect=op_output):
            self.cli(args, 0)

    def test_quarantine_matches_renamed_fork_without_disclosure(self):
        args = [*self.freeze_args, "--ngspice", sys.executable, "--quarantine", self.blocked]
        for fork, selector in (("upstream", dict(repo="UPSTREAM")),
                               ("upstream", dict(org="Upstream")),
                               ("upstream", dict(repo="privatecorp/upstream")),
                               ("origin/upstream", dict(repo="Origin/Upstream")),
                               ("origin/upstream", dict(repo="upstream")),
                               ("origin/upstream", dict(org="ORIGIN"))):
            self.record["fork_root"] = fork
            write(self.draft, self.data)
            write(self.blocked, [selector])
            with mock.patch.object(inputs, "precheck") as runner:
                msg = self.cli(args, 2)
                runner.assert_not_called()
            self.assertEqual(msg.strip(), "quarantine match")
            self.assertFalse(self.frozen.exists())

    def test_paths_symlinks_and_pins(self):
        (self.root / "alias").symlink_to(self.root, target_is_directory=True)
        (self.root / "escape.sp").symlink_to(self.top)
        for name in ("../top.sp", str(self.top), "escape.sp", "alias/top.sp", "path\\top.sp"):
            self.freeze(2, decks=[dict(self.record, path=name)])
        for key in inputs.PINS:
            self.freeze(2, decks=[dict(self.record, **{key: "0"*64})])
        self.freeze()
        self.top.write_text(TOP + "* post-freeze edit\n")
        self.cli(self.replay_args, 2)
        self.top.unlink()
        other = self.root / "other.sp"
        other.write_text(TOP)
        self.top.symlink_to(other)
        self.cli(self.replay_args, 2)

    def test_license_extraction_and_dedup(self):
        self.freeze(2, decks=[dict(self.record, spdx="PolyForm-NC")])
        self.top.write_text("* LVS_ONLY\n" + TOP)
        self.freeze(2, decks=[dict(self.record, extraction_class="real_rc_pex")])
        self.assertEqual(inputs.extraction_class(self.top.read_text()), "lvs_only")
        self.assertEqual(inputs.extraction_class("* PEX\nC1 a b 1p"), "real_c_pex")
        self.assertEqual(inputs.extraction_class("* PEX\nC1 a b 1p\nR1 a b 1"), "real_rc_pex")
        self.top.write_text(TOP)
        other = self.root / "other.sp"
        other.write_text("* comment\n" + TOP.upper().replace(" ", "   "))
        second = dict(self.record, id="d2", path=other.name, fork_root="other")
        self.freeze(2, decks=[self.record, second])
        other.write_text(TOP.replace("1k", "2k"))
        self.freeze(2, reserve_pool=[dict(second, fork_root="PROJECT")])
        self.freeze(2, reserve_pool=[dict(second, id="d1")])
        (self.root / "LICENSE").write_text("SPDX-License-Identifier: PolyForm-NC")
        self.freeze(2)
        (self.root / "LICENSE").unlink()
        self.freeze(2)

    def test_non_spdx_license_must_match_declared_grant(self):
        license_file = self.root / "LICENSE"
        mit = "Permission is hereby granted, free of charge, to any person obtaining a copy"
        apache = "Apache License\nVersion 2.0, January 2004"
        bsd = "Redistribution and use in source and binary forms, with or without modification"
        for spdx, grant in (("MIT", mit), ("Apache-2.0", apache), ("BSD-2-Clause", bsd),
                            ("BSD-3-Clause", bsd + "\nNeither the name may be used to endorse or promote"),
                            ("ISC", "Permission to use, copy, modify, and/or distribute this software "
                             "for any purpose with or without fee is hereby granted"),
                            ("CC0-1.0", "CC0 1.0 Universal")):
            with self.subTest(spdx=spdx):
                license_file.write_text(grant)
                inputs.prepare(self.root, dict(self.record, spdx=spdx), inputs.DEV, [])
                other = "Apache-2.0" if spdx == "MIT" else "MIT"
                self.assertIn("license mismatch", self.freeze(2, decks=[dict(self.record, spdx=other)]))
        for spdx in ("MIT", "Apache-2.0"):
            self.record["spdx"] = spdx
            for text in ("unidentified terms", "GNU GENERAL PUBLIC LICENSE Version 3",
                         "GNU AFFERO GENERAL PUBLIC LICENSE", "GNU Lesser General Public License",
                         "PolyForm Noncommercial License 1.0.0", mit + "\nGPLv3",
                         apache + "\nAGPL-3.0", "SPDX-License-Identifier: " + spdx + "\nLGPL"):
                with self.subTest(spdx=spdx, text=text):
                    license_file.write_text(text)
                    self.assertIn("license mismatch", self.freeze(2))

    def test_active_library_closure_and_inactive_shunt(self):
        lib = self.root / "Models.lib"
        lib.write_text(".lib tt\n.param gain=1\n.endl tt\n.lib ss\n.opt RShunt=1e15\n.endl ss\n")
        self.top.write_text('.lib "Models.lib" SS\n' + TOP)
        self.assertIn("INELIGIBLE_SHUNT", self.freeze(2))
        self.top.write_text('.lib "Models.lib" TT\n' + TOP)
        self.freeze()
        lib.write_text(lib.read_text().replace("gain=1", "gain=2"))
        self.cli(self.replay_args, 2)

    def test_continuations_options_control_and_startup(self):
        for directive in (".opt reltol=1e-4\n+ RSHUNT = 1e15",
                          "simulatorOptions options reltol=1e-4 " + "\\\n  gmindc=1n",
                          ".param leak=1f alias={leak}\n.options gshunt={alias}",
                          ".param x=1p * 20\n.opt gmin={x}", ".opt gmin=1p * 20",
                          ".param x=1n\n.param x=1p\n.opt gmin=x",
                          ".param x={y} y={x}\n.opt gmin=x", ".opt gmin={unset}",
                          ".control\nset rforce=1e12\n.endc", ".opt cshunt=1f",
                          ".options gmin=1.00001e-12", ".inc nowhere", ".include $PDK/lib",
                          ".include top.sp", "opts options gshunt=1fS", ".opt rshunt=0"):
            with self.subTest(directive=directive):
                self.top.write_text(directive + "\n" + TOP)
                self.assertIn("INELIGIBLE_SHUNT", self.freeze(2))
        self.top.write_text(".param floor=1p\n.opt gmin={floor} gshunt=0 cshunt=0\n"
                            ".opt gminsteps=9 no_gshunt=1 rshunt=inf\n" + TOP)
        init = self.root / ".spiceinit"
        init.write_text("set gmin=2p\n")
        self.assertIn("INELIGIBLE_SHUNT", self.freeze(2))
        init.write_text("source local.rc\n")
        (self.root / "local.rc").write_text("set gshunt=1f\n")
        self.assertIn("INELIGIBLE_SHUNT", self.freeze(2))
        init.write_text("set gmin=1e-12\n")
        self.freeze()

    def reject_in_top_and_include(self, text):
        for included in (False, True):
            with self.subTest(included=included, text=text):
                if included:
                    self.top.write_text("* divider\n.include extra.inc\n" + TOP)
                    (self.root / "extra.inc").write_bytes((text + "\n").encode())
                else:
                    self.top.write_bytes((text + "\n" + TOP).encode())
                self.assertIn("INELIGIBLE_SHUNT", self.freeze(2))

    def test_title_backslash_in_top_and_include(self):
        for option in ("rshunt=1e15", "gshunt=1f", "cshunt=1f",
                       "gmin=2p", "gmindc=2p", "rforce=1e12"):
            self.reject_in_top_and_include("my title \\\n.opt " + option)

    def test_dot_title_backslash_in_top_and_include(self):
        self.reject_in_top_and_include(".title divider \\ \t\r\n  .OpTiOn GSHUNT=1f")
        self.reject_in_top_and_include(".title divider \\\n// comment\n .include hidden.inc")

    def test_param_backslash_in_top_and_include(self):
        self.reject_in_top_and_include(".param gain=1 \\\n.OPTIONS gmindc=1n")
        self.reject_in_top_and_include(".param gain=1 \\\n offset=2 \\\n.opt rforce=1e12")
        self.reject_in_top_and_include(".param gain=1 \\\n gshunt=1f")
        self.reject_in_top_and_include(".param gain=1 \\\n offset=2\n+ gmin=1n")
        self.reject_in_top_and_include(".param gain=1 \\\n+ .opt rshunt=1e15")
        self.reject_in_top_and_include(".opt reltol=1e-4 gm\\\nin=1n")
        self.top.write_bytes(b"* divider\r\nsimulatorOptions options reltol=1e-4 \\\r\n"
                             b"  gmindc=1p gshunt=0\r\n" + TOP.encode())
        self.freeze()

    def test_form_feed_and_control_characters_in_top_and_include(self):
        for char in ("\f", "\v", "\x85", "\x00", "\x1c", "\r", "\u2028", "\u2029"):
            self.reject_in_top_and_include(".opt reltol=1e-4" + char + "gshunt=1f")
            self.reject_in_top_and_include("divider \\" + char + "\n.opt cshunt=1f")

    def test_overlay_rejects_behavioral_sources(self):
        self.record["overlay"] = "overlay.sp"
        overlay = self.root / "overlay.sp"
        for text in ("I1 out 0 cur='1e-15*v(out)'", "V1 out 0 V=v(out)",
                     "I1 out 0 I=1e-15*v(out)", "V1 out 0 DC {v(out)}",
                     "I1 out 0 1n\n+ cur='v(out)'", "I1 out 0 PWL(0 0 1n v(out))"):
            with self.subTest(text=text):
                overlay.write_text(text)
                self.assertIn("invalid overlay", self.freeze(2))
        overlay.write_text("V1 in 0 DC 1.8 AC 1 0\nI1 b 0 -2nA\n"
                           "V2 clk 0 pulse(0 1 0 1n 1n 5n 10n)\nI2 b 0 PWL(0,0 1n,1p)")
        self.freeze()

    def test_overlay_allowlist_and_pdk_shadow(self):
        self.top.write_text("* main\n.param bias=2\n.include kit.inc\n" + TOP)
        (self.root / "kit.inc").write_text(".param oxide=10n\n.subckt x p n depth=1\n.ends\n")
        self.record["overlay"] = "overlay.sp"
        overlay = self.root / "overlay.sp"
        for text in ("Rleak out 0 1e15", "Cload out 0 1p", "G1 out 0 out 0 1p",
                     ".nodeset v(out)=0", ".options gmin=0", ".param BIAS=1",
                     ".param Oxide=5n", ".param depth=3", ".include kit.inc", ".measX tran",
                     "include kit.inc section = tt", "V1 x 0 1 " + "\\\nRleak out 0 1e15",
                     ".end\n.op"):
            overlay.write_text(text)
            self.freeze(2)
        overlay.write_text("* permitted\n.param custom=1\nV2 b 0 2\nI1 b 0 1n\n.save v(out)\n.end\n")
        self.freeze()
        _, decks = inputs.manifest(inputs.read_json(self.frozen), self.root, [])
        combined = decks[0].files[Path("top.sp")].decode()
        self.assertIn("V2 b 0 2", combined)
        self.assertEqual(combined.splitlines().count(".end"), 1)

    def test_ngspice_and_zams_environment(self):
        def simulate(argv, *, cwd, env, **kwargs):
            self.assertFalse(list(cwd.iterdir()))
            self.assertEqual(str(cwd), env["HOME"])
            self.assertFalse({"PDK_ROOT", "ZAMS_OSDI_DIR", "SECRET"} & env.keys())
            if "-b" in argv:
                self.assertIn("-n", argv)
                (cwd / "precheck.raw").write_bytes(b"Plotname: Operating Point\nNo. Points: 1\n")
            return subprocess.CompletedProcess(argv, 0, b"", str(self.root / "top.sp").encode())
        write(self.draft, self.data)
        with mock.patch.dict(os.environ, SECRET="hidden"), mock.patch.object(
                subprocess, "run", side_effect=simulate) as runner:
            self.cli([*self.freeze_args, "--ngspice", sys.executable], 0)
            self.cli(self.replay_args, 1)
            self.assertEqual(runner.call_count, 4)
        raw = self.directory / inputs.read_json(self.out)["raw_dir"]
        self.assertEqual(inputs.read_json(raw / "0.1.json")["stderr"], "$CORPUS/top.sp")

    def test_ngspice_precheck_failure(self):
        write(self.draft, self.data)
        with mock.patch.object(subprocess, "run", return_value=subprocess.CompletedProcess(
                [], 1, b"", b"error")):
            self.cli([*self.freeze_args, "--ngspice", sys.executable], 2)
        self.assertFalse(self.frozen.exists())

    def test_failed_deck_retained_and_no_promotion_from_reserve(self):
        for i in (2, 3):
            (self.root / f"{i}.sp").write_text(TOP.replace("1k", f"{i}k"))
        active, reserve = [dict(self.record, id=str(i), fork_root=str(i), path=f"{i}.sp") for i in (2, 3)]
        self.freeze(decks=[self.record, active], reserve_pool=[reserve])
        def broken(binary, deck, threads, timing):
            if deck.spec["id"] == "d1":
                return dict(exit_code=1, stdout="", stderr="failed"), b""
            return op_output(binary, deck, threads, timing)
        result = self.replay(1, broken)
        self.assertEqual([d["id"] for d in result["decks"]], ["d1", "2"])
        self.assertEqual((result["total"], result["passed"], result["verdict_counts"]["FAIL"]),
                         (2, 1, 1))
        self.assertEqual(self.verify(1)["verdict"], "FAIL")

    def test_verify_recomputes_all_terminal_verdicts_and_hashes(self):
        self.freeze(corpus_class="open_pdk_heldout")
        score = self.replay()
        self.assertEqual(score["schema"], "zams.replay.scoreboard/1")
        self.assertIs(score["eligible_for_rev3_claim"], False)
        self.assertTrue(score["ineligible_reasons"])
        self.assertIs(self.verify()["eligible_for_rev3_claim"], False)
        for change in (dict(eligible_for_rev3_claim=True), dict(decks=[]), dict(total=0),
                       dict(raw_dir="../corpus"), dict(extra=True), dict(zams_sha256="c"*64)):
            write(self.out, dict(score, **change))
            self.verify(2)
        # Even a consistent lie at every summary level fails raw recomputation.
        changed = dict(score["decks"][0], verdict="FAIL")
        altered = dict(score, **board.summary([changed]))
        write(self.out, altered)
        self.verify(2)
        write(self.out, score)
        raw = self.directory / score["raw_dir"]
        session = inputs.read_json(raw / "session.json")
        write(raw / "session.json", dict(session, manifest_sha256="0"*64))
        self.verify(2)
        write(raw / "session.json", session)
        trace = raw / "0.8.raw"
        original = trace.read_bytes()
        trace.write_bytes(original[:-1])
        self.verify(2)
        trace.write_bytes(original)
        self.verify()
        self.verify(2, ["--out", trace])
        self.assertEqual(original, trace.read_bytes())
        capture = raw / "0.4.json"
        write(capture, dict(inputs.read_json(capture), exit_code=1))
        self.verify(2)

    @unittest.skipUnless(WARM.is_file() and NGSPICE, "set ZAMS_BIN and install ngspice")
    def test_live_freeze_replay_verify(self):
        write(self.draft, self.data)
        self.cli(self.freeze_args, 0)
        self.cli([*self.replay_args[:5], WARM, *self.replay_args[6:]], 0)
        verified = self.verify(extra=["--zams", WARM, "--ngspice", NGSPICE])
        self.assertIs(verified["eligible_for_rev3_claim"], False)
        self.verify(2, ["--zams", sys.executable])


class Engine(unittest.TestCase):
    @unittest.skipUnless(WARM.is_file(), "set ZAMS_BIN to a warm Zams binary")
    def test_self_test_live(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "self.json"
            result = subprocess.run([sys.executable, SCRIPTS / "dev/replay_scoreboard.py",
                                     "--self-test", "--zams", WARM, "--out", out],
                                    capture_output=True, timeout=60)
            self.assertEqual(result.returncode, 0, result.stderr)
            report = inputs.read_json(out)
        self.assertEqual(report["schema"], "zams.replay.selftest/1")
        self.assertEqual(report["corpus_class"], "synthetic_selftest")
        self.assertIs(report["eligible_for_rev3_claim"], False)
        self.assertEqual(report["verdicts"], {s: s for s in board.VERDICTS})
        self.assertEqual(report["aa_classification"], "INCONCLUSIVE")
        self.assertEqual(report["aa_normal_classification"], "INCONCLUSIVE")
        self.assertEqual(report["canary"]["verdict"], "PASS")
        self.assertEqual(report["injected_shunt"]["verdict"], "FAIL")
        for run in report["injected_shunt"]["runs"]:
            self.assertEqual(run["permanent_shunt_s"], 1e-15)
            self.assertLess(run["max_abs_drift_v"], 0.003)

    def test_canary_inclusive_limits(self):
        for v, current, expected in ((1.797, 0., "PASS"), (1.803, 0., "PASS"),
                                     (1.79699, 0., "FAIL"), (1.80301, 0., "FAIL"),
                                     (1.8, -1e-15, "FAIL"), (1.8, math.ulp(0.), "FAIL")):
            grid = {"v(hold)": [1.8, v, 1.8], "v(watch)": [1.] * 3, "i(vwatch)": [0, current, 0]}
            self.assertEqual(board.check_grid(board.canary().spec, grid, {}), expected)

    def test_six_verdicts_and_precedence(self):
        self.assertEqual(set(board.VERDICTS),
                         {"PASS", "FAIL", "UNKNOWN", "MULTISTABLE", "VACUOUS", "INCOMPLETE"})
        self.assertEqual(board.worst(board.VERDICTS), "FAIL")
        doc = json.loads(op_output(None, None, 1, None)[0]["stdout"])
        for state in board.VERDICTS:
            self.assertEqual(board.cli_verdict(dict(doc, checks=[dict(status=state)]), 0), state)
        for code, verdict in [(1, "FAIL"), (4, "INCOMPLETE"), (5, "UNKNOWN"), (6, "INCOMPLETE")]:
            self.assertEqual(board.cli_verdict(dict(doc, exit_code=code), code), verdict)
        self.assertEqual(board.cli_verdict(dict(doc, summary=dict(distinct_ops=2)), 0), "MULTISTABLE")

    def test_full_binary_grid_and_trajectory(self):
        spec = dict(id="sample", command="sim", points=3, start=0, stop=2)
        header = (b"Flags: real\nNo. Variables: 2\nNo. Points: 3\nVariables:\n"
                  b"0 time time\n1 v(out) voltage\nBinary:\n")
        def plot(middle=1., end=2.):
            return header + struct.pack("<6d", 0, 0, 1, middle, end, 2)
        for raw in (b"", plot()[:-1], plot()+b"x", plot(math.nan), plot(math.inf), plot(end=1)):
            with self.assertRaises(ValueError):
                board.read_grid(spec, raw)
        runs = [dict(threads=t, verdict="PASS", raw_sha256=inputs.sha256(plot()),
                     solver_trajectory_hash="a"*16) for t in board.THREADS]
        self.assertEqual(board.grade_deck(spec, runs)["max_ulp"], 0)
        self.assertEqual(board.grade_deck(spec, runs[::2])["verdict"], "INCOMPLETE")
        runs[1]["raw_sha256"] = inputs.sha256(plot(math.nextafter(1., 2.)))
        self.assertEqual(board.grade_deck(spec, runs)["verdict"], "FAIL")
        runs[1].update(raw_sha256=runs[0]["raw_sha256"], solver_trajectory_hash="b"*16)
        self.assertEqual(board.grade_deck(spec, runs)["verdict"], "FAIL")
        self.assertEqual(board.check_grid(spec, {"v(out)": (0, 0, 0)}, {}), "VACUOUS")

    def test_ac_keeps_both_components(self):
        raw = (b"Flags: complex\nNo. Variables: 2\nNo. Points: 2\nVariables:\n"
               b"0 frequency frequency\n1 v(out) voltage\nBinary:\n"
               + struct.pack("<8d", 1, 0, 2, -3, 2, 0, 2, -4))
        grid = board.read_grid(dict(command="ac", points=2, start=1, stop=2), raw)
        self.assertEqual(grid["v(out)"], ((2, -3), (2, -4)))

    def test_timeout_and_partial_output(self):
        with mock.patch.object(subprocess, "run", side_effect=subprocess.TimeoutExpired("zams", 60)):
            self.assertEqual(board.replay("zams", [board.canary()])["verdict"], "INCOMPLETE")
        capture, raw = op_output(None, None, 1, None)
        for content in ("?", "null", json.dumps(dict(json.loads(capture["stdout"]), truncated=True))):
            run = board.grade_run(dict(command="op"), 1, dict(capture, stdout=content), raw)
            self.assertEqual(run["verdict"], "INCOMPLETE")


def leg(label, value, digest="a"):
    return {"binary": label, "wall_ns": value, "peak_rss_kib": value, "verdict": "PASS",
            "decks": [{"runs": [{"raw_sha256": digest * 64}]}]}


class Benchmark(unittest.TestCase):
    def test_order_and_control_spread(self):
        plan = board.benchmark_plan(5)
        self.assertEqual(plan["order"], ["AA"] * 5 + ["AB", "BA", "AB", "BA", "AB"])
        with self.assertRaises(inputs.ContractError):
            board.benchmark_plan(4)
        for deltas, expected in (([-6, -7, -4, -5, -8], "IMPROVEMENT"),
                                 ([4, 5, 6, 40, 4], "REGRESSION"),
                                 ([-6, 1, -6, -6, -6], "INCONCLUSIVE"),
                                 ([6, 0, 6, 6, 6], "INCONCLUSIVE"),
                                 ([-2, -4, -3, -3, -4], "INCONCLUSIVE")):
            pairs = []
            for order, delta in zip(plan["order"], [2, -3, 1, 0, 0] + deltas, strict=True):
                legs = [leg("A", 100), leg(order.replace("A", "") or "A", 100 + delta)]
                pairs.append(dict(order=order, legs=legs[::-1] if order == "BA" else legs))
            metric = board.score_metric(pairs, "wall_ns")
            self.assertEqual(metric["classification"], expected)
            self.assertEqual(metric["paired_deltas"], deltas)
            self.assertEqual(metric["max_aa_spread"], 3)
            control = board.score_metric(pairs, "wall_ns", same_binary=True)
            self.assertEqual(control["classification"], "INCONCLUSIVE")
            self.assertEqual(control["normal_classification"], expected)
            self.assertEqual(control["aa_deltas"], [2, -3, 1, 0, 0])
            self.assertEqual(control["max_aa_spread"], 3)

    def test_identical_copies_use_hashes_and_expose_normal_rule(self):
        def measure(label, binary, decks):
            return leg(label, 100 if label == "A" else 90)

        with (tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()),
              mock.patch.object(subprocess, "check_output", return_value="fixed"),
              mock.patch.object(board, "measure_leg", side_effect=measure),
              mock.patch.object(os, "wait4", create=True)):
            a, b, out = (Path(tmp) / name for name in ("a", "b", "bench.json"))
            a.write_bytes(b"same contents")
            a.chmod(0o700)
            shutil.copy(a, b)
            args = ["--ab-ba", "--binary-a", str(a), "--binary-b", str(b), "--out", str(out)]
            self.assertEqual(board.main(args), 1)
            report = inputs.read_json(out)
            self.assertIs(report["same_binary"], True)
            self.assertEqual(report["classification"], "INCONCLUSIVE")
            self.assertEqual(report["normal_classification"], "IMPROVEMENT")
            b.write_bytes(b"different contents")
            self.assertEqual(board.main(args), 0)
            report = inputs.read_json(out)
            self.assertIs(report["same_binary"], False)
            self.assertEqual(report["classification"], "IMPROVEMENT")

    def test_self_test_detects_normal_rule_signal_on_identical_binary(self):
        fixtures = [{"verdict": "PASS"}, {"verdict": "FAIL", "runs": [
            {"verdict": "FAIL", "permanent_shunt_s": 1e-15}]}]

        def measure(label, binary, decks):
            return leg(label, 100 if label == "A" else 110)

        with (mock.patch.object(board, "replay", return_value={"decks": fixtures}),
              mock.patch.object(os, "wait4", create=True),
              mock.patch.object(board, "measure_leg", side_effect=measure)):
            report = board.self_test(Path(sys.executable))
        self.assertEqual(report["aa_classification"], "INCONCLUSIVE")
        self.assertEqual(report["aa_normal_classification"], "REGRESSION")
        self.assertEqual(report["verdict"], "FAIL")

    def test_trajectory_and_leg_failure_override_metrics(self):
        plan = board.benchmark_plan(5)
        for index, verdict in ((0, "FAIL"), (14, "UNKNOWN"), (19, "INCOMPLETE"), (16, "PASS")):
            legs = [leg(label, 100) for order in plan["order"] for label in order]
            legs[index]["verdict"] = verdict
            if verdict == "PASS":
                legs[index] = leg("B", 90, digest="b")
            with mock.patch.object(board, "measure_leg", side_effect=legs) as runner:
                report = board.benchmark(dict.fromkeys("AB", Path(sys.executable)), plan, [board.canary()])
            self.assertEqual(runner.call_count, 20)
            self.assertEqual(report["classification"], "FAIL")

    @unittest.skipUnless(hasattr(os, "wait4"), "paired mode needs per-child rusage")
    def test_cli_writes_bound_plan_and_returns_strict_codes(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            out = Path(tmp) / "bench.json"
            args = ["--ab-ba", "--binary-a", sys.executable, "--binary-b", sys.executable,
                    "--out", str(out)]
            self.assertEqual(board.main([*args, "--pairs", "4"]), 2)
            for status, code in (("INCONCLUSIVE", 1), ("FAIL", 1), ("REGRESSION", 1), ("IMPROVEMENT", 0)):
                def measure(binaries, plan, decks, *, identity):
                    saved = inputs.read_json(out)
                    self.assertEqual(saved["classification"], "INCOMPLETE")
                    self.assertEqual(saved["plan"], board.benchmark_plan(5))
                    self.assertEqual(saved["provenance"], identity)
                    self.assertEqual(saved["threads"], [1, 4, 8])
                    return dict(classification=status, normal_classification=status, pairs=[], metrics={})
                with mock.patch.object(board, "benchmark", side_effect=measure), mock.patch.object(
                        board, "provenance", return_value={"head": "fixed"}):
                    self.assertEqual(board.main(args), code)
                self.assertEqual(inputs.read_json(out)["classification"], status)

    @unittest.skipUnless(WARM.is_file() and hasattr(os, "wait4") and shutil.which("rustc"),
                         "requires Zams, rustc and wait4")
    def test_live_same_binary_control_is_not_a_claim(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ab.json"
            child = subprocess.run([sys.executable, SCRIPTS / "dev/replay_scoreboard.py", "--ab-ba",
                                    "--binary-a", WARM, "--binary-b", WARM, "--out", path],
                                   capture_output=True, timeout=60)
            self.assertEqual(child.returncode, 1, child.stderr)
            report = inputs.read_json(path)
        self.assertEqual(report["classification"], "INCONCLUSIVE")
        self.assertIs(report["same_binary"], True)
        self.assertEqual([p["order"] for p in report["pairs"]], board.benchmark_plan(5)["order"])
        for metric in report["metrics"].values():
            self.assertEqual(len(metric["aa_deltas"]), 5)
            self.assertEqual(metric["exceeds_noise"],
                             abs(metric["median_delta"]) > metric["max_aa_spread"])


class Firewall(GateTest):
    def setUp(self):
        super().setUp()
        self.copy_workspace()
        self.gate = SCRIPTS / "check_invariants.sh"
        self.private = ["/" + name + "/example" for name in ("home", "Users", "srv/zams-private")]
        self.private.append("D:" + "\\private")
        self.write("old.txt", self.private[0] + "\n")
        self.base = self.commit()

    def test_only_new_lines_including_untracked_and_staged(self):
        self.write("old.txt", self.private[0] + "\npublic\n")
        self.check(self.gate, self.base)
        for path in self.private:
            self.write("a file", "++ " + path)
            self.check(self.gate, self.base, error="private path")
        self.git("add", "a file")
        self.write("a file", "safe")
        self.check(self.gate, self.base, error="private path")

    def test_committed_leak_cannot_be_hidden_by_local_change(self):
        self.write("old.txt", "safe\n" + self.private[2])
        self.commit("Accidental path")
        self.write("old.txt", "safe\n")
        self.git("add", "old.txt")
        self.check(self.gate, self.base, error="private path")
        self.check(self.gate, "--replay-only", self.base, error="private path")

    def test_private_schemas_in_commits(self):
        for schema in ("replay.manifest/1", "zams.replay.scoreboard/1", "zams.replay.ab-ba/1"):
            self.write("private.json", json.dumps({"schema": schema}, indent=2).replace("/", "\\/"))
            self.commit("Private output")
            self.check(self.gate, self.base, error="private replay JSON")

    def test_private_schema_in_added_log_lines(self):
        for schema in ("replay.manifest/1", "zams.replay.scoreboard/1", "zams.replay.ab-ba/1"):
            for snippet in (json.dumps(dict(schema=schema), indent=2), json.dumps(schema)):
                self.write("run.log", "logged report\n" + snippet + "\nend\n")
                self.check(self.gate, "--replay-only", self.base, error="private replay JSON")

    def test_private_replay_captures(self):
        self.write("ordinary/session.json", "{}")
        self.check(self.gate, "--replay-only", self.base)
        for path in ("replay-raw-run/0.1.json", "tests/fixtures/replay-raw-copy/trace.txt",
                     "crates/zams-cli/pdk/replay/session.json", "replay/logs/session.json",
                     "replay/0.1.raw", "tests/fixtures/0.8.raw"):
            with self.subTest(path=path):
                self.write(path, "capture\x00")
                self.check(self.gate, "--replay-only", self.base, error="private replay artifact")
                (self.repo / path).unlink()
        self.write("replay-raw-run/session.json", "{}")
        self.commit("Raw capture")
        self.check(self.gate, self.base, error="private replay artifact")

    def test_deck_limit_and_grandfathered_paths(self):
        body = "R1 a b 1\n"
        directories = ("tests/fixtures", "crates/zams-cli/pdk")
        for directory in directories:
            self.write(directory + "/large.sp", body*101)
        self.write("selftest/control.sp", body*101)
        self.write("short.scs", body*100)
        self.commit("Allowed")
        self.check(self.gate, self.base)
        for directory in directories:
            for content, error in ((self.private[1], "private path"),
                                   (json.dumps(dict(schema="replay.manifest/1")), "private replay JSON")):
                path = directory + "/private.json"
                self.write(path, content)
                self.check(self.gate, "--replay-only", self.base, error=error)
                self.git("add", path)
                self.check(self.gate, "--replay-only", self.base, error=error)
                self.commit("Private data")
                self.check(self.gate, self.base, error=error)
                (self.repo / path).unlink()
                self.commit("Remove private data")
        for extension in (".sp", ".cir", ".scs"):
            name = "large" + extension
            self.write(name, body*101)
            self.check(self.gate, self.base, error="exceeds 100 lines")
            (self.repo / name).unlink()
        self.write("short.scs", body*101)
        self.commit("Too long")
        self.check(self.gate, self.base, error="exceeds 100 lines")
