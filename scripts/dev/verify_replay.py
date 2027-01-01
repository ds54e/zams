#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Rebuild a replay scoreboard from frozen inputs and private child captures.

Blind RC1 eligibility requires both --zams and --ngspice to verify the recorded
executable hashes locally, and an independently supplied --attestation
from the off-host custodian. This trusted JSON states auditor, off_host_custody
(true), manifest_sha256 (freeze receipt) and scoreboard_sha256 (file bytes).
The auditor's identity and custody must be established outside this tool.
"""

import json
from pathlib import Path
import re
import sys

if __package__:
    from . import replay_manifest as inputs
    from . import replay_scoreboard as board
else:
    import replay_manifest as inputs
    import replay_scoreboard as board


def reconstruct(decks, directory):
    results = []
    for index, deck in enumerate(decks):
        runs = []
        for threads in board.THREADS:
            capture = inputs.read_json(directory / f"{index}.{threads}.json")
            raw = inputs.checked(directory / f"{index}.{threads}.raw").read_bytes()
            runs.append(board.grade_run(deck.spec, threads, capture, raw))
        results.append(board.grade_deck(deck.spec, runs))
    return board.summary(results)


def verify(args):
    frozen, decks = inputs.manifest(inputs.read_json(args.manifest), args.corpus_root,
                                    inputs.quarantine(args.quarantine), output=args.out)
    data = inputs.checked(args.scoreboard).read_bytes()
    claimed = inputs.loads(data)
    directory = claimed["raw_dir"]
    inputs.require(re.fullmatch("replay-raw-[a-zA-Z0-9_-]+", directory), "unsafe raw path")
    raw_dir = inputs.checked(args.scoreboard.parent / directory)
    inputs.require(not args.out or not args.out.is_relative_to(raw_dir), "output overlaps inputs")
    session = inputs.read_json(raw_dir / "session.json")
    inputs.keys(session, {"manifest_sha256", "zams_sha256"})
    inputs.require(session["manifest_sha256"] == frozen["manifest_sha256"], "wrong raw session")
    results = reconstruct(decks, raw_dir)
    expected = board.scoreboard(frozen, session["zams_sha256"], directory, results)
    inputs.require(inputs.digest(expected) == inputs.digest(claimed), "scoreboard mismatch")
    if args.zams:
        inputs.require(inputs.file_sha256(args.zams) == expected["zams_sha256"], "Zams hash mismatch")
    if args.ngspice:
        inputs.require(inputs.file_sha256(args.ngspice) == frozen["ngspice_sha256"],
                       "ngspice hash mismatch")
    blind = frozen["corpus_class"] == inputs.BLIND
    if args.attestation:
        attestation = dict(frozen.get("auditor_attestation", {}),
                           manifest_sha256=frozen["manifest_sha256"], scoreboard_sha256=inputs.sha256(data))
        inputs.require(blind and inputs.digest(inputs.read_json(args.attestation)) ==
                       inputs.digest(attestation), "invalid custody attestation")
    reasons = []
    if not blind:
        reasons.append("non-blind corpus")
    else:
        if not args.attestation:
            reasons.append("missing independent custody attestation")
        if not args.zams:
            reasons.append("unverified Zams binary")
        if not args.ngspice:
            reasons.append("unverified ngspice binary")
    if results["verdict"] != "PASS":
        reasons.append("non-PASS replay")
    return dict(schema="zams.replay.verification/1", corpus_class=frozen["corpus_class"],
                manifest_sha256=frozen["manifest_sha256"], scoreboard_sha256=inputs.sha256(data),
                eligible_for_rev3_claim=not reasons, ineligible_reasons=reasons,
                total=results["total"], verdict_counts=results["verdict_counts"],
                verdict=results["verdict"])


def main(argv=None):
    parser = board.Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--corpus-root", type=Path, required=True)
    parser.add_argument("--scoreboard", type=Path, required=True)
    for name in ("zams", "ngspice", "quarantine", "attestation", "out"):
        parser.add_argument("--" + name, type=Path)
    try:
        args = parser.parse_args(argv)
        if args.out:
            args.out = inputs.output_path(args.out, [args.manifest, args.scoreboard, args.zams,
                                                      args.ngspice, args.attestation, args.quarantine])
        report = verify(args)
        if args.out:
            inputs.publish(args.out, report)
        print(json.dumps(report))
        return 0 if report["verdict"] == "PASS" else 1
    except inputs.ContractError as exc:
        print(exc, file=sys.stderr)
    except Exception:
        print("Invalid verification inputs", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
