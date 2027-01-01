#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: zams contributors
"""Authenticate a cold release run and stage its tested archives and inputs for promotion."""
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile


WORKFLOW = ".github/workflows/release.yml"


def git(*args):
    return subprocess.check_output(["git", *args], text=True).strip()


def check_refs(tag, sha):
    version = Path("VERSION").read_bytes()
    number = r"(?:0|[1-9][0-9]*)"
    if (not re.fullmatch(rf"v{number}\.{number}\.{number}", tag)
            or version != tag.removeprefix("v").encode("ascii")):
        raise ValueError("expected a final vX.Y.Z tag matching VERSION exactly")
    ref = f"refs/tags/{tag}"
    branch = f"refs/heads/release/{tag}"
    remote = git("ls-remote", "--refs", "origin", ref, branch)
    refs = {name: oid for oid, name in (line.split() for line in remote.splitlines())}
    if ref not in refs:
        raise ValueError(f"missing remote tag {tag}")
    # Fetch even if checkout already has a local tag. Peel annotated tags to commits.
    git("fetch", "--no-tags", "--depth=1", "origin", f"{ref}:{ref}")
    commit = git("rev-parse", "--verify", ref + "^{commit}")
    if refs[ref] != git("rev-parse", ref) or commit != sha or git("rev-parse", "HEAD") != sha:
        raise ValueError("remote tag and dispatched commit differ")
    if branch in refs and refs[branch] != commit:
        raise ValueError(f"{branch} and tag differ")


def api(endpoint):
    repo = os.environ["GITHUB_REPOSITORY"]
    request = urllib.request.Request(f"https://api.github.com/repos/{repo}/{endpoint}")
    # Artifact downloads redirect to signed storage URLs. Never forward the token.
    request.add_unredirected_header("Authorization", "Bearer " + os.environ["GH_TOKEN"])
    return urllib.request.urlopen(request, timeout=120)


def metadata(endpoint):
    with api(endpoint) as response:
        return json.load(response)


def listing(endpoint, key):
    # Both matrices fit on one page. Never accept a truncated or ambiguous list.
    page = metadata(endpoint + "?per_page=100")
    items = {item["name"]: item for item in page[key]}
    if len(items) != page["total_count"] or len(items) != len(page[key]):
        raise ValueError(f"incomplete or duplicate {key}")
    return items


def inventory(tag):
    """Map each dry-run artifact to its producing job, primary file and archive members."""
    legal = {"LICENSE", "THIRD_PARTY_NOTICES.md", "crates/zams-detmath/LICENSE-libm.txt",
             *git("ls-files", "LICENSES").splitlines()}
    for target in ("linux-x86_64", "linux-aarch64", "windows-x86_64", "macos-aarch64"):
        linux = target.startswith("linux-")
        exe = ".exe" if target.startswith("windows-") else ""
        suffix = f"{tag}-rc.0-{target}" + (".zip" if exe else ".tar.gz")
        job = f"build (cli, {target})"
        yield f"release-cli-{target}", (job, f"zams-{suffix}", legal | {"zams" + exe})
        yield f"cross-os-digest-{target}", (job, f"cross-os-digest-{target}.txt", None)
        if linux:
            yield "smoke-osdi-" + target.split("-")[1], (job, "resistor.osdi", None)
        if target.startswith("macos-"):
            continue
        for backend in ("veryl", "celox"):
            job = f"build (cosim-{backend}, {target})"
            name = f"cosim-{backend}-{target}"
            yield f"intermediate-{name}", (job, name + ".tar.gz", {backend + "-cosim" + exe})
        if linux:
            yield f"intermediate-cosim-xezim-{target}", (
                f"build (cosim-xezim, {target})", f"cosim-xezim-{target}.tar.gz", {"zams-xezim", "xezim-LICENSE"})
        members = legal | {"zams-veryl-cosim" + exe, "zams-celox-cosim" + exe}
        if linux:
            members.update(("zams-xezim", "xezim-cache-key", "LICENSES/xezim/LICENSE"))
        yield f"release-cosim-runners-{target}", (
            f"package-cosim-runners ({target})", f"zams-cosim-runners-{suffix}", members)


def timestamp(value):
    return datetime.fromisoformat(value.replace("Z", "+00:00"))


def trusted_artifacts(run_id, sha, expected):
    if not re.fullmatch("[1-9][0-9]*", run_id):
        raise ValueError("expected a numeric dry-run ID")
    endpoint = f"actions/runs/{run_id}"
    run = metadata(endpoint)
    attempt = run["run_attempt"]
    if (run["id"] != int(run_id) or run["path"] != WORKFLOW or run["head_sha"] != sha
            or run["head_repository"]["full_name"] != os.environ["GITHUB_REPOSITORY"]
            or run["event"] != "workflow_dispatch" or run["status"] != "completed"
            or run["conclusion"] != "success" or type(attempt) is not int or attempt < 1):
        raise ValueError("expected a successful completed release dry run at the tag commit")
    blob = metadata(f"contents/{WORKFLOW}?ref={sha}")["sha"]
    current = git("rev-parse", f"{os.environ['WORKFLOW_SHA']}:{WORKFLOW}")
    if blob != current or blob != git("hash-object", WORKFLOW):
        raise ValueError("release workflow blob mismatch")

    jobs = listing(f"{endpoint}/attempts/{attempt}/jobs", "jobs")
    required = {job: "success" for job, _, _ in expected.values()}
    required.update({"verify": "success", "promote-fetch": "skipped", "publish": "skipped"})
    for name, result in required.items():
        job = jobs.get(name, {})
        if (job.get("status") != "completed" or job.get("conclusion") != result
                or job.get("run_attempt", attempt) != attempt):
            raise ValueError(f"expected {name} to report {result} in dry-run attempt {attempt}")

    artifacts = listing(f"{endpoint}/artifacts", "artifacts")
    if artifacts.keys() != expected.keys():
        raise ValueError(f"unexpected or missing artifacts: {sorted(artifacts.keys() ^ expected.keys())}")
    ids = set()
    for name, item in artifacts.items():
        # Artifact listings span attempts. Bind each upload to this attempt's producer.
        producer = jobs[expected[name][0]]
        source = item["workflow_run"]
        created = timestamp(item["created_at"])
        if (item["expired"] is not False or source["id"] != run["id"] or source["head_sha"] != sha
                or type(item["id"]) is not int or item["id"] <= 0 or item["id"] in ids
                or not timestamp(producer["started_at"]) <= created <= timestamp(producer["completed_at"])):
            raise ValueError(f"expired or untrusted artifact: {name}")
        ids.add(item["id"])
    print(f"Verified cold release run {run_id}, attempt {attempt}, commit {sha}")
    return artifacts


def download(item, path):
    digest = hashlib.sha256()
    with api(f"actions/artifacts/{item['id']}/zip") as response, path.open("xb") as dest:
        for chunk in iter(lambda: response.read(1024 * 1024), b""):
            digest.update(chunk)
            dest.write(chunk)
    if item.get("digest") != "sha256:" + digest.hexdigest():
        raise ValueError(f"artifact digest mismatch: {item['name']}")


def check_members(archive, expected):
    """Allow only exact, unique regular files and their parent directories."""
    directories = {str(p) for name in expected for p in Path(name).parents if p != Path(".")}
    remaining = expected.copy()
    entries = archive.infolist() if isinstance(archive, zipfile.ZipFile) else archive
    for member in entries:
        if isinstance(member, zipfile.ZipInfo):
            name, directory = member.orig_filename, member.is_dir()
            mode = stat.S_IFMT(member.external_attr >> 16)
            valid = mode in (0, stat.S_IFDIR if directory else stat.S_IFREG)
        else:
            name, directory = member.name, member.isdir()
            valid = directory or member.isfile()
        if valid and directory and name.removesuffix("/") in directories:
            directories.remove(name.removesuffix("/"))
        elif valid and not directory and name in remaining:
            remaining.remove(name)
        else:
            raise ValueError(f"unexpected archive member: {name!r}")
    if remaining:
        raise ValueError(f"missing archive members: {sorted(remaining)}")


def stage(path, directory, asset, members):
    files = {asset}
    if members:
        files.add(asset + ".sha256")
    if directory.name.startswith("intermediate-"):
        files.add("provenance.json")
    with zipfile.ZipFile(path) as outer:
        check_members(outer, files)
        directory.mkdir()
        for name in files:
            with outer.open(name) as source, (directory / name).open("xb") as dest:
                shutil.copyfileobj(source, dest)
    if not members:
        return
    archive = directory / asset
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    checksum = directory / (asset + ".sha256")
    if checksum.read_bytes() != f"{digest}  {asset}\n".encode():
        raise ValueError(f"checksum mismatch: {asset}")
    with (zipfile.ZipFile(archive) if asset.endswith(".zip") else tarfile.open(archive, "r:gz")) as inner:
        check_members(inner, members)
    if directory.name.startswith("release-"):
        # Keep each tested CLI and runner archive byte-identical. Only the sidecar names the tag.
        final = asset.replace("-rc.0-", "-")
        archive.rename(directory / final)
        checksum.unlink()
        (directory / (final + ".sha256")).write_bytes(f"{digest}  {final}\n".encode())


def main():
    tag, sha = os.environ["RELEASE_TAG"], os.environ["GITHUB_SHA"]
    check_refs(tag, sha)
    if sys.argv[1:] == ["--check-refs"]:
        return
    expected = dict(inventory(tag))
    artifacts = trusted_artifacts(os.environ["PROMOTE_DRY_RUN_ID"], sha, expected)
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        root = Path(tmp)
        for name, item in artifacts.items():
            download(item, root / (name + ".zip"))
        # No ZIP is opened until every API digest has matched.
        print(f"Verified {len(artifacts)} artifact digests for {tag}")
        outputs = root / "build"
        outputs.mkdir()
        for name, (_, asset, members) in expected.items():
            stage(root / (name + ".zip"), outputs / name, asset, members)
        outputs.rename("promoted")


if __name__ == "__main__":
    try:
        main()
    except (KeyError, TypeError, ValueError, OSError, subprocess.CalledProcessError,
            tarfile.TarError, zipfile.BadZipFile) as error:
        sys.exit(f"Release promotion rejected: {error}")
