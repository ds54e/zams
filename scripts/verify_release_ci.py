# SPDX-License-Identifier: Apache-2.0
"""Require one complete run per workflow at the dispatched release commit."""
import json
import os
import re
import subprocess
import sys
import time


REPO = "ds54e/zams"
CLI = tuple(f"cli-{i}" for i in range(7))
REQUIRED = {
    "public-ci.yml": {
        "ci-gate", "docs", "lint", "embedded", "check-windows-cross", "release",
        "test-windows (static-release-smoke)", "test-macos (int)", "test-macos (lib)",
        *(f"test ({leg})" for leg in ("solve-a", "solve-b", "solve-c", "solve-d", *CLI)),
        *(f"cosim-runners ({os_name})" for os_name in ("ubuntu-latest", "ubuntu-24.04-arm", "windows-latest")),
    },
    "windows-full.yml": {
        "windows-full-gate",
        *(f"test-windows ({leg})" for leg in (*CLI, "solve-lib-a", "solve-lib-b",
                                             "solve-int-a", "solve-int-b", "solve-int-c", "workspace")),
    },
}
BUDGET = 25 * 60
INTERVAL = 30
STARTUP_GRACE = 120


def items(endpoint, key):
    url = f"repos/{REPO}/actions/{endpoint}&per_page=100"
    pages = subprocess.check_output(["gh", "api", "--paginate", "--slurp", url])
    return [item for page in json.loads(pages) for item in page[key]]


def matches(run, workflow, sha):
    if (run["head_sha"] != sha or (run.get("head_repository") or {}).get("full_name") != REPO
            or run["path"] != f".github/workflows/{workflow}"):
        return False
    branch = run["head_branch"] or ""
    if workflow == "public-ci.yml":
        return run["event"] in ("push", "workflow_dispatch") and (branch == "main" or branch.startswith("release/"))
    return (
        run["event"] in ("push", "workflow_dispatch", "schedule")
        and (branch == "main" or branch.startswith("release/"))
    )


def check_run(workflow, sha):
    active = failed = 0
    for run in items(f"workflows/{workflow}/runs?head_sha={sha}", "workflow_runs"):
        if not matches(run, workflow, sha):
            continue
        if run["status"] != "completed":
            active += 1
            continue
        if run["conclusion"] == "success":
            # Keep all job pages for this run together and discard them before trying another.
            jobs = items(f"runs/{run['id']}/jobs?filter=latest", "jobs")
            passed = {job["name"] for job in jobs if job["conclusion"] == "success"}
            missing = REQUIRED[workflow] - passed
            if not missing:
                print(f"{workflow} passed for {sha} in run {run['id']}", flush=True)
                return True, active, failed
            print(f"Run {run['id']} lacks successful jobs: {sorted(missing)}", flush=True)
        failed += 1
    return False, active, failed


def verify(sha, wait):
    if not re.fullmatch("[0-9a-f]{40}", sha):
        raise ValueError("invalid release commit")
    # Both workflows share one deadline. The Actions step timeout also bounds a stalled API call.
    start = time.monotonic()
    pending = list(REQUIRED)
    while pending:
        if time.monotonic() - start >= BUDGET:
            raise ValueError(f"Timed out waiting for {pending} at {sha}")
        for workflow in pending.copy():
            try:
                passed, active, failed = check_run(workflow, sha)
            except subprocess.CalledProcessError:
                if not wait:
                    raise
                print(f"Retrying {workflow} after a GitHub API error", flush=True)
                continue
            if passed:
                pending.remove(workflow)
                continue
            print(f"{workflow} at {sha}: active={active} failed={failed}", flush=True)
            if not wait or (active == 0 and failed > 0):
                raise ValueError(f"No complete successful {workflow} run for {sha}")
            if active == 0 and time.monotonic() - start >= STARTUP_GRACE:
                raise ValueError(f"No matching {workflow} run for {sha} within startup grace")
        if pending:
            remaining = BUDGET - (time.monotonic() - start)
            if remaining > 0:
                time.sleep(min(INTERVAL, remaining))


if __name__ == "__main__":
    try:
        verify(os.environ["GITHUB_SHA"], wait=os.environ["PROMOTE_DRY_RUN_ID"] == "")
    except (ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"Release CI rejected: {error}")
