#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: zams contributors
# Read-only Linux worker checks. Use --strict to gate a build.
set -uo pipefail
export LC_ALL=C

strict=0
if [[ ${1:-} == --strict ]]; then strict=1; shift; fi
if (( $# )); then echo "usage: $0 [--strict]" >&2; exit 2; fi

failed=0
problem() {
    echo "FAIL $*"
    failed=1
}

# Keep only version numbers, never the build date or paths from a tool banner.
versions=()
check_version() {
    local tool=$1 expected=$2 banner version
    shift 2
    if banner=$("$@" 2>/dev/null) && [[ $banner =~ ([0-9]+(\.[0-9]+)+) ]]; then
        version=${BASH_REMATCH[1]}
        versions+=("$tool=$version")
        if [[ -n $expected && $version != "$expected" ]]; then
            problem "$tool $version (need $expected)"
        fi
    else
        problem "$tool missing or unable to report its version"
    fi
}

check_version rustc 1.100.0 rustc --version
check_version clippy-driver "" clippy-driver --version
check_version iverilog "" iverilog -V
check_version cc "" "${CC:-cc}" -dumpfullversion -dumpversion

fst=$(dirname -- "${BASH_SOURCE[0]}")/../crates/zams-cli/tests/support/gtkwave/fstapi.c
if [[ -f $fst && -r $fst ]]; then
    echo "OK $fst"
else
    problem "missing $fst (vendored GTKWave FST sources)"
fi

tmp=${TMPDIR:-/tmp}
if scratch=$(mktemp -d -- "$tmp/zams-doctor.XXXXXXXX"); then
    trap 'rm -rf -- "${scratch:?}"' EXIT
    cat > "$scratch/zlib.c" <<'C'
#include <stdio.h>
#include <zlib.h>
int main(void) {
    puts(zlibVersion());
    return 0;
}
C
    if "${CC:-cc}" "$scratch/zlib.c" -o "$scratch/zlib" -lz 2>/dev/null; then
        check_version zlib "" "$scratch/zlib"
    else
        package=zlib-devel
        if grep -Eq '^(ID|ID_LIKE)=.*(debian|ubuntu)' /etc/os-release; then
            package=zlib1g-dev
        fi
        problem "cannot compile and link <zlib.h> with -lz (check $package)"
    fi
else
    problem "cannot create temporary zlib probe in $tmp"
fi

printf '%s\n' "${versions[@]}"
fingerprint=$(printf '%s\n' "${versions[@]}" | sha256sum) || exit 1
echo "fingerprint_sha256=${fingerprint%% *}"

check_disk() {
    local label=$1 path=$2 available
    # Cargo can create a new target directory. Measure its nearest existing parent.
    if [[ $label == CARGO_TARGET_DIR ]]; then
        while [[ ! -e $path ]]; do path=$(dirname -- "$path"); done
    fi
    if [[ ! -d $path ]] || ! available=$(df -B1 --output=avail -- "$path" | tail -n 1); then
        problem "cannot check $label ($2)"
        return
    fi
    echo "$label ($2) free=$((available / 1024**3)) GiB (need >= 20 GiB)"
    if (( available < 20 * 1024**3 )); then problem "low disk space on $label"; fi
}

if [[ -n ${CARGO_TARGET_DIR:-} ]]; then check_disk CARGO_TARGET_DIR "$CARGO_TARGET_DIR"; fi
check_disk TMPDIR "$tmp"
exit $((strict && failed))
