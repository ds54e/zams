#!/bin/sh
set -eu
strict="${ZAMS_AUDIT_PRELOAD:-0}"
check_memory=0
for arg in "$@"; do
    case "$arg" in
        --strict) strict=1 ;;
        memcheck) check_memory=1 ;;
        *) echo "Usage: $0 [--strict] [memcheck]" >&2; exit 2 ;;
    esac
done

bundle="${ZAMS_OSDI_DIR:-}"
models="${bundle:-../../third_party/osdi}/osdi"
model="$models/psp103.osdi"
if [ "$strict" = 1 ]; then
    missing=0
    for name in psp103.osdi bsim4_ecl.osdi; do
        if [ ! -f "$models/$name" ]; then
            echo "Missing required model: $models/$name" >&2
            missing=1
        fi
    done
    [ "$missing" = 0 ] || exit 1
elif [ ! -f "$model" ] && { [ -n "$bundle" ] || [ "$check_memory" = 1 ]; }; then
    echo "Missing PSP103 model: $model" >&2
    exit 1
fi
memcheck() {
    valgrind --tool=memcheck --leak-check=full --show-leak-kinds=all \
        --errors-for-leak-kinds=all --error-exitcode=99 "$@"
}
tmp=$(mktemp -d)
trap 'rm -f -- "${tmp:?}/"*; rmdir -- "$tmp"' EXIT
# Build the dependency-free, counter-enabled test fixture without nesting Cargo.
lib="$tmp/libzams_detmath.so"
"${RUSTC:-rustc}" --edition=2024 --crate-name zams_detmath --crate-type cdylib \
    -C opt-level=3 -C debuginfo=0 -C codegen-units=16 --cfg 'feature="call-counts"' src/lib.rs -o "$lib"
cc -std=c11 -O2 -shared -fPIC -fno-builtin tests/consumer.c -o "$tmp/consumer.osdi"
cc -std=c11 -O2 tests/loader.c -ldl -pthread -o "$tmp/loader"
unset LD_PRELOAD
if [ "$strict" = 1 ]; then
    echo "Checking fixture: $tmp/consumer.osdi"
fi
# The planted definition wins only when the interposer is absent.
control=$("$tmp/loader" --plant "$tmp/consumer.osdi")
interposed=$(LD_PRELOAD="$lib" "$tmp/loader" --plant "$tmp/consumer.osdi")
test "$control" = 1234 && test "$interposed" = 0 || {
    echo "Unexpected asinh bindings: control=$control interposed=$interposed" >&2
    exit 1
}
echo "planted asinh(0): control=$control interposed=$interposed"
"$tmp/loader" "$lib" "$tmp/consumer.osdi" 1 >"$tmp/single"
for workers in 4 8 20; do
    "$tmp/loader" "$lib" "$tmp/consumer.osdi" "$workers" >"$tmp/parallel"
    cmp "$tmp/single" "$tmp/parallel"
done

if [ "$check_memory" = 1 ]; then
    memcheck "$tmp/loader" "$lib" "$tmp/consumer.osdi" 2
fi

if [ -f "$model" ]; then
    if [ "$strict" = 1 ]; then
        echo "Checking runtime bindings: $model"
    fi
    # Keep libm in the host's startup scope, as in a simulator linked against libm.
    cc -std=c11 -O2 -Wall -Wextra -Werror -I../zams-osdi/tests/osdi_mock \
        tests/psp103.c -ldl -Wl,--no-as-needed -lm -o "$tmp/psp103"
    LD_PRELOAD="$lib" LD_DEBUG=bindings "$tmp/psp103" "$model" 2>"$tmp/bindings" || {
        tail -20 "$tmp/bindings" >&2
        exit 1
    }
    for name in exp exp2 floor log pow; do
        if ! grep -F "binding file $model [0] to $lib [0]: normal symbol \`$name'" "$tmp/bindings" >/dev/null; then
            echo "Missing PSP103 binding for $name" >&2
            exit 1
        fi
    done
    # Compare against the platform's exported libm set, retaining versioned
    # imports (e.g. BSIM4 ECL) after stripping their ELF version suffixes.
    export LC_ALL=C
    symbols() {
        nm -D "$1" "$2" >"$tmp/nm"
        awk 'NF { sub(/@.*/, "", $NF); print $NF }' "$tmp/nm" | sort -u
    }
    symbols --defined-only "$(cc -print-file-name=libm.so.6)" >"$tmp/math"
    symbols --defined-only "$lib" >"$tmp/exports"
    for file in "$models"/*.osdi; do
        if [ "$strict" = 1 ]; then
            echo "Checking math imports: $file"
        fi
        symbols --undefined-only "$file" >"$tmp/imports"
        comm -12 "$tmp/math" "$tmp/imports" >"$tmp/required"
        if [ "$strict" = 1 ]; then
            echo "  libm symbols: $(paste -sd ' ' "$tmp/required")"
        fi
        comm -23 "$tmp/required" "$tmp/exports" >"$tmp/missing"
        if [ -s "$tmp/missing" ]; then
            echo "Missing math exports for $file" >&2
            cat "$tmp/missing" >&2
            exit 1
        fi
    done
    if [ "$check_memory" = 1 ]; then
        LD_PRELOAD="$lib" memcheck "$tmp/psp103" "$model"
    fi
fi
