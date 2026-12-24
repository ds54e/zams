#!/bin/sh
set -eu
bundle="${ZAMS_OSDI_DIR:-}"
model="${bundle:-../../third_party/osdi}/osdi/psp103.osdi"
if [ ! -f "$model" ] && { [ -n "$bundle" ] || [ "${1:-}" = memcheck ]; }; then
    echo "Missing PSP103 model: $model" >&2
    exit 1
fi
memcheck() {
    valgrind --tool=memcheck --leak-check=full --show-leak-kinds=all \
        --errors-for-leak-kinds=all --error-exitcode=99 "$@"
}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
# Build the dependency-free, counter-enabled test fixture without nesting Cargo.
lib="$tmp/libzams_detmath.so"
"${RUSTC:-rustc}" --edition=2024 --crate-name zams_detmath --crate-type cdylib \
    -C opt-level=3 -C debuginfo=0 -C codegen-units=16 --cfg 'feature="call-counts"' src/lib.rs -o "$lib"
cc -std=c11 -O2 -shared -fPIC -fno-builtin tests/consumer.c -o "$tmp/consumer.osdi"
cc -std=c11 -O2 tests/loader.c -ldl -pthread -o "$tmp/loader"
unset LD_PRELOAD
"$tmp/loader" "$lib" "$tmp/consumer.osdi" 1 >"$tmp/single"
"$tmp/loader" "$lib" "$tmp/consumer.osdi" 20 >"$tmp/parallel"
cmp "$tmp/single" "$tmp/parallel"

if [ "${1:-}" = memcheck ]; then
    memcheck "$tmp/loader" "$lib" "$tmp/consumer.osdi" 2
fi

if [ -f "$model" ]; then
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
    # atan and log1p are BSIM4-only imports: don't require them for PSP103.
    if [ "${1:-}" = memcheck ]; then
        LD_PRELOAD="$lib" memcheck "$tmp/psp103" "$model"
    fi
fi
