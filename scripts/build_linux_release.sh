#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Run in the native manylinux_2_28 image. Keep the GNU target and dynamic libc.
set -euo pipefail

test "$(getconf GNU_LIBC_VERSION)" = "glibc 2.28"
test "$(uname -m)" = "${ARCH:?}"
export PATH="/opt/python/cp311-cp311/bin:$HOME/.cargo/bin:$PATH"
install_rust() {
  curl -fsSL --retry 3 https://sh.rustup.rs | sh -s -- -y --profile minimal \
    --default-host "$ARCH-unknown-linux-gnu" --default-toolchain "$1" --no-modify-path
  # Capture the compiler inside the container for the host-side packager.
  rustc +"$1" -Vv > rustc-version.txt
}

case "$1" in
  cli)
    install_rust 1.100.0
    cargo +1.100.0 build --release --locked -p zams-cli --bin zams --bin zams-bench
    scripts/check_glibc_max.py target/release/zams target/release/zams-bench

    # Exercise the released CLI's actual OSDI loader without external model inputs.
    cc -std=c11 -shared -fPIC -DVERSION_04 crates/zams-osdi/tests/osdi_mock/mock_resistor.c \
      -lm -o target/release/resistor.osdi
    scripts/check_glibc_max.py target/release/resistor.osdi
    ;;
  cosim-veryl)
    install_rust 1.100.0
    cargo +1.100.0 build --release --locked --manifest-path tools/zams-cosim-veryl/Cargo.toml --bin veryl-cosim
    scripts/check_glibc_max.py tools/zams-cosim-veryl/target/release/veryl-cosim
    ;;
  cosim-xezim)
    install_rust 1.100.0
    dnf -y install jq
    export CARGO_PROFILE_RELEASE_DEBUG=0
    RUNNER_TEMP=$(mktemp -d)
    export RUNNER_TEMP
    tools/zams-cosim-xezim/build.sh
    scripts/check_glibc_max.py "$RUNNER_TEMP/zams-xezim"
    install -Dm755 "$RUNNER_TEMP/zams-xezim" target/release/zams-xezim
    install -Dm644 "$RUNNER_TEMP/xezim-src/LICENSE" target/release/xezim-LICENSE
    ;;
  cosim-celox)
    install_rust 1.100.1
    cargo +1.100.1 build --release --locked --manifest-path tools/zams-cosim-celox/Cargo.toml --bin celox-cosim
    scripts/check_glibc_max.py tools/zams-cosim-celox/target/release/celox-cosim
    ;;
  *) echo "Expected cli, cosim-veryl, cosim-celox or cosim-xezim" >&2; exit 2 ;;
esac
