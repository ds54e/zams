#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
umask 077
export LC_ALL=C TZ=UTC SOURCE_DATE_EPOCH=0
exec python3 -B "$(dirname "$0")/build.py" "$@"
