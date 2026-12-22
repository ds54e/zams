#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
# Only the explicit mutation gate requires every model and card.
set -eu
cd "$(dirname "$0")/../../.."
case "${1-}" in
    --teeth) set -- --ignored --exact certify_all_mutations ;;
    "") set -- ;;
    *) echo "usage: $0 [--teeth]" >&2; exit 2 ;;
esac
exec cargo test -p zams-cli --test v016_hbt_cert -- --nocapture "$@"
