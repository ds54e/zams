#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Run in the clean, verified OSDI archive directory.
set -euo pipefail

case "${RELEASE_SIGNED:?expected true or false}" in
  true) : "${OSDI_GPG_PRIVATE_KEY:?release-signed mode requires OSDI_GPG_PRIVATE_KEY}" ;;
  false)
    if [[ -z "${OSDI_GPG_PRIVATE_KEY:-}" ]]; then
      echo "No signing key configured. Producing an unsigned review bundle."
      exit 0
    fi
    ;;
  *) echo "Invalid RELEASE_SIGNED mode" >&2; exit 2 ;;
esac

GNUPGHOME=$(mktemp -d)
export GNUPGHOME
trap 'rm -rf -- "$GNUPGHOME"' EXIT
printf '%s\n' "$OSDI_GPG_PRIVATE_KEY" | gpg --batch --import
unset OSDI_GPG_PRIVATE_KEY
printf '%s\n' "${OSDI_GPG_PASSPHRASE:-}" | gpg --batch --pinentry-mode loopback \
  --passphrase-fd 0 --armor --detach-sign SHA256SUMS
gpg --batch --verify SHA256SUMS.asc SHA256SUMS
