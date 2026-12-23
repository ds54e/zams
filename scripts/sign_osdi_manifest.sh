#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Run in the clean, verified OSDI archive directory.
set -euo pipefail

OSDI_GPG_PRIVATE_KEY=${OSDI_GPG_PRIVATE_KEY:-${RELEASE_GPG_PRIVATE_KEY:-}}
OSDI_GPG_PASSPHRASE=${OSDI_GPG_PASSPHRASE:-${RELEASE_GPG_PASSPHRASE:-}}
unset RELEASE_GPG_PRIVATE_KEY RELEASE_GPG_PASSPHRASE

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

here=$(cd -- "$(dirname -- "$0")" && pwd)
pin=${RELEASE_GPG_FINGERPRINT:-$(cat "$here/osdi-release.fingerprint")}
[[ "$pin" =~ ^[0-9A-F]{40}$ ]] || exit 1
GNUPGHOME=$(mktemp -d)
export GNUPGHOME
trap 'rm -rf -- "$GNUPGHOME"' EXIT
printf '%s\n' "$OSDI_GPG_PRIVATE_KEY" | gpg --batch --import
unset OSDI_GPG_PRIVATE_KEY
actual=$(gpg --batch --with-colons --list-secret-keys | awk -F: '$1=="sec"{primary=1} $1=="fpr" && primary {print $10;primary=0}')
if [[ "$actual" != "$pin" ]]; then
  echo "OSDI signing fingerprint mismatch" >&2
  exit 1
fi
printf '%s\n' "${OSDI_GPG_PASSPHRASE:-}" | gpg --batch --pinentry-mode loopback \
  --passphrase-fd 0 --local-user "$pin!" --armor --detach-sign -o "$GNUPGHOME/signature" SHA256SUMS
# Verify against a public-only keyring independent of the signing key.
ring="$GNUPGHOME/release.gpg"
if [[ -n "${RELEASE_GPG_PUBLIC_KEY:-}" ]]; then
  if [[ -f "$RELEASE_GPG_PUBLIC_KEY" ]]; then
    gpg --batch --dearmor -o "$ring" "$RELEASE_GPG_PUBLIC_KEY"
  else
    printf '%s\n' "$RELEASE_GPG_PUBLIC_KEY" | gpg --batch --dearmor -o "$ring"
  fi
else
  python3 -c 'import sys; sys.stdout.buffer.write(bytes.fromhex(sys.stdin.read()))' \
    < "$here/osdi-release.gpg.hex" > "$ring"
fi
gpgv --keyring "$ring" --status-fd 1 "$GNUPGHOME/signature" SHA256SUMS |
  grep -F "[GNUPG:] VALIDSIG $pin "
mv "$GNUPGHOME/signature" SHA256SUMS.asc
