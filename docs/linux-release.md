# Linux release verification

The [tag workflow](../.github/workflows/release.yml) builds on native x86_64
and AArch64 runners. The [Linux build script](../scripts/build_linux_release.sh)
runs inside the matching AlmaLinux 8 manylinux_2_28 container. It uses GNU
Rust 1.100.0 for the CLI, Veryl and Xezim and 1.100.1 for Celox.

The [ELF check](../scripts/check_glibc_max.py) reads GNU `readelf` output
without executing the files. Pass every binary and shared object explicitly.
Executables need the architecture's glibc interpreter and versioned libc.
An OpenVAF shared object can resolve symbols from its host without any version
requirements. Both kinds must be dynamic and require at most GLIBC_2.28.

```sh
scripts/check_glibc_max.py target/release/zams staged/*.osdi
python3 -m unittest scripts/tests/test_check_glibc_max.py scripts/tests/test_sign_osdi_manifest.py
```

Publication requires the archived CLI to report the release version, run
the demo and load an OSDI resistor with `pdk inspect` on Ubuntu 22.04,
Debian 12 and AlmaLinux 8 and 9 for each architecture. Only the smoke jobs receive
the separately built test library.

## Build OSDI review archives

[OSDI packaging](../.github/workflows/osdi-archive.yml) takes a trusted
same-repository run ID and the checkout version prefixed with `v`.
Supply one `osdi-inputs-TARGET` artifact for each [target](pdk.md).
Each needs the pinned ngspice-47 tarball, PSP103 tree, reviewed BSIM3v3
source with includes, native OpenVAF-R, LICENSE and NOTICE. The workflow
supplies the ABI header. See [input paths](../scripts/osdi_release.py).
For [OpenVAF v24.0.2mob](https://github.com/OpenVAF/OpenVAF-Reloaded/releases/tag/v24.0.2mob)
keep the macOS ARM64 `bin/` and `lib/` layout. Place the Windows UCRT
executable and its DLLs together under `bin/`. The Linux ARM64 compiler,
BSIM3v3 tree, LICENSE and NOTICE still need approved pins.

Release preparation is incomplete. Review source revisions, model terms
and redistribution rights. Compare `python3 scripts/osdi_release.py review
inputs TARGET` with independently obtained hashes and add approved values
to [the release pins](../scripts/osdi-release-inputs.sha256). Builders reject any
unlisted file. Two fresh machines compile each target. A separate job
compares normalized libraries and notices byte for byte by SHA-256 before
packaging. Review artifacts end in `-unsigned`.

## Verify the result

The checked-in [fingerprint](../scripts/osdi-release.fingerprint) and
[public keyring](../scripts/osdi-release.gpg.hex) are verification fixtures.
No prebuilt OSDI bundles accompany this release. The archive workflow
produces unsigned review artifacts only. Before distributing signed models,
replace the fixture pins with the approved fingerprint and public keyring,
update the signature fixtures and rebuild the CLI.

CLI and runner checksums are unsigned for this release. Once
`keys/zams-release.asc` is tracked, publication requires a matching
`RELEASE_GPG_FINGERPRINT` and `RELEASE_GPG_PRIVATE_KEY`, plus
`RELEASE_GPG_PASSPHRASE` for an encrypted key.
