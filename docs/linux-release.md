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
Debian 12 and AlmaLinux 9 for each architecture. Only the smoke jobs receive
the separately built test library.

## Build OSDI review archives

Dispatch [OSDI packaging](../.github/workflows/osdi-archive.yml) with the
version and a successful, trusted, same-repository source run ID. Review
the run and model redistribution terms first. Supply two artifacts named
`osdi-inputs-linux-x86_64` and `osdi-inputs-linux-aarch64`. Each needs
the following files at its root, with the indicated subdirectories.

| Input | Purpose |
| --- | --- |
| `tarballs/ngspice-47.tar.gz` | Pinned Berkeley BSIM4 sources. The workflow supplies the checked-in ABI header. |
| `ihp_sg13g2/psp103/` | Complete PSP103 tree from the [base toolchain](pdk.md#base-toolchain), including every [pinned file](../scripts/osdi-inputs.sha256) in this directory. |
| `bsim3v3/bsim3v3.va` | Reviewed BSIM3v3 source with its relative includes. Supply this separately from the base toolchain. |
| `bin/openvaf-r` | Native OpenVAF-Reloaded with the Ubuntu 24.04 LLVM 18 runtime. The x86_64 executable must match the repository pin. Set repository variable `OSDI_OPENVAF_AARCH64_SHA256` to the independently reviewed lowercase SHA-256 of the native ARM executable. |
| `LICENSE` and `NOTICE` | Combined model terms including BSIM3v3, exact source and compiler revisions, attributions and Si2 CMC notice. |

The archive job compiles C BSIM4 with baseline CPU flags in manylinux_2_28.
The newer OpenVAF compiler runs on Ubuntu 24.04 with `--target_cpu generic`
for both Verilog-A models. Only freshly compiled libraries enter staging.
All three must pass the glibc, machine and ISA checks before the job compares
two independent packagings of the same files.

## Verify the result

Each artifact contains the tarball, its `.sha256` receipt, the embedded
per-file `manifest.json` as a separate file, and `SHA256SUMS` covering all
three. Configure the ASCII-armored `OSDI_GPG_PRIVATE_KEY` secret and, for
an encrypted key, `OSDI_GPG_PASSPHRASE`. With a key, signing and verification
must succeed. Without one, only unsigned review runs are allowed. Select
`release_signed` to require a verified detached signature before upload.

Download one artifact into `dist/`. For a signed release, use a keyring
containing the independently verified release public key. From the checkout run

```sh
cd dist
gpg --verify SHA256SUMS.asc SHA256SUMS
sha256sum --check --strict SHA256SUMS
python3 ../scripts/build_osdi_archive.py --check-bundle zams-osdi-bundle-*.tar.gz
```

For unsigned review, omit the GPG command and compare the archive digest
with a trusted source before loading any native code.
