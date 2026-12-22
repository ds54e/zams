# Security policy

## Report a concern privately

Use [Report a vulnerability](https://github.com/ds54e/zams/security/advisories/new)
when available. If the form is unavailable, ask a maintainer for a private
contact channel without posting details. Keep sensitive reports, sample files
and logs out of public issues and pull requests.

Include the affected release or commit, platform, command, observed impact
and a minimal reproducer you can share. Identify any external compiler,
simulator or model involved. Remove credentials, customer data, private paths
and restricted PDK content. Please coordinate disclosure with the maintainers.

## Trusted inputs

Treat a deck and its includes as a single input. A deck can select native
libraries through `pre_osdi`. OSDI libraries run in the simulator process,
and PDK installation loads code to inspect the model interface. Co-simulation
can also start external programs and load VPI modules.

Use trusted tools, model bundles and cache directories. Review dependencies
before running a contributed example. Keep unreviewed inputs in an isolated
environment without credentials or access to sensitive design files.
[Input hashes](docs/benchmarks.md#published-evidence) help identify the files used in a run.
A matching hash alone cannot establish that native code is safe to load.
