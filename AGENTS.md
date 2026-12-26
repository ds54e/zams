# Working on Zams

- Start with [llms.txt](llms.txt) for usage. Run `zams <cmd> --help` first. Offline, read the matching [help section](docs/cli-help.txt).
- Read [CONTRIBUTING.md](CONTRIBUTING.md) for development and test commands.
- Run `./scripts/check_docs.sh` for static checks. Set `ZAMS_BIN` to a matching release binary to exercise the examples too.
- Never edit sealed `docs/status.*`, `docs/timings.json` or `docs/subsystems.*`.
