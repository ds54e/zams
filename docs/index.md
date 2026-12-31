# Zams v0.75.0

Start with the [installation guide](cli.md). Check that `zams --version` prints
`zams 0.75.0`, then run `zams demo` for a voltage divider and an RC transient.

## Using this release

- Set a lower flicker corner with `--noise-fmin` in a [transient simulation](netlists.md).
- [Inspect a failed solve](cli.md#inspect-a-failed-solve) and resume from the last accepted step.
- Run `zams study mc --help` for campaign sharding and merge options, or read the [offline command reference](cli-help.txt).

See the [release notes](../.github/release-notes/v0.75.0.md) for accuracy measurements and checkpoint compatibility.
Browse the [full guide index](README.md) for all analyses and data formats.
