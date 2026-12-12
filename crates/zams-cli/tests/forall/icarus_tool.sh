#!/bin/sh
# Report which runtime was selected, then run the installed Icarus tools.
set -eu
export PATH="$ICARUS_TOOL_PATH"
case "$0" in
    */vvp) printf '%s\n' "$0" >&2; exec vvp "$@" ;;
    *) exec iverilog "$@" ;;
esac
