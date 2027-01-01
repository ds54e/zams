#!/bin/sh
# For tests that stop before compilation or supply their own VPI peer.
case "$1" in
  -V) echo 'xezim version 0.12.0' ;;
  --no-cache) echo 'zams-rtl fc 08 04 f0' ;;
  *) exit 42 ;;
esac
