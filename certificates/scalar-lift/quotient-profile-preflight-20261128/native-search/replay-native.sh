#!/bin/sh
# Compile a saved native variant and pass its documented CLI arguments unchanged.
set -eu
if [ "$#" -lt 2 ]; then
  echo 'Usage: replay-native.sh SOURCE.cpp [native arguments...]' >&2
  exit 2
fi
replay_source=$1
shift
replay_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
case "$replay_source" in
  search-v1.cpp|search.cpp|search_full.cpp|search_dedup.cpp|search_twisted.cpp|search_union.cpp|actual_join_probe.cpp) ;;
  *) echo 'Unknown saved native variant' >&2; exit 2 ;;
esac
replay_build=$(mktemp -d "${TMPDIR:-/tmp}/qr-c6-replay.XXXXXX")
trap 'rm -rf "$replay_build"' EXIT HUP INT TERM
"${CXX:-c++}" -O3 -std=c++17 "$replay_dir/$replay_source" -o "$replay_build/search"
"$replay_build/search" "$@"
