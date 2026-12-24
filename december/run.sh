#!/usr/bin/env bash
# Linux. Only run with the complete official monthly archive.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
archive="$(realpath "$1")"
[[ "$(basename "$archive")" == lichess_db_standard_rated_2026-12.pgn.zst ]]
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
mkdir -p out input/2026-12 packed "$root/build"
sha256sum "$archive" | cut -d' ' -f1 > "$root/build/december-archive.sha256"
g++ -O3 -std=c++17 "$root/december/parse.cpp" -o parse
zstd -dc "$archive" | ./parse out
gzip -c out/extended_hist.csv > input/2026-12/merged.gz
python "$root/data/provenance/reduce.py" 2026-12
cp packed/2026-12.npz out/control_counts.csv out/counts.csv "$root/build/"
python "$root/december/score.py" 2026-12 packed/2026-12.npz
