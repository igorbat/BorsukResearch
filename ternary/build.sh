#!/usr/bin/env bash
# The repository-wide build passes its absolute output directory.
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-build}
mkdir -p "$out"
CXX=${CXX:-g++}
flags=(-std=c++17 -O2)

echo "Ternary cube, sequential enumeration"
for src in seq/experiments/*.cpp; do
    name=$(basename "$src" .cpp)
    printf '  %s\n' "$name"
    "$CXX" "${flags[@]}" -o "$out/$name" "$src" seq/sat.cpp
done

echo "Ternary cube, cube-and-conquer"
printf '  %s\n' hell_driver
"$CXX" "${flags[@]}" -pthread -o "$out/hell_driver" \
    cnc/experiments/hell_driver.cpp cnc/sat.cpp
