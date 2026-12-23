#!/usr/bin/env bash
# The repository-wide build passes its absolute output directory.
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-build}
mkdir -p "$out"
CXX=${CXX:-g++}
flags=(-std=c++17 -O2)

echo "Boolean cube"
for src in cube/experiments/*.cpp; do
    name=$(basename "$src" .cpp)
    printf '  %s\n' "$name"
    "$CXX" "${flags[@]}" -Icube/include -o "$out/$name" "$src" cube/src/helpers.cpp
done

echo "Constant-weight slices"
for name in larman_sweep larman_ncolors; do
    printf '  %s\n' "$name"
    "$CXX" "${flags[@]}" -Islices -o "$out/$name" "slices/$name.cpp"
done
printf '  %s\n' larman_perebor
"$CXX" "${flags[@]}" -Islices -pthread -o "$out/larman_perebor" \
    slices/larman_perebor.cpp slices/sat.cpp
