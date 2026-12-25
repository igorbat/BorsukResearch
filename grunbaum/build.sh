#!/usr/bin/env bash
# The repository-wide build passes its absolute output directory. By default the programs go to cubes/build/,
# where the scripts in cubes/ look for them.
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-cubes/build}
mkdir -p "$out"
CXX=${CXX:-g++}
arch=-march=native
case "$(uname -m)" in arm64|aarch64) arm=1; arch=-mcpu=native ;; *) arm=0 ;; esac
flags=(-std=c++17 -O3 "$arch" -pthread)

pids=()
compile() {  # name, source, options
    printf '  %s\n' "$1"
    "$CXX" "${flags[@]}" "${@:3}" -o "$out/$1" "$2" &
    pids+=($!)
}
finish() {
    for pid in "${pids[@]}"; do wait "$pid"; done
    pids=()
}

echo "Grünbaum's problem, verifiers and triples"
compile check_sub cubes/check_sub.cpp
compile check_tern cubes/check_tern.cpp
compile ball_types cubes/ball_types.cpp
compile lcover triples/lcover.cpp
finish

echo "Grünbaum's problem, search"
if [ $arm = 0 ]; then
    echo "  gbool and gtern use NEON instructions and are built on ARM processors only"
    exit 0
fi
compile gbool cubes/gbool.cpp -DMAXV=1024       # {0,1}^n, n <= 10
compile gbool11 cubes/gbool.cpp -DMAXV=2048     # {0,1}^11
compile gtern cubes/gtern.cpp -DMAXV=1024       # {-1,0,1}^n, n <= 6
compile gtern7 cubes/gtern.cpp -DMAXV=2240      # {-1,0,1}^7
compile gtern8 cubes/gtern.cpp -DMAXV=6561      # {-1,0,1}^8
finish
