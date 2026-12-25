#!/usr/bin/env bash
# Keep the original repository-wide build/ layout for existing run commands.
set -euo pipefail
cd "$(dirname "$0")"

./boolean/build.sh "$PWD/build"
./ternary/build.sh "$PWD/build"
./grunbaum/build.sh "$PWD/build"
