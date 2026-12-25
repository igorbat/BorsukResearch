#!/usr/bin/env bash
# Run from any directory. The complete archive includes the parity certificate.
# In the smaller Git distribution, --without-parity selects the bundled checks.
set -euo pipefail
cd "$(dirname "$0")"
jobs=${1:-4}
mode=${2:-full}
if ! [[ $jobs =~ ^[1-9][0-9]*$ && ($mode = full || $mode = --without-parity) && $# -le 2 ]]; then
    echo 'Usage: ./check_v2.sh [jobs [--without-parity]]' >&2
    exit 2
fi
archive=certs/open_n10_k7.tar.xz
input=work/open_n10_k7
if [[ $mode = full && ! -s $archive && ! -s $input/joint.split ]]; then
    echo "Missing $archive. See README.md for regeneration or use ./check_v2.sh $jobs --without-parity." >&2
    exit 2
fi
python3 -I -B triples/check_v2.py
python3 -I -B triples/check_fifteen.py
./check.sh "$jobs"
if [[ $mode = --without-parity ]]; then
    echo 'BUNDLED V2 CHECKS PASSED (Boolean n=10, k=7 excluded)'
    exit 0
fi
mkdir -p work/v2-parity
if [[ -s $archive ]]; then
    tar -xJf "$archive" -C work/v2-parity
else
    # Avoid changing files produced by the original search.
    mkdir -p work/v2-parity/open_n10_k7
    cp "$input"/*.fam "$input"/*.cert "$input"/joint.split work/v2-parity/open_n10_k7/
fi
"${CXX:-c++}" -std=c++17 -O3 -pthread cubes/check_sub.cpp -o work/v2-parity/check_sub
CHECK=../work/v2-parity/check_sub cubes/parity.sh check ../work/v2-parity/open_n10_k7 10 7 5 6 11 "$jobs" | tee work/v2-parity/check.log
[[ $(tail -1 work/v2-parity/check.log) = 'PROVED: 11 open balls cover every V in {0,1}^10 of Hamming diameter 7' ]]
echo 'ALL V2 CHECKS PASSED'
