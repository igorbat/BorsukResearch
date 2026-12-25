#!/usr/bin/env bash
# Unpack the certificates into work/ and check every statement of the paper that they prove. The case k = 7 of open balls in
# {0,1}^10 is not among them, see README.md. Needs Python 3.10 or later, numpy for the large trees.
# usage: ./check.sh [jobs]      jobs = number of processes for the large trees (default 4)
set -uo pipefail
cd "$(dirname "$0")"
jobs=${1:-4}
good=1
mkdir -p work
for a in small open_n9 closed_n11 tern7_open; do tar -xJf "certs/$a.tar.xz" -C work || exit 2; done

check() {  # the last line of a verifier must begin with PROVED
    local last
    last=$("$@" 2>&1 | tail -1)
    printf '%s\n' "$last"
    [[ $last == PROVED* ]] || good=0
}

for n in 1 2 3 4 5 6 7 8; do check python3 -I cubes/verify_tree.py work/open_n$n $n $((n + 1)) open; done
for n in 1 2 3 4 5 6 7 8 9; do check python3 -I cubes/verify_tree.py work/closed_n$n $n $((n + 1)) closed; done
for n in 1 2 3 4 5 6; do
    for kind in open closed; do check python3 -I cubes/verify_tern.py work/tern${n}_$kind $n $((n + 1)) $kind; done
done
check python3 cubes/verify_iso.py work/open_n10 10 11 open 1 6 bool jobs="$jobs"
check python3 cubes/verify_iso.py work/open_n10 10 11 open 8 10 bool jobs="$jobs"
check python3 cubes/verify_iso.py work/closed_n10 10 11 closed bool jobs="$jobs"
check python3 cubes/verify_iso.py work/open_n9 9 10 open bool jobs="$jobs"
check python3 cubes/verify_iso.py work/closed_n11 11 12 closed bool jobs="$jobs"
check python3 cubes/verify_iso.py work/tern7_open 7 8 open jobs="$jobs"
check python3 -I triples/check_layer.py triples/n14_w3_open.json
check python3 -I triples/check_layer.py triples/n15_w3_closed.json
last=$(python3 -I triples/covers.py | tail -1)
printf 'triples/covers.json: %s\n' "$last"
[ "$last" = "ALL COVERS OK" ] || good=0

if [ $good = 1 ]; then echo "ALL CHECKS PASSED"; else echo "SOME CHECKS FAILED"; exit 1; fi
