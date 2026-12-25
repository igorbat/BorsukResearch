#!/usr/bin/env bash
# root.sh NAME k m z SECONDS [options]: search for one root (k, m, z) of {-1,0,1}^8 with nine closed balls, TH threads (default 7).
# The certificate and the output go to work/t8/NAME. The same command continues an interrupted run. Prints the last status line.
set -uo pipefail
cd "$(dirname "$0")"
name=$1 k=$2 m=$3 z=$4 sec=$5
shift 5
d=../work/t8/$name
mkdir -p "$d"
opt=(order=max iso=7 maxorb=5e3 look=4 learn=3000 rpolish=0 rmin=1 ring=3000 ext=10 wb=16 kpow=1 prior=3 effort=0.05 tmin=0.001 tmax=2 slice=20
     pre=50 prepool=8 sfix=100 images=64 icap=3000 greedy=2 gsec=8 nodelog=1 gkids=8 plan=40 pdec=0.6 gpow=2.3 peach=0.002 cstart=500 cstock=5000
     cpre=0.1 ksub=20 cphase=1 cbal=0.2 kshare=0.3 kfirst=0.06 cuse=1000 "dict=dict/t8_k%k_closed.txt" "dict2=dict/h8_k%k_closed.txt" first=0)
./build/gtern8 "$d" 8 9 closed "${opt[@]}" k="$k" m="$m" z="$z" threads="${TH:-7}" maxsec="$sec" "$@" > "$d/out.txt" 2>&1
grep '|L|' "$d/out.txt" | tail -1 | cut -c1-400
