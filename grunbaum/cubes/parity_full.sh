#!/bin/bash
# parity_full.sh DIR N K CB CA DICT SECB SECJ SECA [SUBB SUBA LIM]: the whole parity proof, one piece after the other (parity.sh, verify_parity.py).
# SECB, SECJ, SECA: time limits in seconds for each root of claim B, for claim J, for each type of claim A. SUBB, SUBA: |S| from which whole subtrees are tried,
# LIM: seconds for one subtree before it is divided. A piece that reaches its limit is reported and the next one starts; a piece that dies or DIR/STOP ends the script,
# nothing is started again by itself. The same command continues: all finished nodes are in DIR. DIR is given relative to this folder. Diary: DIR/full.log.
cd "$(dirname "$0")" || exit 2
D=$1; n=$2; k=$3; CB=$4; CA=$5; DI=$6; SB=$7; SJ=$8; SA=$9; ub=${10:-7}; ua=${11:-6}; lim=${12:-10}
mkdir -p "$D"; rm -f "$D/STOP"
[ -x "$D/prog" ] || cp "build/${BIN:-gbool}" "$D/prog"   # private copy: a new build never touches a live run
P="../$D/prog"; bad=0
caffeinate -i -w $$ 2>/dev/null &   # does nothing inside a sandbox; sleep only suspends the run, all limits count the time awake
say() { echo "$(date '+%F %T') $*" >> "$D/full.log"; }
piece() {  # name, log file, what the last line must contain, command
  local name=$1 log=$2 want=$3 t=$SECONDS r e; shift 3
  say "start $name"; "$@"; r=$?
  e=$(grep -v '^$' "$log" | tail -1 | cut -c1-260)
  say "end $name: exit $r, $((SECONDS-t)) s; $e"
  [ -f "$D/STOP" ] && { say "ended by STOP"; exit 1; }
  echo "$e" | grep -q "$want" && return
  if [ $r != 0 ] || ! echo "$e" | grep -q "STOPPED\|NOT CLOSED\|not closed\|left"; then say "the program died: $name"; exit 1; fi
  bad=1; say "NOT CLOSED within its limit: $name"
}
for ((m=2;m<k;m+=2)); do piece "B$m" "$D/m$m.log" "ALL PROCESSED ROOTS CLOSED" ./parity.sh b $P $D $n $k $CB $m $DI $SB "subat=$ub sublim=$lim"; done
piece J "$D/joint.log" " 0 not closed, 0 left" ./parity.sh j $P $D $n $k $((CB+CA)) $CB $DI $SJ "sublim=600"
for ((t=0;t<=(k+1)/2;t++)); do piece "A$t" "$D/o$t.log" "ALL PROCESSED ROOTS CLOSED" ./parity.sh a $P $D $n $k $CA $t $DI $SA "subat=$ua sublim=$lim"; done
piece E "$D/except.log" " 0 not closed, 0 left" ./parity.sh e $P $D $n $k $CA $CB $DI $SJ "sublim=600"
[ $bad = 0 ] || { say "ALL PIECES RUN, NOT ALL CLOSED"; exit 1; }
say "start check"; ./parity.sh check $D $n $k $CB $CA $((CB+CA)) 7 > "$D/check.log" 2>&1; say "end check: $(tail -1 "$D/check.log")"
