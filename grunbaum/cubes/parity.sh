#!/bin/bash
# The parity proof (see verify_parity.py): runs of the engine for the claims B, J and A, and the verification.
# parity.sh b BIN DIR N K C M DICT SECONDS "options"        root M (2, 4, ..., K-1) of claim B
# parity.sh a BIN DIR N K C T DICT SECONDS "options"        root of type T of claim A
# parity.sh j BIN DIR N K C CB DICT SECONDS "options" [NAME]    claim J for the special sets found so far; the set NAME is divided into cases first
# parity.sh e BIN DIR N K CA CB DICT SECONDS "options"      the sets that claim A leaves over: covers without one point, claim W
# parity.sh check DIR N K CB CA C THREADS                   everything in DIR
# A run that was stopped is continued by the same command: DIR holds the finished nodes.
cd "$(dirname "$0")"
sub="uglue=3 ukeep=2000 umore=300 udeep=1 uphase=2 utop=115 dump=14"
quick="uafter=0 ulazy=1 ustarts=4 ucalm=4 ucare=0.3 ubig=1 uquick=2 umax=1 usplit=0 ualpha=0.1 pairs=80 trip=0.3"
strong="uafter=100 ulazy=0 ustarts=4 ucalm=15 umoves=100 upmoves=100 usplit=100 umax=1"
top="iso=5 full=1 nomax=1 maxorb=1.3e5 look=4 learn=3000 rmin=1 rmax=30 rpolish=0 ring=3000 wb=20 prepool=8 ext=10 pre=100 tmin=0.001 tmax=0.01 effort=0.07 kpow=1.5"
case $1 in
b) mkdir -p $3; iso=5; [ $7 = $(($5-1)) ] && iso=7  # the root with the group of all isometries: isomorph rejection up to level 7
   ./build/$2 $3 $4 $6 open k=$5 m=$7 dict=$8 maxsec=$9 threads=7 $top iso=$iso $sub $quick half=1 slack=1 fam=8 uslack=1 ${10} >> $3/m$7.log 2>&1 ;;
a) mkdir -p $3; ./build/$2 $3 $4 $6 open k=$5 m=$5 claim=3 ty=$7 dict=$8 maxsec=$9 threads=7 $top iso=7 $sub $quick ucare=0 uslack=0 ${10} >> $3/o$7.log 2>&1 ;;
j) python3 split_joint.py $3 $4 ${11} >> $3/joint.log || exit 1
   ./build/$2 $3 $4 $6 open k=$5 c1=$7 cores=$3/special.txt dict=$8 jsec=$9 threads=7 nomax=1 maxorb=1.3e5 $sub $strong uslack=0 ${10} >> $3/joint.log 2>&1 ;;
e) python3 exceptions.py $3 $4 $5 $6 >> $3/except.log || exit 1
   [ -s $3/whole.txt ] || { echo "claim W: nothing to do, 0 not closed, 0 left" >> $3/except.log; exit 0; }
   ./build/$2 $3 $4 $(($6+$7)) open k=$5 c1=$7 cores=$3/whole.txt dict=$8 jsec=$9 threads=7 nomax=1 maxorb=1.3e5 $sub $strong uslack=0 ${10} >> $3/except.log 2>&1 ;;
check)
  d=$2; n=$3; k=$4; good=1; th=$8; CS=${CHECK:-./build/check_sub}
  # the counts that the argument at the top of verify_parity.py needs: 5 + 5 + 1 and 5 + 6 balls
  [ $7 -ge $((2*$5+1)) ] && [ $7 -ge $(($5+$6)) ] && [ $((k%2)) = 1 ] || { echo "the numbers of balls do not fit"; good=0; }
  one() {  # root, options of check_sub, type
    [ -s $d/$1.leaves ] || { : > $d/$1.check; return; }
    [ -f $d/$1.fam ] || : > $d/$1.fam
    $CS $n $k $2 $d/$1.leaves $d/$1.fam max=1 $3 threads=$th > $d/$1.check
    tail -1 $d/$1.check | grep -q "^ALL OK" || good=0
    echo "$1: $(tail -2 $d/$1.check | tr '\n' ' ')"
  }
  python3 verify_parity.py $d B $n $k $5 | tee $d/check_B; tail -1 $d/check_B | grep -q "^UPPER TREES OK" || good=0
  for ((m=2;m<k;m+=2)); do one n${n}_k${k}_m${m}_h "$5 open 1" "$([ $m = $((k-1)) ] || echo fix=1)"; done
  python3 verify_parity.py $d J $n $k || good=0
  if [ -s $d/joint.leaves ]; then
    $CS $n $k $7 open 0 $d/joint.leaves $d/cores.fam max=1 joint=$5 threads=$8 > $d/joint.check; tail -1 $d/joint.check | grep -q "^ALL OK" || good=0
    echo "claim J: $(tail -2 $d/joint.check | tr '\n' ' ')"
  fi
  python3 verify_parity.py $d A $n $k $6 | tee $d/check_A; tail -1 $d/check_A | grep -q "^UPPER TREES OK" || good=0
  for ((t=0;t<=(k+1)/2;t++)); do [ -f $d/n${n}_k${k}_o$t.leaves ] && one n${n}_k${k}_o$t "$6 open 0" "type=$t fix=1"; done
  python3 verify_parity.py $d X $n $k $6 $5 | tee $d/check_X; tail -1 $d/check_X | grep -q "^EXCEPTIONS OK" || good=0
  if [ -s $d/whole.leaves ]; then
    $CS $n $k $7 open 0 $d/whole.leaves $d/cores.fam max=1 joint=$5 threads=$8 > $d/whole.check; tail -1 $d/whole.check | grep -q "^ALL OK" || good=0
    echo "claim W: $(tail -2 $d/whole.check | tr '\n' ' ')"
  fi
  [ $good = 1 ] && echo "PROVED: $7 open balls cover every V in {0,1}^$n of Hamming diameter $k" || echo "NOT PROVED";;
esac
