#!/bin/zsh
# usage: compare.sh WORK [set...]: runs NCBI's programs and ours with the same arguments, one line for each set of cases.
# All differences of a set are in WORK/r_<set>.txt.
T=${0:A:h}; REPO=${T:h:h}; W=${1:A}; shift
OWN=$REPO/target/cxx/c++/ReleaseMT/bin/
export T REPO W OWN MAX=${MAX:-400}
one() {
  case $1 in
    makeblastdb) c=($T/makeblastdb/mk.py $W $REPO);;
    makembindex) c=($T/index/idx.py $W $REPO);;
    help) c=($T/help.py $REPO $W/ncbi-bin/ncbi-blast-2.17.0+/bin);;
    path|convert|copy|cluster|cluster2) export N=$OWN; c=($T/database/bd.py $W $REPO $1);; # NCBI doesn't release these programs
    cmd|list_|lists|misc|alias|check|profile|c2b|dust|seg|win) export WM=$W/bd/db/wm; c=($T/database/bd.py $W $REPO $1);;
    *) export N=${N:-$OWN}; c=($T/search/cmp.py $W $REPO $1);;
  esac
  /usr/bin/python3 -I $c > $W/r_$1.txt 2>&1; echo $1: $(tail -1 $W/r_$1.txt)
  grep -aq "^[1-9][0-9]* .*differ" $W/r_$1.txt || echo "$1: NOTHING COMPARED"
}
(( $# )) || set -- help idxa idxb opt archx delta psi fmt out err rps seed arch strat xml vols misc_ makeblastdb makembindex cmd list_ lists misc alias check profile c2b dust seg win path convert copy cluster cluster2
for s in $@; do (one $s); done
