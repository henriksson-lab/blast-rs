#!/bin/zsh
# usage: setup.sh WORK: makes the databases and files that the comparisons read, in the empty directory WORK.
# NCBI's released programs must be in WORK/ncbi-bin/ncbi-blast-2.17.0+/bin, and its own build in target/cxx (target/cxx/build.sh).
set -e
T=${0:A:h}; REPO=${T:h:h}; W=${1:A}; PY=(/usr/bin/python3 -I)
[[ -x $W/ncbi-bin/ncbi-blast-2.17.0+/bin/blastp ]] || { echo "no programs in $W/ncbi-bin/ncbi-blast-2.17.0+/bin"; exit 1; }
mkdir -p $W/prog $W/mk/db $W/idx/db $W/bd
tar -xJf $T/search/data.tar.xz -C $W/prog
$PY $T/search/archives.py $W $REPO/target/cxx/c++/ReleaseMT/bin
$PY $T/search/more.py $W $REPO
cargo run --quiet --release --manifest-path $REPO/oracle_cxx/Cargo.toml --example toxml $W
$PY $T/index/gen.py $W
( cd $W/idx/db; B=$W/ncbi-bin/ncbi-blast-2.17.0+/bin; rm vols.n*
  { cat mid.fa small.fa; perl -pe 's/^>s/>m/' mid.fa } > vols.fa
  $B/makeblastdb -in vols.fa -dbtype nucl -out vols -title vols -max_file_sz 1MB
  $B/blastdb_aliastool -dblist "small mid" -dbtype nucl -out both -title both
  : > empty.fa
  printf 'no header\nACGTNNACGATCGATCGATCAGCTAGCTAGCATCGACT\n>x\n>y\nACGATCGATCGATCGATCAGCTACGATCAGCATCGATCAGC\n' > odd.fa ) > /dev/null
zsh $T/index/indexes.zsh $W
$PY $T/makeblastdb/gen.py $W $REPO
$PY $T/database/gen.py $W $REPO; $PY $T/database/pssm.py $W $REPO; $PY $T/database/mask.py $W $REPO
mkdir -p $W/bd/db/mv
( cd $W/bd/db/mv; B=$W/ncbi-bin/ncbi-blast-2.17.0+/bin; S=$REPO/tests/data/seqdb
  for v in 4 5; do for p in "" -parse_seqids; do
    $B/makeblastdb -in $S/prot.fa -dbtype prot -blastdb_version $v ${=p} -max_file_sz 10KB -out mp$v${#p}
    $B/makeblastdb -in $S/nuc.fa -dbtype nucl -blastdb_version $v ${=p} -max_file_sz 10KB -out mn$v${#p}
  done; done ) > /dev/null
