# usage: indexes.zsh WORK: indexes of several kinds, complete and damaged, for the set idxb etc. of search/cmp.py
O=$1; M=$O/ncbi-bin/ncbi-blast-2.17.0+/bin/makembindex; X=$O/idx/ix; rm -rf $X; mkdir -p $X
d() { mkdir $X/$1; for f in $O/idx/db/*; do ln $f $X/$1/; done; cd $X/$1; }
exec >/dev/null 2>&1
d none
(d new; for x in small big mid vols; do $M -input $x -legacy false; done) &
(d legacy; for x in small big vols; do $M -input $x; done) &
(d split; $M -input mid -volsize 1 -legacy false; $M -input big -volsize 2) &
(d ws; $M -input small -legacy false -stride 10 -ws_hint 40; $M -input big -legacy false -stride 2 -ws_hint 18 -nmer 10; $M -input mid -legacy false -nmer 9 -stride 1 -ws_hint 12) &
(d old; $M -old_style_index true -input small.fa -output small; $M -old_style_index true -input big -iformat blastdb -output big -legacy false; $M -old_style_index true -input mid.fa -output mid -volsize 2 -db_mask '') &
(d part0; $M -input vols; rm vols.00.shd) &
(d part1; $M -input vols; rm vols.01.*.idx) &
(d partl; $M -input vols; rm vols.02.shd vols.01.shd) &
(d bad; $M -input small; $M -input big; $M -input mid; cp big.shd small.shd; : > big.00.idx; head -c 1000 mid.00.idx > t; mv t mid.00.idx) &
(d mask; $M -input small -db_mask 40; $M -input big -db_mask 11 -legacy false) &
wait
