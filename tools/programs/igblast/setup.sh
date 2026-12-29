#!/bin/zsh
# usage: setup.sh WORK: gets NCBI's IgBLAST 1.22.0 and its germline databases, and makes the queries, below WORK/ig.
# NCBI's BLAST+ must be in WORK/ncbi-bin (blastdbcmd). About 150 MB are downloaded.
set -e
T=${0:A:h}; W=${1:A}; B=https://ftp.ncbi.nih.gov/blast/executables/igblast/release
X=$W/ncbi-bin/ncbi-blast-2.17.0+/bin/blastdbcmd
get() { [[ -d $2 ]] || { mkdir -p $2; curl -fsS $1 | tar xf - -C $2 }; }
case $(uname) in Darwin) os=macosx;; *) os=linux;; esac
get $B/1.22.0/ncbi-igblast-1.22.0-x64-$os.tar.gz $W/ig/mac
for d in mouse_gl_VDJ ncbi_human_c_genes rhesus_monkey_VJ airr/airr_c_human; do get $B/database/$d.tar $W/ig/db/${d:t}; done
mkdir -p $W/ig/t/gen; cd $W/ig/t
fa() { $X -db $W/ig/db/$1 -dbtype ${3:-nucl} -entry all -outfmt %f > $2.fa }
fa airr_c_human/airr_c_human_ig.V human_V; fa airr_c_human/airr_c_human_ig.J human_J; fa airr_c_human/airr_c_human_igh.D human_D
fa airr_c_human/airr_c_human_ig.V human_Vp prot; fa mouse_gl_VDJ/mouse_gl_V mouse_Vp prot
fa ncbi_human_c_genes/ncbi_human_c_genes ncbi_human_c_genes
for g in V D J; do fa mouse_gl_VDJ/mouse_gl_$g mouse_gl_$g; done; for g in V J; do fa rhesus_monkey_VJ/rhesus_monkey_$g rhesus_monkey_$g; done
/usr/bin/python3 -I $T/gen.py $W/ig/t
cd gen
for x in human_V human_J human_D; do awk '/^>/{n++; if(n%3==0) print substr($1,2)}' ../$x.fa > $x.ids; done
: > empty.fa
V=CAGGTGCAGCTGGTGCAGTCTGGGGCTGAGGTGAAGAAGCCTGGGGCCTCAGTGAAGGTCTCCTGCAAGGCTTCTGGATACACC
printf "ACGTRYKMSWBDHVN\n>x\nACGT\n>empty\n>dup\n$V\n>dup\n$V\n>bad\nACGT!!ZZJJOACGTT\n" > odd.fa
