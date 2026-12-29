#!/bin/sh
# Makes the databases that tests/isam.rs, tests/seqdb.rs and tests/loader.rs read, with NCBI's released makeblastdb.
# usage: oracle_cxx/make_databases.sh <directory of NCBI's programs>
set -e
here=$(cd "$(dirname "$0")" && pwd)
out="$here/../target/oracle_db"
bin=$(cd "$1" && pwd)
mkdir -p "$out"
cd "$out"
python3 "$here/make_fasta.py"
for t in prot nucl; do
    for v in 4 5; do
        "$bin/makeblastdb" -in $t.fa -dbtype $t -parse_seqids -hash_index -blastdb_version $v -title "$t v$v" -out ${t}_v$v
    done
done
python3 "$here/make_long_fasta.py"
for t in prot nucl; do
    "$bin/makeblastdb" -in long_$t.fa -dbtype $t -parse_seqids -blastdb_version 5 -title "long $t" -out long_$t
done
mkdir -p search
cd search
python3 "$here/make_search_databases.py" "$bin"
cd ..
mkdir -p kmer
cd kmer
python3 "$here/make_kmer_databases.py" "$bin"
