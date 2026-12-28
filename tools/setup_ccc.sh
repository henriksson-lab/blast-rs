#!/bin/sh
# Builds code-complexity-comparator at a fixed commit into target/ccc.
# Its Perl grammar was yanked from crates.io, so Perl support is pointed at the C
# grammar here. We only analyse C and Rust with it.
set -e
cd "$(dirname "$0")/.."
C=492b7e2125882386e474e130885bbe7dd7daa6e9
[ -d target/ccc ] || git clone -q https://github.com/henriksson-lab/code-complexity-comparator target/ccc
cd target/ccc
git checkout -q -f $C
perl -ni -e 'print unless /tree-sitter-perl-next/' Cargo.toml
grep -rl tree_sitter_perl_next src | xargs perl -pi -e 's/tree_sitter_perl_next/tree_sitter_c/g'
cargo build -q --release
echo "target/ccc/target/release/ccc-rs"
