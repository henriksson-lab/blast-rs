#!/bin/zsh
# Which lines and branches of the original C the comparison tests execute. The tests compare the
# results of both sides, so C code that never runs is code whose translation was only read.
cd ${0:h}/.. || exit 1
out=$PWD/target/coverage; mkdir -p $out; rm -f $out/*.profraw
export BLAST_COVERAGE=1 CARGO_TARGET_DIR=$out/build RUSTFLAGS="-C link-arg=-fprofile-instr-generate" LLVM_PROFILE_FILE=$out/%p-%m.profraw
cargo test --release --features internals --no-run > $out/build.log 2>&1 || { grep -A9 '^error' $out/build.log; exit 1 }
bins=($(sed -nE 's/.*Executable tests\/[a-z_]*.rs \(([^)]*)\).*/\1/p' $out/build.log))
for b in $bins; do $b > $out/${b:t}.log 2>&1 || { echo "FAILED $b"; exit 1 } done
xcrun llvm-profdata merge -sparse $out/*.profraw -o $out/all.profdata || exit 1
objects=($bins[1]); for b in $bins[2,-1]; do objects+=(-object $b); done
xcrun llvm-cov export -format=lcov -instr-profile $out/all.profdata $objects > $out/lcov.info
xcrun llvm-cov report -instr-profile $out/all.profdata $objects 2>/dev/null | grep -E '\.c |^Filename|^TOTAL'
