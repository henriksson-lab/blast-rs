#!/bin/zsh
# Runs every comparison test with all calls traced on both sides (tools/trace.py), each test in
# its own process, and records the functions reached in port/compared.txt. Any difference in an
# argument, a result or the order of calls fails the test, and then nothing is recorded.
cd ${0:h}/.. || exit 1
root=$PWD; copy=$root/target/trace; logs=$copy/logs
python3 tools/trace.py || exit 1
mkdir -p $copy/.cargo; rm -rf $logs; mkdir -p $logs
printf '[build]\nrustflags = ["--cfg", "blast_trace", "--check-cfg", "cfg(blast_trace)"]\n' > $copy/.cargo/config.toml
cd $copy || exit 1
cargo test --release --features internals --no-run > $logs/build 2>&1 || { grep -A9 '^error' $logs/build; exit 1 }
for t in search programs rare env direct direct_hits printed; do
  bin=$(sed -nE "s/.*tests\/diff_$t.rs \((target[^)]*)\).*/\1/p" $logs/build)
  [[ -x $bin ]] || { echo "no test program diff_$t"; exit 1 }
  $bin --list 2>/dev/null | sed -n "s/: test$//p" | while read n; do echo "$bin $n $logs/$t.$n"; done
done > $logs/list
[[ -s $logs/list ]] || exit 1
xargs -P 6 -n 3 sh -c '$0 --exact $1 --nocapture > $2.log 2>&1 || echo "FAILED $1: see $2.log"' < $logs/list | tee $logs/failed
[[ -s $logs/failed ]] && exit 1
echo "$(wc -l < $logs/list) traced tests identical"
cat $logs/*.log | grep -a '^TRACED ' | cut -d' ' -f2 | sort -u | (cd $root; python3 tools/check_port.py --record)
