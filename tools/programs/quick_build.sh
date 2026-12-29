#!/bin/zsh
# quick incremental build into target/quick, with a file for each program (links.sh)
cd ${0:A:h}/../..
cargo build --features cli --bins --profile quick --config 'profile.quick.inherits="release"' --config 'profile.quick.opt-level=1' --config 'profile.quick.codegen-units=64' --config 'profile.quick.incremental=true' --config 'profile.quick.lto="off"' --config 'profile.quick.debug=0' 2>&1 | grep -E '^error' -A8
zsh tools/programs/links.sh target/quick
