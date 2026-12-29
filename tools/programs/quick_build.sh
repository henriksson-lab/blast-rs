#!/bin/zsh
# quick incremental build of the programs into target/quick
cd ${0:A:h}/../..
cargo build --bins --profile quick --config 'profile.quick.inherits="release"' --config 'profile.quick.opt-level=1' --config 'profile.quick.codegen-units=64' --config 'profile.quick.incremental=true' --config 'profile.quick.debug=0' 2>&1 | grep -E '^error' -A8
