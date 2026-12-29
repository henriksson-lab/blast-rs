#!/bin/zsh
# usage: links.sh DIR: DIR/blastp etc. that run `DIR/blast-rs blastp`, for tools that expect one file per program, as NCBI has
D=${1:A}
for p in $($D/blast-rs -h | awk '/^  [a-z]/ && !/blast-rs/{print $1}'); do
  rm -f $D/$p; print -r "#!/bin/sh
exec $D/blast-rs $p \"\$@\"" > $D/$p; chmod +x $D/$p
done
