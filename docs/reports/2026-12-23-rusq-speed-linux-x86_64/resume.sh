#!/bin/bash
# One script at a time; builds happen before the wait for an idle machine.
cd ~/qec/rusq || exit 1
export PATH="$HOME/qec/venv/bin:$HOME/.cargo/bin:$PATH" PYTHONDONTWRITEBYTECODE=1
L=~/qec/report2/logs
idle(){ for _ in $(seq 60); do awk '{exit !($1<1)}' /proc/loadavg && return; sleep 5; done; echo "WARNING: load still above 1"; }
run(){ # log name, command...
  local n=$1; shift; idle
  { echo "before: $(uptime)"; echo "\$ $*"; /usr/bin/env time -f 'wall %e s' true 2>/dev/null; } >$L/$n.log
  "$@" >>$L/$n.log 2>&1; local e=$?
  echo "exit $e" >>$L/$n.log; echo "after: $(uptime)" >>$L/$n.log; echo "$(date +%T) $n exit $e"; }
unset RUSTFLAGS
cargo build --release -q -p rusq_stab --example gen_circuit -p rusq_decode --examples || echo "build failed decoders"
for n in relay-1 decode-2 correlated-2 bposd-2 relay-2; do run $n python -I benchmarks/${n%-*}/compare.py; done
echo DONE
