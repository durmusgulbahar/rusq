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
S=target/release/examples/sample_detectors
for i in 1 2 3; do
  for v in sse2 avx2; do
    [ $v = avx2 ] && export RUSTFLAGS="-C target-feature=+avx2" || unset RUSTFLAGS
    cargo build --release -q -p rusq_stab --example sample_detectors >$L/build-$v-$i.log 2>&1 || echo "build failed $v"
    run frame-$v-$i python benchmarks/frame/compare.py
    echo "binary $v $(sha256sum $S | cut -c1-16) ymm=$(objdump -d $S 2>/dev/null | grep -c ymm)" | tee -a $L/frame-$v-$i.log
  done
done
unset RUSTFLAGS
cargo build --release -q -p rusq_stab --example gen_circuit -p rusq_decode --examples || echo "build failed decoders"
for i in 1 2; do for b in decode correlated bposd relay; do run $b-$i python -I benchmarks/$b/compare.py; done; done
echo DONE
