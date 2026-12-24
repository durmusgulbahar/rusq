#!/bin/bash
# One run at a time, each from the root of its worktree, on an idle machine.
export PATH="$HOME/qec/venv/bin:$HOME/.cargo/bin:$PATH" PYTHONDONTWRITEBYTECODE=1
R=~/qec/report3
one(){ local v=$1 n=$2; shift 2; mkdir -p $R/$n; cd ~/qec/wt-$v || exit 1
  for _ in $(seq 60); do awk '{exit !($1<0.5)}' /proc/loadavg && break; sleep 5; done
  echo "$(date +%T) $n start, commit $(git rev-parse --short HEAD), $(uptime)"
  python benches/detailed.py --out $R/$n "$@" >$R/$n/output.log 2>&1; local e=$?
  echo "$(date +%T) $n exit $e, $(uptime)"; [ $e = 0 ] || exit 1; }
one before full-before; one after full-after
one after quick-after --quick; one before quick-before --quick
echo DONE
