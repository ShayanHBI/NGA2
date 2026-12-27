#!/bin/sh
# usage: next.sh <wall s>: continue the run from its last complete checkpoint
W=$(cd "$(dirname "$0")" && pwd); d=$W/run; c=$(ls $d/restart/*/ 2>/dev/null | sort -g | tail -1)
[ -n "$c" ] && [ $(( $(date +%s) - $(stat -f %m $d/restart/*/$c) )) -lt 0 ] && c=
DRP_R=$(tail -1 $d/monitor/*_drop | awk '{printf "%.4e",150e-6*sqrt($3)-1e-6}'); export DRP_R; echo "from: $c R $DRP_R"; sh $W/piece.sh $d 8 $1 "$c"; tail -1 $d/monitor/*_drop | cut -c1-60; pgrep -f "n.exe -i input_run" >/dev/null && echo STILL RUNNING
