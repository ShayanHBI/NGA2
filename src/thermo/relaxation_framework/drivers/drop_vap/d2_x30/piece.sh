#!/bin/sh
# usage: piece.sh <dir> <ranks> <wall s> [checkpoint]; runs in the foreground, stops at the wall limit
cd "$1" || exit 1; sed "s|^Restart from.*|Restart from : $4|" input_X30 > input_run
mpiexec -n $2 ./n.exe -i input_run > log 2>&1 & P=$!
i=0; while kill -0 $P 2>/dev/null && [ $i -lt $3 ]; do sleep 1; i=$((i+1)); done
kill -0 $P 2>/dev/null && { kill -TERM $P; echo stopped at wall limit; }
wait $P 2>/dev/null; f=$(ls monitor/*_simulation); echo "$f: $(tail -1 $f | cut -c1-90)"; ls -t restart/* 2>/dev/null | head -3
