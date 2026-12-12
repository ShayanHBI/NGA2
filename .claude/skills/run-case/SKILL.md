---
name: run-case
description: Build an NGA2 example, run it from a copy of its input, and summarize the monitor output. Use only when the user invokes /run-case.
argument-hint: <example> [nprocs] [input overrides, e.g. "Max time : 0.2"]
disable-model-invocation: true
---

Run an NGA2 example case. Arguments: `$ARGUMENTS`
(first word = directory under `examples/`, optional second = MPI ranks (default 8), the rest = `Key : Value` overrides).

Invoking this skill is permission for ONE foreground run. Anything else (reruns, more ranks, background, longer runs) needs a new ask.

## 1. Build
```bash
cd examples/<example>
make -j8 2>&1 | tail -30
```
On a compile error: report the first error with `file:line`, stop. Do not fix code unless asked.

## 2. Prepare the run input
- NEVER edit `input`. Copy it: `cp input input_test`, then apply the overrides to `input_test` only.
- If no override caps the run length and `Max time` / `Max steps` would take more than ~10 min, ask the user for a cap before running.
- Note the current last line of `monitor/simulation` (if it exists) so the new run's rows can be told apart from old ones.

## 3. Run (foreground only)
```bash
mpiexec -n <N> ./nga2.dp.gnu.opt.mpi.exe -i input_test 2>&1 | tail -60
```
- Always pass `-i`; without it `param_init` reads no file and the run aborts.
- Use `mpiexec -n`, not `mpirun -np`. Use the Bash timeout (max 600000 ms); never `run_in_background`, `&` or `nohup`.
- If it times out or crashes, report where (last timestep/time, backtrace top frames) and check `ps aux | grep nga2` to make sure no process is left running.

## 4. Summarize
Read only the rows written by this run in `monitor/`:
- `simulation`: last timestep/time, max CFL, min/max of rhoL, PL, TL, rhoG, PG, TG; flag any negative or NaN.
- `conservation`: relative drift of liquid mass, gas mass, total energy from first to last row of this run.
- `rescue` (if present and non-empty): count and first occurrences.
Report as a short table, then one line: ran cleanly / crashed at t=… / suspicious (what).

Leave `input_test` in place; tell the user it exists. If the user then agrees to keep an override, apply it to `input` and say which lines changed.
