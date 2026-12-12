# One-way: replaced attempts

Two earlier one-way sketches. Both kept the first study's spatial coupling, and both were replaced by
the method in `../irr/`. They are kept so that the numbers quoted for them can be checked and re-run.
Each folder has the same layout: code and notes (`binary/NOTES.md`, `modq/NOTES.md`) at the top, scripts and result files in `runs/`.

| folder | what it was | headline | backed by |
|---|---|---|---|
| `binary/` | Alice sends one bit per row (`M·1_A mod 2`), coupled matrix, BP on the parities (`binary/bsim.cpp`). This is step 1 of `../../REPORT.md` Part 1. | **1.24×** at paper scale (1.236× at 10.0d, 8/8 on fresh seed 777) | `binary/runs/pconf.jsonl` (script `binary/runs/pconf.sh`) |
| `modq/` | Alice sends every counter modulo a small q (best q = 4, mod 2 or 3 in the lightly loaded edge rows), raw, coupled matrix, BP that knows the modulus (`modq/msim.cpp`). | **1.21×** at paper scale (1.214× at 5.0d, 8/8 on seed 777 and 8/8 on seed 2) | `modq/runs/paper_confirm777.jsonl` (scripts `modq/runs/batch7.sh` and `modq/runs/paper.sh`); the seed-2 runs are in `modq/runs/paper_tune2.jsonl` (`modq/runs/batch6.sh`) |

**Why they were replaced.** Both decode in a wave that travels along the coupled chain. At infinite size
the wave always arrives, but at a million elements it stops on local bad luck: a slightly denser stretch
of the chain. That stall is what held them at 1.24× and 1.21×. Step 2 of `../../REPORT.md` Part 1 drops
the coupling and lets the number of rows vary from element to element; the result has no wave to stall
and reaches 1.07×. The mod-4 sketch had two further drawbacks: in the bounds it gains nothing over one
bit per row, and its BP needs damping (`../theory/NOTES.md`, section 8). So the method kept the one-bit
sketch of `binary/` and replaced its coupled matrix.

**The first probe** (`../theory/modq_probe.cpp` and `../theory/PROBE_NOTES.md`, the quick experiments that started this
work) is not here: it lives in `../theory/`, with its results in `../theory/raw/probe*.jsonl`.
`binary/runs/build.sh` builds it from there.

Running: the scripts are run with bash inside WSL, from anywhere; they find the study folder from their
own location. `modq/runs/build.sh` also builds the first study's `sc_study/sc_sim.cpp` from the `sc_study` folder
next to `limit_study`, so that folder has to be present. Development runs and logs of both attempts were
removed on 2026-11-23; their outcomes are in `binary/NOTES.md` and `modq/NOTES.md`.
