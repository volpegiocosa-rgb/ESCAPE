# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Constrained L-SHADE (differential evolution with success-history adaptation and linear population size reduction) in plain MATLAB/Octave, with anti-stall recovery. No toolboxes. Everything lives in `src/`; there is no build step. Layout: `src/constrained_lshade.m` (the solver), `src/private/` (RNG: `de_rng_*.m` + `portable_rng.m`, visible only to the solver), `src/tests/` (smoke tests and `validate_algo`).

Public entry point: `[xBest,fBest,exitFlag,output] = constrained_lshade(objective,parameters,lb,ub,options)`, objective `[f,c,ceq]=objective(x,parameters)` with column `x`, `c<=0`, `abs(ceq)<=EqualityTolerance`. `parameters` may be `[]` or a struct. Required options: `MaxIterations`, `EqualityTolerance` (`[]` when there are no equalities, otherwise finite and > 0; typical use is 1e-3 on normalized `ceq`).

## Commands

Run from `src/tests/` (Octave 9.4 on this machine). The runners add `src/` to the path themselves; a single test needs `addpath('..')`:

```bash
octave --no-gui --quiet --eval "run_all_tests"     # interface smoke tests, ~30 s
octave --no-gui --quiet --eval "addpath('..');test_unconstrained" # single test
octave --no-gui --quiet --eval "validate_algo"     # convergence validation vs known optima, ~11 min
```

- `run_all_tests` only checks the interface contract (fields present, flags, bounds), not optimization quality.
- `validate_algo` compares results against analytic/published optima. Equality problems use tolerance 1e-3 and pass when target-feasible with `|f-f*|/|f*| <= 1e-3` against the exact (`ceq = 0`) optimum; `mixed eq+ineq` is an accepted known limit (row `LIMIT`, not counted) because there the tolerance band is wider than 0.1% in f. Other optima are compared (sphere, Rosenbrock, Rastrigin, Ackley, CEC2006 g06/g08, constrained toy problems) over several seeds, and asserts each feature actually ran (every init method, boundary method, failure policy, anti-stall level and L2 diagnosis, log tags, input error identifiers). Prints a PASS/FAIL table; raises `LShade:validate` on any failure.
- Delegate test/validation runs to a Haiku subagent; write and fix code in the main thread.
- MATLAB is available remotely on Win11 via `mrun.sh <script.m>` (path and setup in the global CLAUDE.md). Use it to check MATLAB parity.

## Architecture

`constrained_lshade.m` is one file: the main loop plus `local_*` subfunctions. Key ideas that span the loop:

- **Two feasibility views.** `targetV/targetFeas` use the user's `EqualityTolerance`; `activeV/activeFeas` use `tolActive`, the tolerance the selection currently operates on. `tolActive` follows `local_eq_schedule`: geometric from `eps0` (largest `|ceq|` in the initial population) to `EqualityTolerance` at `g = MaxIterations`, recomputed every generation and after anti-stall actions. Selection (Deb's rules: valid > feasible > lower f, else lower violation; `local_deb_better`, `local_deb_order`) uses the active view. The reported result (`bestTarget`, `exitFlag`) always uses the target view, so `exitFlag=1` means feasible at the user's tolerance.
- **Elites.** `bestTarget` (best target-feasible point) and `bestNear` (Deb-best overall) persist across restarts; `bestNear` is reinjected into every hard restart.
- **Progress** for stall detection compares this generation's Deb-best with the previous one, both re-evaluated at the current `tolActive` (`prevBest`), so a tightening tolerance is not mistaken for a stall.
- **Anti-stall ladder** (`AntiStall=true`): no feasible progress for `NP` generations, then `HARD` (`local_hard_restart`: population regrowth, memory reset, archive clear). Optimization stall gives `L1` (memory reset) and then `L2`, where `local_diagnose` picks `constraint-bottleneck` / `population-collapse` (rank of normalized population) / `domain-undercoverage` (fresh design farther than `Dmin`) / `operator-stagnation`. `local_soft_l2` applies the matching action (regrowth or `local_maximin_repair`, temporary DE/rand/1, boundary reflection override). Every event goes to `output.stallEvents` and the log.
- **Population size reduction** is linear from `reductionNP` at `reductionStart` (reset by restarts/regrowth) to `PopulationSizeFinal`.
- **Options** are filled in `local_options` from two tables: `L.*` (literature L-SHADE values) and `D.*` (documented defaults). `output.optionsSource` records `user` / `literature` / `default-documented` for each field.
- **Logging** is line-oriented and parseable: `[TAG] key=value; ...` with tags `RUN`, `ITER`, `NEW-BEST`, `ANTISTALL`, `WARNING`, `SUMMARY`, etc. Failure to open or write the log only warns (`LShade:log`).
- **Evaluation failures** (non-finite output, wrong `ceq` size, thrown error) are recorded in `output.evaluationFailures` and handled per `EvaluationFailure` = `reject` / `parent` / `regenerate`.

## RNG

All randomness goes through `src/private/de_rng_init/uniform/normal.m`, which wrap `src/private/portable_rng.m`: xorshift128, vendored verbatim from an upstream project (source path in local memory). It gives bit-identical sequences in MATLAB and Octave. The state is an explicit struct threaded through every call; never call `rand`/`randn`/`rng` directly. An empty `RandomSeed` maps to seed 0, so runs are deterministic. Keep `portable_rng.m` identical to the upstream copy.

## Conventions

- MATLAB and Octave must both run the code: no Octave-only syntax (chained indexing like `(a-b)(:,k)`, `printf`, `++`, `#` comments, `endfunction`) in `constrained_lshade.m` and `private/`. Test scripts may use Octave-only syntax only if they are not meant for MATLAB.
- No new tunable hyperparameters or magic numbers in algorithm changes: derive quantities from data (population, bounds, user tolerances) or from existing budgets (`MaxIterations`, `NP`).
- Error identifiers are `LShade:<topic>`; `validate_algo` asserts them, so keep them stable.
- `sobol-jitter` initialization is a placeholder: it warns `LShade:sobol` and falls back to LHS until Sobol direction numbers are vendored.
