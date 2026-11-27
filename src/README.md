# ESCAPE: Equality-Scheduled Constrained Adaptive Population Evolution

Interface: `[xBest,fBest,exitFlag,output] = constrained_lshade(objective,parameters,lb,ub,options)`.
The objective is `[f,c,ceq]=objective(x,parameters)`, with column `x`. Required options: `MaxIterations`, `EqualityTolerance` (`[]` without equalities, otherwise > 0; the equality tolerance used for selection tightens geometrically from the initial population's largest `|ceq|` to `EqualityTolerance` at the last iteration).

This revision adds adaptive anti-stall recovery, target-vs-active equality feasibility, hard population regrowth, L1/L2 soft-stall handling, human-readable parseable logging, elitism across restarts, and structured `output.stallEvents`.

Key options: `AntiStall=true`, `LogFile=''`, `InitializationMethod='lhs'`, `BoundaryMethod='clip'`, `EvaluationFailure='reject'`.

RNG calls are isolated in `private/de_rng_*.m`, which wrap `private/portable_rng.m` (vendored xorshift128): bit-identical sequences in MATLAB and Octave. An empty `RandomSeed` maps to seed 0. `sobol-jitter` currently emits a warning and uses portable LHS until Sobol direction-number data are vendored.

Tests live in `tests/`: run `run_all_tests` (smoke, ~30 s) or `validate_algo` (known optima, ~11 min) from there.
