# ESCAPE

**E**quality-**S**cheduled **C**onstrained **A**daptive **P**opulation **E**volution: a constrained differential-evolution solver for MATLAB and Octave, built on L-SHADE (success-history parameter adaptation, linear population size reduction).

What it adds to L-SHADE:

- Deb feasibility rules for inequality and equality constraints.
- A geometric equality-tolerance schedule: selection starts from the initial population's largest `|ceq|` and tightens to the user's `EqualityTolerance` at the last iteration.
- An anti-stall ladder: hard restart with population regrowth (`HARD`), memory reset (`L1`), and diagnosed soft recovery (`L2`: constraint bottleneck, population collapse, domain under-coverage, operator stagnation).
- Elitism across restarts, structured `output.stallEvents`, and a line-oriented parseable log.
- A portable xorshift128 RNG, so runs are bit-identical in MATLAB and Octave.

No toolboxes and no build step.

## Usage

```matlab
addpath('src');
[xBest,fBest,exitFlag,output] = constrained_lshade(@objective, parameters, lb, ub, options);
% [f,c,ceq] = objective(x,parameters), x column; c <= 0, abs(ceq) <= EqualityTolerance
% required options: MaxIterations, EqualityTolerance ([] without equalities, otherwise > 0)
```

See [`src/README.md`](src/README.md) for options and details.

## Tests

From `src/tests/`: `run_all_tests` (interface smoke tests, ~30 s) and `validate_algo` (convergence against known optima). Both pass on Octave 9.4 and MATLAB R2025b.

## License

GNU General Public License v3.0 or later. See [`LICENSE`](LICENSE).
