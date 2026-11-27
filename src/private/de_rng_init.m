function state=de_rng_init(seed)
% RNG adapter: vendored xorshift128 portable_rng.
% Bit-identical sequences in MATLAB and Octave. Empty seed maps to seed 0.
R=portable_rng(); state=R.seed(seed); state.seed=seed;
end
