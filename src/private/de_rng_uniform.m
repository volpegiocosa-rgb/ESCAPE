function [u,state]=de_rng_uniform(sz,state)
% Uniform in (0,1) from vendored portable_rng.
R=portable_rng(); [u,state]=R.rand(state,sz(1),prod(sz(2:end))); u=reshape(u,sz);
end
