function [z,state]=de_rng_normal(sz,state)
% N(0,1) via Box-Muller from vendored portable_rng.
R=portable_rng(); [z,state]=R.randn(state,sz(1),prod(sz(2:end))); z=reshape(z,sz);
end
