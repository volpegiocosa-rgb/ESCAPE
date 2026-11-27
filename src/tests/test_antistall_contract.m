function test_antistall_contract()
% Flat objective exercises stagnation counters without requiring a specific stochastic intervention.
o.MaxIterations=20;o.EqualityTolerance=[];o.PopulationSizeInitial=12;o.PopulationSizeFinal=4;o.RandomSeed=7;o.AntiStall=true;[~,~,~,out]=constrained_lshade(@obj,[],zeros(2,1),ones(2,1),o);assert(isfield(out,'stallEvents'));assert(isfield(out,'bestTarget'));assert(out.optionsUsed.AntiStall==true);
end
function [f,c,ceq]=obj(x,p),f=1;c=[];ceq=[];end
