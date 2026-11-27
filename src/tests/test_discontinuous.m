function test_discontinuous()
lb=-ones(2,1);ub=ones(2,1);o.MaxIterations=10;o.EqualityTolerance=[];o.PopulationSizeInitial=16;o.RandomSeed=3;[~,f,~,~]=constrained_lshade(@obj,[],lb,ub,o);assert(isfinite(f));
end
function [f,c,ceq]=obj(x,p),f=floor(20*abs(x(1)))+double(x(2)>0)+abs(x(2));c=[];ceq=[];end
