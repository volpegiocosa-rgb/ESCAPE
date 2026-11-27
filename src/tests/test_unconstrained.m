function test_unconstrained()
p=[];lb=-ones(3,1);ub=ones(3,1);o.MaxIterations=12;o.EqualityTolerance=[];o.PopulationSizeInitial=18;o.RandomSeed=1;[x,f,flag,out]=constrained_lshade(@obj,p,lb,ub,o);assert(numel(x)==3&&isfinite(f)&&flag==1&&out.iterations==12);
end
function [f,c,ceq]=obj(x,p),f=sum(x.^2);c=[];ceq=[];end
