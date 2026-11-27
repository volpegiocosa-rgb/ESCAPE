function test_boundary_optimum()
lb=zeros(2,1);ub=ones(2,1);o.MaxIterations=15;o.EqualityTolerance=[];o.PopulationSizeInitial=20;o.RandomSeed=2;[x,~,flag,out]=constrained_lshade(@obj,[],lb,ub,o);assert(flag==1);assert(all(x>=lb&x<=ub));assert(out.boundary.repairedTrials>=0);
end
function [f,c,ceq]=obj(x,p),f=(x(1)-1)^2+x(2)^2;c=[];ceq=[];end
