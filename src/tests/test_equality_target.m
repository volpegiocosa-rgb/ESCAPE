function test_equality_target()
lb=zeros(2,1);ub=ones(2,1);o.MaxIterations=18;o.EqualityTolerance=1e-3;o.PopulationSizeInitial=24;o.RandomSeed=4;[x,~,flag,out]=constrained_lshade(@obj,[],lb,ub,o);if flag,assert(abs(x(1)+x(2)-1)<=o.EqualityTolerance);end;assert(out.bestConstraintViolation>=0);
end
function [f,c,ceq]=obj(x,p),f=(x(1)-.3)^2+(x(2)-.7)^2;c=[];ceq=x(1)+x(2)-1;end
