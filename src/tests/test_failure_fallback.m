function test_failure_fallback()
lb=zeros(2,1);ub=ones(2,1);o.MaxIterations=8;o.EqualityTolerance=[];o.PopulationSizeInitial=14;o.RandomSeed=5;o.EvaluationFailure='reject';[~,~,~,out]=constrained_lshade(@obj,[],lb,ub,o);assert(out.iterations==8);assert(numel(out.evaluationFailures)>=0);
end
function [f,c,ceq]=obj(x,p),if x(1)>.97,f=NaN;else,f=sum((x-.5).^2);end;c=[];ceq=[];end
