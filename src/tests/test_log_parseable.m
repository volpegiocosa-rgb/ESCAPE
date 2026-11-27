function test_log_parseable()
name='lshade_test.log';if exist(name,'file'),delete(name);end;o.MaxIterations=5;o.EqualityTolerance=[];o.PopulationSizeInitial=12;o.RandomSeed=6;o.LogFile=name;constrained_lshade(@obj,[],zeros(2,1),ones(2,1),o);txt=fileread(name);assert(~isempty(strfind(txt,'[RUN]')));assert(~isempty(strfind(txt,'[ITER]')));assert(~isempty(strfind(txt,'iter=')));assert(~isempty(strfind(txt,'[SUMMARY]')));delete(name);
end
function [f,c,ceq]=obj(x,p),f=sum(x.^2);c=[];ceq=[];end
