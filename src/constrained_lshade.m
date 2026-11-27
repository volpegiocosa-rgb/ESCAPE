function [xBest,fBest,exitFlag,output] = constrained_lshade(objective,parameters,lb,ub,options)
%CONSTRAINED_LSHADE ESCAPE: Equality-Scheduled Constrained Adaptive Population Evolution.
% Constrained L-SHADE with Deb feasibility rules, a geometric equality-tolerance
% schedule and an anti-stall recovery ladder (HARD/L1/L2 with diagnoses).
%
% [xBest,fBest,exitFlag,output] = constrained_lshade(objective,parameters,lb,ub,options)
% [f,c,ceq] = objective(x,parameters), with x an nVar x 1 column.
% c <= 0. abs(ceq(j)) <= options.EqualityTolerance(j), tolerance > 0.
% Selection uses an equality tolerance that tightens geometrically from the
% initial population's largest |ceq| to EqualityTolerance at the last iteration.
%
% Required options: MaxIterations, EqualityTolerance.
% Defaults: LHS initialization, clip bounds, AntiStall=true, LogFile=''.
% All random calls go through private/de_rng_*.m (vendored portable_rng).

lb=lb(:); ub=ub(:); nVar=numel(lb);
if nargin~=5 || ~isa(objective,'function_handle') || ~(isempty(parameters)||isstruct(parameters)) || ~isstruct(options), error('LShade:input','Invalid inputs.'); end
if nVar<1 || numel(ub)~=nVar || any(~isfinite(lb)) || any(~isfinite(ub)) || any(lb>=ub), error('LShade:bounds','Invalid finite bounds.'); end
[opt,src]=local_options(options,nVar); state=de_rng_init(opt.RandomSeed);
log=local_log_open(opt.LogFile); cleanup=onCleanup(@()local_log_close(log));
local_log(log,'RUN',sprintf('algorithm=constrained_lshade; nVar=%d; maxIterations=%d; initialization=%s; boundaryMethod=%s; antiStall=%d; populationInitial=%d; populationFinal=%d',nVar,opt.MaxIterations,opt.InitializationMethod,opt.BoundaryMethod,opt.AntiStall,opt.PopulationSizeInitial,opt.PopulationSizeFinal),true);
[X,state,initInfo]=local_initialize(lb,ub,opt,state,opt.PopulationSizeInitial); NP0=size(X,2);
E=local_eval_population(objective,X,parameters,opt.EqualityTolerance,0); nEval=NP0; failures=E.failures;
[f,cells,targetV,targetFeas,valid]=deal(E.f,E.constraints,E.v,E.feasible,E.valid);
tolActive=opt.EqualityTolerance(:); activeV=targetV; activeFeas=targetFeas;
memF=opt.MemoryInitialF*ones(opt.HistorySize,1); memCR=opt.MemoryInitialCR*ones(opt.HistorySize,1); memIndex=1;
archive=zeros(nVar,0); hist=local_history(opt.MaxIterations,opt.StorePopulationHistory); boundary=local_boundary_stats(nVar);
stalls=local_empty_stalls(); bestTarget=local_best_record(); bestNear=local_best_record();
[bestTarget,bestNear,isNew]=local_update_elite(bestTarget,bestNear,X,f,targetV,targetFeas,valid,cells);
if isNew, local_log_best(log,0,bestTarget); end
optCounter=0; optPatience=NP0; feasCounter=0; feasPatience=NP0;
% Equality tolerance tightens geometrically from the initial population's largest |ceq| to the target.
eps0=tolActive;for i=find(valid),eps0=max(eps0,abs(cells{i}{2}));end;prevBest=[];
softLevel=0; reductionStart=0; reductionNP=NP0; useRand1=false; boundaryOverride=false;
for g=1:opt.MaxIterations
    if ~isempty(tolActive)
        tolActive=local_eq_schedule(opt.EqualityTolerance(:),eps0,g,opt.MaxIterations);[activeV,activeFeas]=local_recompute(cells,tolActive,valid);
    end
    NP=size(X,2); accepted=false(1,NP); successF=[];successCR=[];successW=[]; Fused=nan(1,NP);CRused=nan(1,NP);
    order=local_deb_order(f,activeV,activeFeas,valid); nP=max(2,min(NP,ceil(opt.PBestFraction*NP)));
    for i=1:NP
        [m,state]=local_rand_index(opt.HistorySize,state); [Fi,state]=local_cauchy(memF(m),opt.CauchyScale,state); Fi=min(Fi,opt.MaximumScaleFactor);
        [CRi,state]=local_normal(memCR(m),opt.NormalScale,state); CRi=min(max(CRi,0),1);Fused(i)=Fi;CRused(i)=CRi;
        if useRand1
            [v,state]=local_rand1(X,i,Fi,state);
        else
            [pidx,state]=local_rand_index(nP,state); pbest=order(pidx); [r1,r2,state]=local_indices(i,NP,size(archive,2),state); xr2=local_union(X,archive,r2);
            v=X(:,i)+Fi*(X(:,pbest)-X(:,i))+Fi*(X(:,r1)-xr2);
        end
        [u,state]=local_cross(X(:,i),v,CRi,state);
        method=opt.BoundaryMethod; if boundaryOverride, method='reflection'; end
        [u,state,boundary]=local_repair(u,X(:,i),lb,ub,method,state,boundary);
        [ev,fail]=local_eval(objective,u,parameters,tolActive,g,i); nEval=nEval+1;
        if fail.occurred
            failures(end+1)=fail; warning('LShade:evaluation','%s',fail.message); local_log(log,'WARNING',sprintf('iter=%d; individual=%d; type=%s; action=%s',g,i,fail.type,opt.EvaluationFailure),true);
            if strcmp(opt.EvaluationFailure,'parent'), continue; elseif strcmp(opt.EvaluationFailure,'regenerate')
                [u,ev,ok,state,nx,failures]=local_regenerate(objective,parameters,lb,ub,tolActive,g,i,opt,state,failures);nEval=nEval+nx;if ~ok,continue;end
            else, continue; end
        end
        if local_deb_better(ev.f,ev.v,ev.feasible,true,f(i),activeV(i),activeFeas(i),valid(i))
            w=local_success_weight(f(i),activeV(i),activeFeas(i),valid(i),ev.f,ev.v,ev.feasible,true);
            archive(:,end+1)=X(:,i); X(:,i)=u; f(i)=ev.f; activeV(i)=ev.v; activeFeas(i)=ev.feasible; valid(i)=true; cells{i}=ev.constraints;
            [targetV(i),targetFeas(i)]=local_violation(ev.constraints,opt.EqualityTolerance);
            accepted(i)=true;successF(end+1)=Fi;successCR(end+1)=CRi;successW(end+1)=w;
        end
    end
    if ~isempty(successF)
        w=successW/sum(successW);memF(memIndex)=sum(w.*successF.^2)/sum(w.*successF);memCR(memIndex)=sum(w.*successCR);memIndex=mod(memIndex,opt.HistorySize)+1;
    end
    if boundaryOverride && any(accepted), boundaryOverride=false; local_log(log,'BOUNDARY-SUCCESS',sprintf('iter=%d; action=restore_user_boundary_method',g),true); end
    if useRand1 && any(accepted), useRand1=false; local_log(log,'OPERATOR-SUCCESS',sprintf('iter=%d; action=restore_current_to_pbest',g),true); end
    [bestTarget,bestNear,newBest]=local_update_elite(bestTarget,bestNear,X,f,targetV,targetFeas,valid,cells); if newBest,local_log_best(log,g,bestTarget);end
    b=local_deb_order(f,activeV,activeFeas,valid);b=b(1);progress=true;
    if ~isempty(prevBest),[pv,pfe]=local_violation(prevBest.c,tolActive);progress=local_deb_better(f(b),activeV(b),activeFeas(b),valid(b),prevBest.f,pv,pfe,true);end
    if progress,prevBest.f=f(b);prevBest.c=cells{b};end
    anyTarget=any(activeFeas & valid);
    if anyTarget
        if progress, optCounter=0;optPatience=NP;softLevel=0; else,optCounter=optCounter+1;end
        feasCounter=0;
    else
        if progress,feasCounter=0;feasPatience=NP;else,feasCounter=feasCounter+1;end
    end
    if opt.AntiStall && g<opt.MaxIterations
        if ~anyTarget && feasCounter>=feasPatience
            before=NP; [X,f,cells,targetV,targetFeas,valid,state,nadd,failures]=local_hard_restart(objective,parameters,lb,ub,opt,bestNear,state,g,failures);nEval=nEval+nadd;
            archive=zeros(nVar,0);prevBest=[];[memF,memCR,memIndex]=local_reset_memory(opt);
            reductionStart=g;reductionNP=size(X,2);feasCounter=0;feasPatience=size(X,2);optCounter=0;optPatience=size(X,2);softLevel=0;useRand1=false;boundaryOverride=false;
            ev=local_stall(g,'HARD','no_feasible_progress','population_regrowth+memory_reset+archive_clear',true,local_metrics(X,f,targetV,targetFeas,valid,accepted,Fused,CRused,archive,lb,ub));ev.details.populationBefore=before;ev.details.populationAfter=size(X,2);ev.details.generatedIndividuals=nadd;stalls(end+1)=ev;
            local_log_stall(log,ev);
        elseif anyTarget && optCounter>=optPatience
            if softLevel==0
                [memF,memCR,memIndex]=local_reset_memory(opt);softLevel=1;optCounter=0;optPatience=NP;
                ev=local_stall(g,'L1','optimization_stall','memory_reset',true,local_metrics(X,f,targetV,targetFeas,valid,accepted,Fused,CRused,archive,lb,ub));stalls(end+1)=ev;local_log_stall(log,ev);
            else
                [diag,metrics,state]=local_diagnose(X,f,targetV,targetFeas,valid,cells,accepted,lb,ub,opt,state);
                [X,f,cells,targetV,targetFeas,valid,archive,memF,memCR,memIndex,state,action,effective,nadded,failures,boundaryOverride,useRand1,reductionStart,reductionNP]= ...
                    local_soft_l2(diag,X,f,cells,targetV,targetFeas,valid,archive,objective,parameters,lb,ub,opt,state,g,failures,reductionStart,reductionNP);
                nEval=nEval+nadded;ev=local_stall(g,'L2',diag,action,effective,metrics);stalls(end+1)=ev;local_log_stall(log,ev);
                if effective,optCounter=0;optPatience=size(X,2);softLevel=0;else,optCounter=optPatience;end
            end
        end
    end
    if isempty(tolActive),activeV=targetV;activeFeas=targetFeas;else,[activeV,activeFeas]=local_recompute(cells,tolActive,valid);end
    if g>reductionStart
        denom=opt.MaxIterations-reductionStart;if denom>0,targetNP=round(reductionNP-(reductionNP-opt.PopulationSizeFinal)*(g-reductionStart)/denom);else,targetNP=size(X,2);end
        targetNP=max(opt.PopulationSizeFinal,targetNP);
        if size(X,2)>targetNP,[X,f,cells,targetV,targetFeas,valid,activeV,activeFeas]=local_reduce(X,f,cells,targetV,targetFeas,valid,activeV,activeFeas,targetNP);end
    end
    limit=max(0,round(opt.ArchiveRatio*size(X,2)));if size(archive,2)>limit,[k,state]=local_random_subset(size(archive,2),limit,state);archive=archive(:,k);end
    hist=local_record_history(hist,g,X,f,targetV,targetFeas,valid,nEval,Fused,CRused,accepted);
    local_log_iter(log,g,X,f,targetV,targetFeas,valid,nEval,accepted,Fused,CRused,archive);
end
if bestTarget.exists,xBest=bestTarget.x;fBest=bestTarget.f;exitFlag=1;bestV=0;else,xBest=bestNear.x;fBest=bestNear.f;exitFlag=0;bestV=bestNear.v;end
output.iterations=opt.MaxIterations;output.functionEvaluations=nEval;output.feasible=logical(exitFlag);output.bestConstraintViolation=bestV;output.bestTarget=bestTarget;output.bestActive=bestNear;output.history=hist;output.finalPopulation=X;output.finalFitness=f;output.finalConstraintViolation=targetV;output.finalFeasible=targetFeas;output.optionsUsed=opt;output.optionsSource=src;output.initialization=initInfo;output.evaluationFailures=failures;output.stallEvents=stalls;output.boundary=boundary;output.rngStateFinal=state;
local_log(log,'SUMMARY',sprintf('iterations=%d; evaluations=%d; feasible=%d; best_f=%.17g; best_violation=%.17g; stall_events=%d; evaluation_failures=%d',opt.MaxIterations,nEval,exitFlag,fBest,bestV,numel(stalls),numel(failures)),true);
end

function [opt,src]=local_options(u,n)
if ~isfield(u,'MaxIterations')||~isfield(u,'EqualityTolerance'),error('LShade:options','MaxIterations and EqualityTolerance are required.');end
L.PopulationSizeInitial=18*n;L.PopulationSizeFinal=4;L.HistorySize=6;L.PBestFraction=.11;L.ArchiveRatio=1;L.MemoryInitialF=.5;L.MemoryInitialCR=.5;L.CauchyScale=.1;L.NormalScale=.1;L.MaximumScaleFactor=1;
D.InitialPopulation=[];D.InitializationMethod='lhs';D.BoundaryMethod='clip';D.RandomSeed=[];D.EvaluationFailure='reject';D.MaxRegenerationAttempts=n;D.StorePopulationHistory=false;D.Display='off';D.AntiStall=true;D.LogFile='';
opt=u;src=struct(); fn=fieldnames(L);for k=1:numel(fn),q=fn{k};if ~isfield(opt,q),opt.(q)=L.(q);src.(q)='literature';else,src.(q)='user';end,end
fn=fieldnames(D);for k=1:numel(fn),q=fn{k};if ~isfield(opt,q),opt.(q)=D.(q);src.(q)='default-documented';else,src.(q)='user';end,end
src.MaxIterations='user';src.EqualityTolerance='user';
if opt.PopulationSizeFinal<4||opt.PopulationSizeInitial<opt.PopulationSizeFinal,error('LShade:population','Require NPinitial >= NPfinal >= 4.');end
if any(opt.EqualityTolerance(:)<=0)||any(~isfinite(opt.EqualityTolerance(:))),error('LShade:tolerance','EqualityTolerance must be finite and > 0.');end
if ~any(strcmp(opt.InitializationMethod,{'lhs','sobol-jitter','mc'})),error('LShade:init','Invalid InitializationMethod.');end
if ~any(strcmp(opt.BoundaryMethod,{'clip','reflection','target-random','resample','mixed-strategy'})),error('LShade:bounds','Invalid BoundaryMethod.');end
if ~any(strcmp(opt.EvaluationFailure,{'reject','parent','regenerate'})),error('LShade:failure','Invalid EvaluationFailure.');end
end
function [X,state,info]=local_initialize(lb,ub,opt,state,N)
X0=opt.InitialPopulation;if isempty(X0),X0=zeros(numel(lb),0);end;if size(X0,1)~=numel(lb)||size(X0,2)>N,error('LShade:initpop','Invalid InitialPopulation.');end
if any(any(X0<lb(:,ones(1,size(X0,2)))))||any(any(X0>ub(:,ones(1,size(X0,2))))),error('LShade:initpop','InitialPopulation outside bounds.');end
m=N-size(X0,2);[U,state]=local_unit_design(numel(lb),m,opt.InitializationMethod,state);span=ub-lb;Xg=lb(:,ones(1,m))+span(:,ones(1,m)).*U;X=[X0,Xg];info.method=opt.InitializationMethod;info.userPoints=size(X0,2);info.generatedPoints=m;info.populationSize=N;
end
function [U,state]=local_unit_design(d,n,method,state)
if n==0,U=zeros(d,0);return;end
switch method
 case 'mc',[U,state]=de_rng_uniform([d,n],state);
 case 'lhs',U=zeros(d,n);for j=1:d,[r,state]=de_rng_uniform([1,n],state);[k,state]=de_rng_uniform([1,n],state);[~,p]=sort(k);U(j,p)=((0:n-1)+r)/n;end
 otherwise
  % Portable fallback until vendored Sobol direction numbers are supplied.
  warning('LShade:sobol','sobol-jitter uses portable LHS fallback until internal Sobol data are vendored.');[U,state]=local_unit_design(d,n,'lhs',state);
end
end
function E=local_eval_population(fun,X,p,tol,g)
N=size(X,2);E.f=inf(1,N);E.v=inf(1,N);E.feasible=false(1,N);E.valid=false(1,N);E.constraints=cell(1,N);E.failures=local_empty_failures();for i=1:N,[ev,fl]=local_eval(fun,X(:,i),p,tol,g,i);if fl.occurred,E.failures(end+1)=fl;else,E.f(i)=ev.f;E.v(i)=ev.v;E.feasible(i)=ev.feasible;E.valid(i)=true;E.constraints{i}=ev.constraints;end,end
end
function [ev,fl]=local_eval(fun,x,p,tol,g,i)
fl=local_failure(false,g,i,'','');ev=[];try,[fv,c,ceq]=fun(x,p);c=c(:);ceq=ceq(:);if ~isscalar(fv)||~isfinite(fv)||any(~isfinite(c))||any(~isfinite(ceq))||numel(ceq)~=numel(tol),fl=local_failure(true,g,i,'invalid-output','invalid f/c/ceq or tolerance size');return;end;[v,fe]=local_violation({c,ceq},tol);ev.f=fv;ev.v=v;ev.feasible=fe;ev.constraints={c,ceq};catch err,fl=local_failure(true,g,i,'objective-error',err.message);end
end
function [v,fe]=local_violation(con,tol),c=con{1};ceq=con{2};v=sum(max(0,c))+sum(max(0,abs(ceq)-tol(:)));fe=(v==0);end
function t=local_eq_schedule(tol,eps0,g,G)
% Geometric interpolation eps0 -> tol over the run (tol > 0); exactly tol at g=G.
t=tol.*(eps0./tol).^(1-min(g,G)/G);end
function [v,fe]=local_recompute(cells,tol,valid),v=inf(size(valid));fe=false(size(valid));for i=find(valid),[v(i),fe(i)]=local_violation(cells{i},tol);end,end
function [bt,bn,new]=local_update_elite(bt,bn,X,f,v,fe,val,cells)
new=false;ord=local_deb_order(f,v,fe,val);if isempty(ord),return;end;i=ord(1);if ~bn.exists||local_deb_better(f(i),v(i),fe(i),val(i),bn.f,bn.v,bn.feasible,true),bn=local_record(X(:,i),f(i),v(i),fe(i),cells{i});end
I=find(fe&val);if ~isempty(I),[~,k]=min(f(I));i=I(k);if ~bt.exists||f(i)<bt.f,bt=local_record(X(:,i),f(i),0,true,cells{i});new=true;end,end
end
function r=local_record(x,f,v,fe,c),r.exists=true;r.x=x;r.f=f;r.v=v;r.feasible=fe;r.constraints=c;end
function r=local_best_record(),r.exists=false;r.x=[];r.f=inf;r.v=inf;r.feasible=false;r.constraints={[],[]};end
function tf=local_deb_better(f1,v1,fe1,va1,f2,v2,fe2,va2),if va1~=va2,tf=va1;elseif ~va1,tf=false;elseif fe1~=fe2,tf=fe1;elseif fe1,tf=f1<f2;else,tf=v1<v2;end,end
function ord=local_deb_order(f,v,fe,val),K=[~val(:),val(:)&~fe(:),f(:)];K(~fe(:),3)=v(~fe(:));K(~val(:),3)=inf;[~,ord]=sortrows(K,[1 2 3]);ord=ord(:).';end
function w=local_success_weight(f0,v0,fe0,va0,f1,v1,fe1,va1),if ~va0&&va1||(~fe0&&fe1),w=1;elseif fe0&&fe1,w=max(realmin,abs(f0-f1));else,w=max(realmin,abs(v0-v1));end,end
function [idx,state]=local_rand_index(n,state),[u,state]=de_rng_uniform([1,1],state);idx=min(n,floor(u*n)+1);end
function [r1,r2,state]=local_indices(i,N,A,state),q=setdiff(1:N,i);[k,state]=local_rand_index(numel(q),state);r1=q(k);q=1:(N+A);q(q==i|q==r1)=[];[k,state]=local_rand_index(numel(q),state);r2=q(k);end
function x=local_union(X,A,k),if k<=size(X,2),x=X(:,k);else,x=A(:,k-size(X,2));end,end
function [v,state]=local_rand1(X,i,F,state),q=setdiff(1:size(X,2),i);[a,state]=local_rand_index(numel(q),state);r1=q(a);q(q==r1)=[];[a,state]=local_rand_index(numel(q),state);r2=q(a);q(q==r2)=[];[a,state]=local_rand_index(numel(q),state);r3=q(a);v=X(:,r1)+F*(X(:,r2)-X(:,r3));end
function [u,state]=local_cross(x,v,CR,state),[r,state]=de_rng_uniform(size(x),state);[j,state]=local_rand_index(numel(x),state);m=r<=CR;m(j)=true;u=x;u(m)=v(m);end
function [x,state,S]=local_repair(x,p,lb,ub,method,state,S),bad=x<lb|x>ub;if ~any(bad),return;end;S.repairedTrials=S.repairedTrials+1;S.repairedComponents=S.repairedComponents+sum(bad);S.byVariable=S.byVariable+bad;chosen=method;if strcmp(chosen,'mixed-strategy'),names={'clip','reflection','target-random','resample'};[k,state]=local_rand_index(4,state);chosen=names{k};end;switch chosen,case 'clip',x=min(max(x,lb),ub);case 'reflection',span=ub-lb;x=lb+mod(x-lb,2*span);q=x>ub;x(q)=ub(q)-(x(q)-ub(q));case 'target-random',[r,state]=de_rng_uniform(size(x),state);lo=x<lb;hi=x>ub;x(lo)=lb(lo)+r(lo).*(p(lo)-lb(lo));x(hi)=ub(hi)-r(hi).*(ub(hi)-p(hi));case 'resample',[r,state]=de_rng_uniform(size(x),state);x(bad)=lb(bad)+r(bad).*(ub(bad)-lb(bad));end;end
function [x,state]=local_cauchy(mu,s,state),while true,[u,state]=de_rng_uniform([1,1],state);x=mu+s*tan(pi*(u-.5));if x>0,return;end,end,end
function [x,state]=local_normal(mu,s,state),[z,state]=de_rng_normal([1,1],state);x=mu+s*z;end
function [mF,mCR,k]=local_reset_memory(opt),mF=opt.MemoryInitialF*ones(opt.HistorySize,1);mCR=opt.MemoryInitialCR*ones(opt.HistorySize,1);k=1;end
function [X,f,cells,v,fe,val,av,afe]=local_reduce(X,f,cells,v,fe,val,av,afe,N),o=local_deb_order(f,v,fe,val);q=o(1:N);X=X(:,q);f=f(q);cells=cells(q);v=v(q);fe=fe(q);val=val(q);av=av(q);afe=afe(q);end
function [k,state]=local_random_subset(n,m,state),[r,state]=de_rng_uniform([1,n],state);[~,p]=sort(r);k=p(1:m);end
function [X,f,cells,v,fe,val,state,nadd,failures]=local_hard_restart(fun,p,lb,ub,opt,elite,state,g,failures)
N=opt.PopulationSizeInitial;[U,state]=local_unit_design(numel(lb),N-1,opt.InitializationMethod,state);span=ub-lb;Xn=lb(:,ones(1,N-1))+span(:,ones(1,N-1)).*U;X=[elite.x,Xn];E=local_eval_population(fun,Xn,p,opt.EqualityTolerance,g);nadd=N-1;failures=[failures,E.failures];f=[elite.f,E.f];cells=[{elite.constraints},E.constraints];v=[elite.v,E.v];fe=[elite.feasible,E.feasible];val=[true,E.valid];end
function [diag,M,state]=local_diagnose(X,f,v,fe,val,cells,accepted,lb,ub,opt,state)
M=local_metrics(X,f,v,fe,val,accepted,[],[],zeros(size(X,1),0),lb,ub); if sum(fe&val)<size(X,2) && ~any(accepted),diag='constraint-bottleneck';return;end
span=ub-lb; Z=(X-lb(:,ones(1,size(X,2))))./span(:,ones(1,size(X,2)));
Zc=Z-mean(Z,2);s=svd(Zc,'econ');if isempty(s),rk=0;else,t=max(size(Zc))*eps(max(s));rk=sum(s>t);end;M.effectiveRank=rk;
if rk<min(size(Zc)),diag='population-collapse';return;end
[U,state]=local_unit_design(size(X,1),size(X,2),opt.InitializationMethod,state);span=ub-lb;C=lb(:,ones(1,size(U,2)))+span(:,ones(1,size(U,2))).*U;if local_max_novelty(C,X,lb,ub)>M.Dmin,diag='domain-undercoverage';else,diag='operator-stagnation';end
end
function [X,f,cells,tv,tfe,val,A,mF,mCR,midx,state,action,effective,nadd,failures,bOverride,useRand,restartG,restartNP]=local_soft_l2(diag,X,f,cells,tv,tfe,val,A,fun,p,lb,ub,opt,state,g,failures,restartG,restartNP)
[mF,mCR,midx]=local_reset_memory(opt);action='memory_reset';effective=true;nadd=0;bOverride=false;useRand=false;
switch diag
 case {'population-collapse','domain-undercoverage'}
   if size(X,2)<opt.PopulationSizeInitial
      m=opt.PopulationSizeInitial-size(X,2);[U,state]=local_unit_design(numel(lb),m,opt.InitializationMethod,state);span=ub-lb;Xn=lb(:,ones(1,m))+span(:,ones(1,m)).*U;E=local_eval_population(fun,Xn,p,opt.EqualityTolerance,g);nadd=m;failures=[failures,E.failures];X=[X,Xn];f=[f,E.f];cells=[cells,E.constraints];tv=[tv,E.v];tfe=[tfe,E.feasible];val=[val,E.valid];restartG=g;restartNP=size(X,2);action='population_regrowth+memory_reset';
   else
      [X,f,cells,tv,tfe,val,state,nadd,failures,effective]=local_maximin_repair(X,f,cells,tv,tfe,val,fun,p,lb,ub,opt,state,g,failures);action='maximin_coverage_repair+memory_reset';
   end
 case 'operator-stagnation',useRand=true;action='temporary_DE_rand_1+memory_reset';
 otherwise,action='memory_reset';
end
end
function [X,f,cells,v,fe,val,state,nadd,failures,effective]=local_maximin_repair(X,f,cells,v,fe,val,fun,p,lb,ub,opt,state,g,failures)
N=size(X,2);[U,state]=local_unit_design(size(X,1),N,opt.InitializationMethod,state);span=ub-lb;C=lb(:,ones(1,N))+span(:,ones(1,N)).*U;nadd=0;effective=false;old=local_dmin(X,lb,ub);
while ~isempty(C)
 d=zeros(1,size(C,2));for k=1:size(C,2),d(k)=local_nearest(C(:,k),X,lb,ub);end;[~,q]=max(d);cand=C(:,q);C(:,q)=[];[a,b]=local_closest_pair(X,lb,ub);kill=local_worse_pair(a,b,f,v,fe,val);[ev,fl]=local_eval(fun,cand,p,opt.EqualityTolerance,g,kill);nadd=nadd+1;if fl.occurred,failures(end+1)=fl;continue;end
 Xt=X;Xt(:,kill)=cand;new=local_dmin(Xt,lb,ub);if new>old,X=Xt;f(kill)=ev.f;cells{kill}=ev.constraints;v(kill)=ev.v;fe(kill)=ev.feasible;val(kill)=true;old=new;effective=true;else,break;end
end
end
function k=local_worse_pair(a,b,f,v,fe,val),if local_deb_better(f(a),v(a),fe(a),val(a),f(b),v(b),fe(b),val(b)),k=b;else,k=a;end,end
function [a,b]=local_closest_pair(X,lb,ub),N=size(X,2);D=inf(N);for i=1:N-1,for j=i+1:N,D(i,j)=norm((X(:,i)-X(:,j))./(ub-lb));end,end,[~,q]=min(D(:));[a,b]=ind2sub([N,N],q);end
function d=local_dmin(X,lb,ub),[a,b]=local_closest_pair(X,lb,ub);d=norm((X(:,a)-X(:,b))./(ub-lb));end
function d=local_nearest(x,X,lb,ub),d=inf;for i=1:size(X,2),d=min(d,norm((x-X(:,i))./(ub-lb)));end,end
function d=local_max_novelty(C,X,lb,ub),d=0;for k=1:size(C,2),d=max(d,local_nearest(C(:,k),X,lb,ub));end,end
function M=local_metrics(X,f,v,fe,val,acc,F,CR,A,lb,ub),M.populationSize=size(X,2);M.feasibleCount=sum(fe&val);M.feasibleFraction=M.feasibleCount/max(1,size(X,2));M.acceptanceRate=sum(acc)/max(1,numel(acc));I=fe&val;if any(I),M.bestF=min(f(I));else,M.bestF=NaN;end;I=val;if any(I),M.bestViolation=min(v(I));else,M.bestViolation=inf;end;if size(X,2)>1,M.Dmin=local_dmin(X,lb,ub);else,M.Dmin=NaN;end;M.Dmedian=NaN;M.effectiveRank=NaN;M.meanF=local_mean(F);M.meanCR=local_mean(CR);M.archiveSize=size(A,2);end
function m=local_mean(x),x=x(isfinite(x));if isempty(x),m=NaN;else,m=mean(x);end,end
function S=local_boundary_stats(n),S.repairedTrials=0;S.repairedComponents=0;S.byVariable=zeros(n,1);end
function h=local_history(G,full),h.iteration=zeros(1,G);h.fBest=nan(1,G);h.constraintViolationBest=nan(1,G);h.feasibleBest=false(1,G);h.populationSize=zeros(1,G);h.functionEvaluations=zeros(1,G);h.meanF=nan(1,G);h.meanCR=nan(1,G);h.acceptanceRate=zeros(1,G);if full,h.population=cell(1,G);end,end
function h=local_record_history(h,g,X,f,v,fe,val,ne,F,CR,acc),o=local_deb_order(f,v,fe,val);i=o(1);h.iteration(g)=g;h.fBest(g)=f(i);h.constraintViolationBest(g)=v(i);h.feasibleBest(g)=fe(i);h.populationSize(g)=size(X,2);h.functionEvaluations(g)=ne;h.meanF(g)=local_mean(F);h.meanCR(g)=local_mean(CR);h.acceptanceRate(g)=sum(acc)/max(1,numel(acc));if isfield(h,'population'),h.population{g}=X;end,end
function e=local_stall(g,l,d,a,eff,m),e.iteration=g;e.level=l;e.diagnosis=d;e.action=a;e.effective=logical(eff);e.metrics=m;e.details=struct();end
function s=local_empty_stalls(),s=struct('iteration',{},'level',{},'diagnosis',{},'action',{},'effective',{},'metrics',{},'details',{});end
function [x,ev,ok,state,n,failures]=local_regenerate(fun,p,lb,ub,tol,g,i,opt,state,failures),ok=false;n=0;x=[];ev=[];for k=1:opt.MaxRegenerationAttempts,[r,state]=de_rng_uniform(size(lb),state);x=lb+(ub-lb).*r;[ev,fl]=local_eval(fun,x,p,tol,g,i);n=n+1;if ~fl.occurred,ok=true;return;else,failures(end+1)=fl;end,end,end
function f=local_failure(o,g,i,t,m),f.occurred=o;f.iteration=g;f.individual=i;f.type=t;f.message=sprintf('Iteration %d, individual %d: %s',g,i,m);end
function f=local_empty_failures(),f=struct('occurred',{},'iteration',{},'individual',{},'type',{},'message',{});end
function L=local_log_open(name),L.enabled=false;L.fid=-1;if isempty(name),return;end;[fid,msg]=fopen(name,'w');if fid<0,warning('LShade:log','Logging disabled: %s',msg);return;end;L.enabled=true;L.fid=fid;end
function local_log_close(L),if L.enabled&&L.fid>0,fclose(L.fid);end,end
function local_log(L,type,msg,flush),if ~L.enabled,return;end;try,fprintf(L.fid,'[%s] %s\n',type,msg);if flush,fflush(L.fid);end;catch,warning('LShade:log','Log write failed; optimizer continues.');end,end
function local_log_best(L,g,b),if b.exists,local_log(L,'NEW-BEST',sprintf('iter=%d; f=%.17g; target_feasible=1; violation=0; x=%s',g,b.f,local_vec(b.x)),true);end,end
function local_log_stall(L,e),local_log(L,'ANTISTALL',sprintf('iter=%d; level=%s; diagnosis=%s; action=%s; effective=%d; NP=%d; feasible_frac=%.17g; acceptance=%.17g; Dmin=%.17g; rank=%.17g',e.iteration,e.level,e.diagnosis,e.action,e.effective,e.metrics.populationSize,e.metrics.feasibleFraction,e.metrics.acceptanceRate,e.metrics.Dmin,e.metrics.effectiveRank),true);end
function local_log_iter(L,g,X,f,v,fe,val,ne,acc,F,CR,A),I=fe&val;if any(I),bf=min(f(I));mf=mean(f(I));med=median(f(I));else,bf=NaN;mf=NaN;med=NaN;end;J=val;if any(J),mv=mean(v(J));md=median(v(J));else,mv=NaN;md=NaN;end;local_log(L,'ITER',sprintf('iter=%d; NP=%d; eval=%d; best_f=%.17g; feasible_frac=%.17g; mean_feasible_f=%.17g; median_feasible_f=%.17g; mean_violation=%.17g; median_violation=%.17g; acceptance=%.17g; mean_F=%.17g; mean_CR=%.17g; archive=%d',g,size(X,2),ne,bf,sum(I)/size(X,2),mf,med,mv,md,sum(acc)/numel(acc),local_mean(F),local_mean(CR),size(A,2)),false);end
function s=local_vec(x),s=sprintf('%.17g,',x);if ~isempty(s),s(end)=[];end,end
