function [u,state,out] = wassersteinADMM(op,r,E,state,options)
% split gradient constraints, using quadrature isometry and a small Woodbury solve

K = numel(r); w = op.weights; mu = 1/max(1,K);
rnorm = norm(r); b = r/rnorm;
if isempty(E)
  R = [];
else
  R = chol(eye(size(E,1))+mu*(E*E'));
end
if isempty(state)
  state = struct('u',zeros(K,1),'v',zeros(numel(w),3),'z',zeros(numel(w),3), ...
    've',zeros(0,1),'ze',zeros(0,1),'rho',1);
end
if numel(state.ve)<size(E,1)
  vnew = E*state.u;
  vnew = reshape(project(reshape(vnew,3,[])'),[],3)';
  state.ve(end+1:size(E,1),1) = vnew(numel(state.ve)+1:end);
  state.ze(end+1:size(E,1),1) = 0;
end
out = struct('status','iteration_limit','iterations',0,'dualityGap',Inf, ...
  'primalResidual',Inf,'dualResidual',Inf,'sampledGradientMax',Inf, ...
  'dualObjective',Inf,'rawSampledObjective',0,'sampledObjective',0);
u = state.u;
for iteration = 1:options.maxIterations
  oldv = state.v; oldve = state.ve;
  rhs = b/state.rho + adjoint(state.v-state.z,state.ve-state.ze);
  state.u = normalSolve(rhs);
  g = op.forward(state.u); ge = E*state.u;
  relaxed = 1.5*g-.5*oldv; relaxede = 1.5*ge-.5*oldve;
  state.v = project(relaxed+state.z);
  state.ve = reshape(project(reshape(relaxede+state.ze,3,[])')',[],1);
  state.z = state.z+relaxed-state.v;
  state.ze = state.ze+relaxede-state.ve;
  if iteration==1 || mod(iteration,options.checkInterval)==0 || ...
      iteration==options.maxIterations || toc(options.timer)>=options.maxTime
    largest = max([sqrt(sum(g.^2,2));sqrt(sum(reshape(ge,3,[]).^2,1))']);
    u = state.u/max(1,largest);
    yg = state.rho*state.z; ye = state.rho*state.ze;
    % repair the dual equality before reporting a sampled primal-dual gap
    correction = normalSolve(b-adjoint(yg,ye));
    yg = yg+op.forward(correction); ye = ye+E*correction;
    dualResidual = norm(adjoint(yg,ye)-b);
    upper = rnorm*(sum(w.*sqrt(sum(yg.^2,2))) + mu*sum(sqrt(sum(reshape(ye,3,[]).^2,1))));
    objective = r'*u;
    primalResidual = sqrt(sum(w.*sum((g-state.v).^2,2))+mu*norm(ge-state.ve)^2);
    dualStep = state.rho*norm(adjoint(state.v-oldv,state.ve-oldve));
    out.iterations = iteration; out.dualityGap = upper-objective;
    out.primalResidual = primalResidual; out.dualResidual = dualResidual*rnorm;
    out.sampledGradientMax = largest; out.dualObjective = upper;
    out.rawSampledObjective = r'*state.u; out.sampledObjective = objective;
    if dualResidual<1e-7 && out.dualityGap>=-1e-8*max(1,rnorm) && ...
        out.dualityGap<=options.tolerance*max(1,abs(objective))
      out.status = 'converged'; break
    end
    if toc(options.timer)>=options.maxTime, out.status = 'time_limit'; break; end
    if primalResidual>10*dualStep && state.rho<1e3
      state.rho = state.rho*2; state.z = state.z/2; state.ze = state.ze/2;
    elseif dualStep>10*primalResidual && state.rho>1e-3
      state.rho = state.rho/2; state.z = state.z*2; state.ze = state.ze*2;
    end
  end
end

  function x = normalSolve(x)
    if ~isempty(E), x = x-mu*(E'*(R\(R'\(E*x)))); end
  end

  function x = adjoint(v,ve)
    x = op.adjoint(v)+mu*(E'*ve);
  end
end

function v = project(v)
v = v./max(1,sqrt(sum(v.^2,2)));
end
