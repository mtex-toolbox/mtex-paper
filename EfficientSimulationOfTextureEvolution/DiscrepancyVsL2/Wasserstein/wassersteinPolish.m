function [u,out] = wassersteinPolish(op,vop,r,u,E,basis,f,ori,upper,options)
% alternate gradient reconstruction and clipping before the final rescaling

out = struct('iterations',0,'converged',false,'objective',-Inf,'gap',Inf, ...
  'sampledGradientMax',Inf,'validationGradientMax',Inf,'scalingFactor',1,'time',0);
best = u; timer = tic;
for iteration = 0:options.maxIterations
  g = op.forward(u); v = vop.forward(u);
  if mod(iteration,10)==0 || iteration==options.maxIterations || ...
      toc(options.timer)>=options.maxTime
    p = SO3FunHarmonic(0,f.CS,f.SS); p.fhat = basis.toHarmonic(op.scale.*u);
    atomMax = 0;
    for first = 1:10000:numel(ori)
      values = norm(grad(p,rotation(ori(first:min(first+9999,numel(ori))))));
      atomMax = max(atomMax,max(values));
    end
    gridMax = max(sqrt(sum(g.^2,2)));
    validationMax = max([sqrt(sum(v.^2,2));atomMax]);
    extraMax = max([0;sqrt(sum(reshape(E*u,3,[]).^2,1))']);
    scale = max([1,gridMax,validationMax,extraMax]);
    objective = r'*u/scale;
    if objective>out.objective
      best = u/scale; out.objective = objective; out.gap = upper-objective;
      out.sampledGradientMax = gridMax/scale;
      out.validationGradientMax = validationMax/scale; out.scalingFactor = scale;
    end
    out.iterations = iteration;
    if out.gap>=-1e-8 && out.gap<=options.tolerance*max(1,abs(out.objective))
      out.converged = true; break
    end
    if toc(options.timer)>=options.maxTime, break; end
  end
  if iteration==options.maxIterations, break; end
  % Both quadrature gradients have identity normal operator. Their average
  % reconstructs the gradient-space projection of the two clipped fields.
  u = (op.adjoint(g./max(1,sqrt(sum(g.^2,2)))) + ...
    vop.adjoint(v./max(1,sqrt(sum(v.^2,2)))))/2;
end
u = best; out.time = toc(timer);
end
