function [d,info] = wassersteinMatrixFree(f,ori,w,density,levels,info,varargin)
% matrix-free reference-grid ADMM with adaptive point constraints
%
% density is empty for a weighted point set in ori, and a harmonic second
% measure otherwise; ori is then an empty orientation list.

mem = get_option(varargin,'memoryLimit',512*1024^2);
rounds = get_option(varargin,'maxRefinements',5);
tol = get_option(varargin,'gradientTolerance',1e-5);
iterations = get_option(varargin,'maxIterations',1000);
timeLimit = get_option(varargin,'maxTime',120);
solverTol = get_option(varargin,'solverTolerance',1e-4);
checkInterval = get_option(varargin,'checkInterval',20);
numNew = get_option(varargin,'numNewConstraints',64);
polishIterations = get_option(varargin,'maxPolishIterations',100);
validateattributes(polishIterations,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(iterations,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(timeLimit,{'numeric'},{'scalar','positive','finite'});
validateattributes(solverTol,{'numeric'},{'scalar','positive','finite'});
validateattributes(checkInterval,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(numNew,{'numeric'},{'scalar','integer','positive','finite'});
% Part of the budget belongs to the polish. Its guard below is
% toc(stageTimer)<timeLimit, which an ADMM that ran out of time can never
% satisfy, so without a reserve a stage that exhausts maxTime returns NaN
% however good its candidate is - at bandwidth 48 that is every stage. A
% stage that converges inside its budget never reaches the reserve.
solveLimit = timeLimit;
if polishIterations>0, solveLimit = 0.75*timeLimit; end
useEmbedding = get_option(varargin,'embeddingBound',true);
embeddingOnly = check_option(varargin,'embeddingOnly');
signed = check_option(varargin,'signed');
isDensity = ~isempty(density);
d = NaN; info.history = struct([]); previous = [];
Lmax = max(levels);
if 128*deg2dim(Lmax+1)>mem
  info.status = 'memory_limit'; info.lastBandwidth = Lmax; return
end
timer = tic;
if isDensity
  moments = density; moments.bandwidth = Lmax;
else
  moments = SO3FunHarmonic.adjoint(ori,w,'bandwidth',Lmax,'cutoffParameter',6,'silent');
end
momentTime = toc(timer);
for L = levels(:).'
  d = NaN; info.lastBandwidth = L;
  basis = wassersteinBasis(L,f); K = basis.dimension;
  r = basis.fromHarmonic(moments.fhat)-basis.fromHarmonic(f.fhat);
  info.basis = basis; info.basis.momentDifference = r;
  map = []; invMap = [];
  if useEmbedding
    if isDensity
      second = {density};
    else
      second = {ori,'weights',w};
    end
    [~,low] = wasserstein(f,second{:},'bandwidth',min(L,6), ...
      'embeddingOnly','solver','coneprog','memoryLimit',mem);
    info.embedding = low.embedding;
    if strcmp(low.embedding.status,'available')
      H = low.basis.coefficients*low.embedding.coefficientMap;
      map = basis.fromHarmonic(H);
      invMap = pinv(map,1e-10*max(1,norm(map,2)));
      er = map'*r; nr = norm(er); kappa = low.embedding.lipschitzConstant;
      info.embedding.coefficientMap = map; info.embedding.meanDifference = er;
      info.embedding.lowerBound = nr/kappa;
      if nr>0
        p = potential(basis,map*(er/(kappa*nr)),f);
        info.embedding.potential = p;
        if info.embedding.lowerBound>info.lowerBound
          info.lowerBound = info.embedding.lowerBound; info.bestFeasiblePotential = p;
          info.boundMethod = 'embedding_mean';
        end
      end
    end
  end
  if embeddingOnly
    info.status = 'embedding_bound_only';
    if ~strcmp(info.embedding.status,'available'), info.status = 'embedding_unavailable'; end
    continue
  end
  if K==0 || all(r==0)
    d = 0; info.status = 'zero_spectral_discrepancy'; info.lastSampledObjective = 0;
    info.lastCandidatePotential = potential(basis,zeros(K,1),f);
    info.lastCandidateBandwidth = L; continue
  end
  N = get_option(varargin,'gridBandwidth',max(1,L));
  validateattributes(N,{'numeric'},{'scalar','integer','finite','>=',L});
  [~,N] = quadratureSO3Grid.adjust_bandwidth(N,f.CS,stripSym(f.SS));
  if gridBytes(N,L,f)>mem, info.status = 'memory_limit'; break; end
  Q = get_option(varargin,'constraintGrid',[]);
  if isempty(Q), Q = quadratureSO3Grid(N,f.CS,stripSym(f.SS),'ClenshawCurtis'); end
  assert(isa(Q,'quadratureSO3Grid') && strcmp(Q.scheme,'ClenshawCurtis') && Q.bandwidth>=L, ...
    'MTEX:wasserstein:constraintGrid','matrixFree requires a ClenshawCurtis grid with bandwidth >= potential bandwidth.');
  derivativeFrame = SO3FunHarmonic(0,f.CS,stripSym(f.SS));
  ensureCompatibleSymmetries(derivativeFrame,Q);
  checkRotations(Q);
  N = Q.bandwidth;
  baseBytes = gridBytes(N,L,f);
  if baseBytes>mem, info.status = 'memory_limit'; break; end
  op = wassersteinOperator(basis,f,Q); Q = op.grid; info.operator = op; b = op.scale.*r;
  E = zeros(0,K); extra = ori([]); state = [];
  if ~isempty(previous)
    u = basis.fromHarmonic(previous.fhat)./op.scale;
    v = op.forward(u); v = v./max(1,sqrt(sum(v.^2,2)));
    state = struct('u',u,'v',v,'z',zeros(size(v)), ...
      've',zeros(0,1),'ze',zeros(0,1),'rho',1);
  end
  stageTimer = tic; usedIterations = 0;
  V = get_option(varargin,'validationGrid',[]);
  if isempty(V)
    NV = N+max(2,ceil(L/4));
    [~,NV] = quadratureSO3Grid.adjust_bandwidth(NV,f.CS,stripSym(f.SS));
    if gridBytes(NV,L,f)+48*numel(Q)>mem
      info.status = 'memory_limit'; break
    end
    V = quadratureSO3Grid(NV,f.CS,stripSym(f.SS),'ClenshawCurtis');
  else
    assert(isa(V,'orientation') && ~isempty(V), ...
      'MTEX:wasserstein:validationGrid','validationGrid must contain orientations.');
    ensureCompatibleSymmetries(f,V);
    checkRotations(V);
  end
  checkDensity(f,V,ori,signed);
  if isDensity, checkDensity(density,V,ori,signed); end
  for round = 1:rounds
    roundIterations = iterations-usedIterations;
    if round<rounds, roundIterations = min(roundIterations,ceil(iterations/rounds)); end
    % Reserve half the requested gap for independent validation and rescaling.
    options = struct('maxIterations',roundIterations,'maxTime',solveLimit, ...
      'timer',stageTimer,'tolerance',solverTol/2,'checkInterval',checkInterval);
    [u,state,out] = wassersteinADMM(op,b,E,state,options);
    usedIterations = usedIterations+out.iterations;
    c = op.scale.*u; p = potential(basis,c,f);
    validationTimer = tic;
    [validationMax,added] = validate(p,V,ori,extra,numNew,tol);
    validationTime = toc(validationTimer);
    % A validated rescaling may already meet the sampled optimization tolerance.
    validationScale = max(1,validationMax);
    scaledObjective = (r'*c)/validationScale;
    scaledGap = out.dualObjective-scaledObjective;
    if out.dualResidual<1e-8 && scaledGap>=-1e-8 && ...
        scaledGap<=solverTol*max(1,abs(scaledObjective))
      c = c/validationScale; p = potential(basis,c,f);
      validationMax = validationMax/validationScale;
      out.sampledObjective = scaledObjective; out.dualityGap = scaledGap;
      out.status = 'converged';
    else
      validationScale = 1;
    end
    sampledMax = out.sampledGradientMax/max(1,out.sampledGradientMax)/validationScale;
    % A few local peaks can make uniform scaling unnecessarily expensive.
    % Polish only the last unsuccessful candidate - the one of the final
    % round, of an exhausted iteration budget, or of an ADMM that ran into
    % solveLimit - within the reserve the same time budget keeps for it.
    if (round==rounds || usedIterations>=iterations || ...
        strcmp(out.status,'time_limit')) && polishIterations>0 && ...
        ~(strcmp(out.status,'converged') && validationMax<=1+tol) && ...
        out.dualResidual<1e-8 && toc(stageTimer)<timeLimit && ...
        isa(V,'quadratureSO3Grid') && strcmp(V.scheme,'ClenshawCurtis') && V.bandwidth>=L && ...
        gridBytes(V.bandwidth,L,f)+96*numel(Q)+16*numel(E)<=mem
      vop = wassersteinOperator(basis,f,V);
      polishOptions = struct('maxIterations',polishIterations,'timer',stageTimer, ...
        'maxTime',timeLimit,'tolerance',solverTol);
      raw = u*max(1,out.sampledGradientMax);
      [polished,polish] = wassersteinPolish(op,vop,b,raw,E,basis,f,ori, ...
        out.dualObjective,polishOptions);
      out.polish = polish;
      if polish.converged
        c = op.scale.*polished; p = potential(basis,c,f);
        sampledMax = polish.sampledGradientMax;
        validationMax = polish.validationGradientMax; validationScale = 1;
        out.sampledObjective = polish.objective; out.dualityGap = polish.gap;
        out.status = 'converged';
      end
    end
    info.lastCandidatePotential = p; info.lastCandidateBandwidth = L;
    info.lastSampledObjective = r'*c; previous = p;
    [bound,method,analytic,embeddingBound] = gradientBound(c,basis,map,invMap,info.embedding);
    lower = max(0,info.lastSampledObjective/max(1,bound));
    if lower>info.lowerBound
      info.lowerBound = lower; info.bestFeasiblePotential = potential(basis,c/max(1,bound),f);
      info.boundMethod = method;
    end
    info.status = out.status;
    if strcmp(out.status,'converged')
      if validationMax<=1+tol
        info.status = 'sampled_validation'; d = info.lastSampledObjective;
      else
        info.status = 'refinement_limit';
      end
    end
    entry = struct('bandwidth',L,'nCoefficients',K,'nConstraints',numel(Q)+numel(extra), ...
      'round',round,'iterations',usedIterations,'sampledObjective',info.lastSampledObjective, ...
      'sampledGradientMax',sampledMax, ...
      'validationGradientMax',validationMax,'globalGradientBound',bound, ...
      'scalingFactor',max(1,bound),'stageLowerBound',lower,'bestLowerBound',info.lowerBound, ...
      'status',info.status,'momentTime',momentTime,'solveTime',toc(stageTimer), ...
      'validationTime',validationTime,'validationScalingFactor',validationScale,'solverOutput',out, ...
      'analyticGradientBound',analytic,'embeddingGradientBound',embeddingBound, ...
      'boundMethod',method,'estimatedBytes',baseBytes+16*numel(E), ...
      'gridBandwidth',N,'nValidationPoints',numel(V)+numel(ori), ...
      'validationGridDescription','independent grid and all input orientations');
    info.history = [info.history;entry];
    if isfinite(d) || strcmp(out.status,'time_limit') || round==rounds, break; end
    if usedIterations>=iterations
      info.status = 'iteration_limit'; info.history(end).status = info.status; break
    end
    if toc(stageTimer)>=timeLimit
      info.status = 'time_limit'; info.history(end).status = info.status; break
    end
    rows = size(E,1)+3*numel(added);
    if baseBytes+16*rows*K+24*rows^2>mem
      info.status = 'memory_limit'; info.history(end).status = info.status; break
    end
    if ~isempty(added)
      E = [E;op.points(added)]; extra = [extra;added]; %#ok<AGROW>
    end
  end
end
end

function p = potential(basis,c,f)
p = SO3FunHarmonic(0,f.CS,f.SS); p.fhat = basis.toHarmonic(c);
end

function [bound,method,analytic,eb] = gradientBound(c,basis,map,invMap,embeddingInfo)
analytic = degreeBound(c,basis.degrees); bound = analytic; eb = NaN;
method = 'analytic_degree_bound';
if ~isempty(map)
  a = invMap*c;
  eb = embeddingInfo.lipschitzConstant*norm(a)+degreeBound(c-map*a,basis.degrees);
  if eb<bound, bound = eb; method = 'embedding_plus_degree_bound'; end
end
end

function b = degreeBound(c,degrees)
b = 0;
for l = unique(degrees).'
  b = b + sqrt(l*(l+1))*(2*l+1)*norm(c(degrees==l));
end
end

function n = gridBytes(N,L,f)
N = N+max(1,f.CS.multiplicityZ);
full = (2*N+2)^2*(4*N)/max(1,f.CS.multiplicityZ);
n = 96*deg2dim(L+1)+144*full;
end

function checkDensity(f,Q,ori,signed)
if signed, return; end
if isa(Q,'quadratureSO3Grid')
  p = f; p.SS = stripSym(f.SS); v = eval(p,Q);
  assert(all(isfinite(v(:))) && min(real(v(:)))>=-1e-10, ...
    'MTEX:wasserstein:negativeODF','ODF is negative or nonfinite on validation points.');
else
  for first = 1:10000:numel(Q)
    v = eval(f,Q(first:min(first+9999,numel(Q))));
    assert(all(isfinite(v(:))) && min(real(v(:)))>=-1e-10, ...
      'MTEX:wasserstein:negativeODF','ODF is negative or nonfinite on validation points.');
  end
end
if isempty(ori), return; end
v = eval(f,ori);
assert(all(isfinite(v(:))) && min(real(v(:)))>=-1e-10, ...
  'MTEX:wasserstein:negativeODF','ODF is negative or nonfinite at input orientations.');
end

function [largest,added] = validate(p,Q,ori,extra,limit,tol)
g = grad(p,'skipSymmetrise');
if isa(Q,'quadratureSO3Grid') && isscalar(Q.SS.properGroup.rot)
  values = eval(g.SO3F,Q); nv = sqrt(sum(real(values).^2,2));
else
  nv = pointNorm(g,Q);
end
no = pointNorm(g,ori);
allNorms = [nv(:);no(:)]; largest = max(allNorms);
[values,ix] = maxk(allNorms,min(numel(allNorms),4*limit));
ix = ix(values>1+tol);
a = ix(ix<=numel(Q)); b = ix(ix>numel(Q))-numel(Q);
q = orientation([rotation(Q(a));rotation(ori(b))],p.CS,p.SS);
keep = false(numel(q),1);
for j = 1:numel(q)
  if all(angle(q(j),extra)>1e-7) && all(angle(q(j),q(keep))>1e-7)
    keep(j) = true;
    if nnz(keep)>=limit, break; end
  end
end
added = q(keep);
end

function nv = pointNorm(g,q)
nv = zeros(numel(q),1);
for first = 1:10000:numel(q)
  ix = first:min(first+9999,numel(q));
  v = eval(g,rotation(q(ix))); nv(ix) = norm(v);
end
end

function checkRotations(q)
assert(all(isfinite(q.a(:))) && all(isfinite(q.b(:))) && ...
  all(isfinite(q.c(:))) && all(isfinite(q.d(:))) && ~any(q.i(:)) && ...
  all(abs(q.a(:).^2+q.b(:).^2+q.c(:).^2+q.d(:).^2-1)<1e-8), ...
  'MTEX:wasserstein:input','Grid points must be finite proper unit rotations.');
end
