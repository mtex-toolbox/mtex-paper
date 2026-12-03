function [d,info] = wasserstein(f,ori,varargin)
% Spectral approximation of the quotient geodesic Wasserstein-1 distance.
%
% Syntax
%   [d,info] = wasserstein(odf,ori)
%   [d,info] = wasserstein(odf,ori,'weights',w,'bandwidth',[2 4])
%   [~,info] = wasserstein(odf,ori,'embeddingOnly')
%   [d,info] = wasserstein(odf1,odf2)
%
% Input
%  odf  - scalar real nonnegative @SO3FunHarmonic, mean(odf)=1
%  ori  - nonempty @orientation list with matching CS, SS and frames
%  odf2 - second measure as a density instead of a weighted point set:
%         scalar real nonnegative @SO3Fun, mean(odf2)=1, same symmetries.
%         See wassersteinFun for that use.
%
% Output
%  d    - sampled spectral approximation in radians, NOT a guaranteed bound;
%         NaN with embeddingOnly or if the final stage fails/exhausts resources
%  info - lowerBound, bestFeasiblePotential, lastCandidatePotential, history,
%         status and numerical diagnostics. Potentials support eval and grad.
%
% Options
%  weights          - nonnegative masses, normalized to sum one
%  bandwidth        - increasing nonnegative integer list (default [2 4])
%  solver           - 'auto' (default), 'coneprog', or 'matrixFree'; auto uses
%                     matrixFree when the largest potential bandwidth exceeds 8
%  constraintGrid   - coneprog: orientations, default CC at degree 2*L;
%                     matrixFree: CC quadrature grid, bandwidth at least L,
%                     matching CS and trivial SS
%  validationGrid   - orientations; default GL at 4*L for coneprog, denser CC
%                     for matrixFree. All input orientations are also checked.
%  maxRefinements   - maximum solves per bandwidth (default 5)
%  gradientTolerance - sampled feasibility tolerance (default 1e-5)
%  memoryLimit      - estimated explicit storage limit in bytes (512 MiB)
%  batchSize        - maximum points per evaluation batch (default 256)
%  embeddingBound   - use embedding witnesses and gradient bounds (default true)
%  gridBandwidth    - matrixFree reference CC bandwidth (default L, adjusted
%                     for symmetry); only its cyclic crystal reduction is used
%  maxIterations    - matrixFree ADMM iteration budget per bandwidth (1000)
%  maxPolishIterations - final gradient-clipping/reconstruction steps (100);
%                     uses the remaining maxTime budget, 0 disables polishing
%  maxTime          - matrixFree solve budget per bandwidth in seconds (120);
%                     the ADMM rounds get three quarters of it and the polish
%                     the rest, so that a stage which exhausts its time still
%                     reaches the step that makes its candidate feasible;
%                     setup and final validation may add overhead
%  solverTolerance  - matrixFree sampled primal-dual gap tolerance (1e-4 radians
%                     below objective one; relative above one)
%  checkInterval    - matrixFree convergence check interval (default 20)
%  numNewConstraints - maximum added points per refinement (default 64)
%  solverOptions    - coneprog only: optimoptions('coneprog',...), default feasibility and
%                     optimality tolerances 1e-10; Optimization Toolbox required
%
% Flags
%  embeddingOnly - return info.lowerBound and its potential without an SOCP;
%                  d is NaN. The bandwidth must include the full embedding.
%  signed        - skip the sampled nonnegativity checks of the densities. The
%                  dual value is then the Kantorovich-Rubinstein norm of the
%                  signed difference, which is W1 only if both are measures.
%                  Band-limited ODFs ring, so this is the escape hatch for a
%                  truncated density that dips slightly below zero.
%
% Description
% Uses normalized Haar measure and proper CS/SS rotations. The ground cost
% is the minimum symmetry-equivalent misorientation angle. No smoothing of
% atoms or quadrature of the harmonic objective is used. The ODF must be
% nonnegative everywhere; sampled checks cannot prove this input contract.
% No grain-exchange (antipodal) quotient is imposed on the potential.
%
% If the second argument is an @SO3Fun the second measure is a density
% instead of a weighted point set. Nothing else changes: the dual problem,
% the gradient constraints and every bound are the same, only the moments
% of the second measure are read off its harmonic coefficients instead of
% being accumulated over atoms. A non-harmonic @SO3Fun is converted at the
% largest requested potential bandwidth, which is exact for the degrees the
% functional sees. Both measures are then band-limited objects, so the
% moment difference is exact and no quadrature error enters.
%
% info.lowerBound is the objective of an analytically scaled feasible
% potential or a mean-embedding witness. info.boundMethod identifies the
% winning certificate; info.embedding describes the embedding conversion.
% The embedding uses its tensor differential normalization, averaged over SS.
% Unsupported embeddings or insufficient bandwidth retain the degree bound.
% The analytic bound is evaluated in double precision, without
% formal roundoff certification. The sampled objective need not bound full
% W1 in either direction. Zero retained moments do not imply equal measures.
% Divide distances by degree to display degrees.
%
% matrixFree uses factored real harmonic coordinates, fast gradient transforms
% and degree preconditioning. It does not require Optimization Toolbox. Its
% info.basis provides toHarmonic/fromHarmonic maps instead of a dense
% coefficients matrix. info.operator exposes the preconditioned gradient and
% its Haar-weighted adjoint. history.solverOutput reports the sampled duality
% gap, which does not include bandwidth truncation or off-grid error. A time
% or iteration limit returns NaN while retaining the candidate and lower bound.
%
% See also
% wassersteinFun SO3FunHarmonic/grad SO3Fun/discrepancy

levels = get_option(varargin,'bandwidth',[2 4]);
assert(isnumeric(levels) && isreal(levels) && isvector(levels) && ~isempty(levels) && ...
  all(isfinite(levels)) && all(levels>=0) && all(levels==fix(levels)) && all(diff(levels)>0), ...
  'MTEX:wasserstein:bandwidth','Bandwidths must be increasing nonnegative integers.');
levels = double(levels);
signed = check_option(varargin,'signed');
[f,realityCorrection,mass] = checkDensityInput(f,'ODF');

% the second measure is either a weighted point set or a second density
isDensity = isa(ori,'SO3Fun');
if isDensity
  assert(isscalar(ori),'MTEX:wasserstein:input','Expected a scalar second ODF.');
  assert(~check_option(varargin,'weights'),'MTEX:wasserstein:weights', ...
    'Sample weights describe atoms and do not apply to a second ODF.');
  ensureCompatibleSymmetries(f,ori);
  g = ori;
  if ~isa(g,'SO3FunHarmonic'), g = SO3FunHarmonic(g,'bandwidth',max(levels)); end
  [g,secondCorrection,secondMass] = checkDensityInput(g,'second ODF');
  assert(sameGroup(f.CS,g.CS) && sameGroup(f.SS,g.SS), ...
    'MTEX:wasserstein:symmetry','The proper symmetry operations must match.');
  ori = emptyOrientation(f); w = zeros(0,1);
  weightScale = 1; weightSum = 1;
else
  g = [];
  assert(isa(ori,'orientation') && ~isempty(ori) && ~ori.antipodal, ...
    'MTEX:wasserstein:input','Expected nonempty, non-antipodal orientations.');
  ensureCompatibleSymmetries(f,ori);
  checkPoints(ori,f);
  weights = get_option(varargin,'weights',ones(numel(ori),1));
  assert(isnumeric(weights) && isreal(weights) && numel(weights)==numel(ori) && ...
    all(isfinite(weights(:))) && all(weights(:)>=0) && any(weights(:)>0), ...
    'MTEX:wasserstein:weights','Invalid sample weights.');
  weights = double(weights);
  weightScale = max(weights(:));
  w = weights(:)/weightScale; weightSum = sum(w); w = w/weightSum;
  ori = ori(:);
end
rounds = get_option(varargin,'maxRefinements',5);
batch = get_option(varargin,'batchSize',256);
mem = get_option(varargin,'memoryLimit',512*1024^2);
tol = get_option(varargin,'gradientTolerance',1e-5);
useEmbedding = get_option(varargin,'embeddingBound',true);
embeddingOnly = check_option(varargin,'embeddingOnly');
validateattributes(useEmbedding,{'logical','numeric'},{'scalar','binary'});
assert(~embeddingOnly || useEmbedding,'MTEX:wasserstein:embedding', ...
  'embeddingOnly requires embeddingBound.');
validateattributes(rounds,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(batch,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(mem,{'numeric'},{'scalar','positive','finite'});
validateattributes(tol,{'numeric'},{'scalar','nonnegative','finite'});
zero = makePotential(0,f);
normalization = struct('realityCorrection',realityCorrection,'odfMass',mass, ...
  'weightScale',weightScale,'scaledWeightSum',weightSum);
if isDensity
  normalization.secondRealityCorrection = secondCorrection;
  normalization.secondOdfMass = secondMass;
end
info = struct('lowerBound',0,'bestFeasiblePotential',zero, ...
  'lastCandidatePotential',zero,'lastSampledObjective',NaN,'lastBandwidth',0,'lastCandidateBandwidth',0, ...
  'status','not_started','boundMethod','analytic_degree_bound', ...
  'numericalGuarantee','analytic_bound_evaluated_in_float64', ...
  'inputNormalization',normalization, ...
  'CS',f.CS,'SS',f.SS,'history',struct([]),'embedding',struct('status','disabled'));
if isDensity, info.secondMeasure = 'density'; else, info.secondMeasure = 'atoms'; end
solver = validatestring(get_option(varargin,'solver','auto'),{'auto','coneprog','matrixFree'});
if strcmp(solver,'auto')
  if max(levels)>8, solver = 'matrixFree'; else, solver = 'coneprog'; end
end
info.solver = solver;
if strcmp(solver,'matrixFree')
  [d,info] = wassersteinMatrixFree(f,ori,w,g,levels,info,varargin{:});
  return
end
embeddingMap = []; embeddingInverse = [];
d = NaN; blocks = {}; gradients = {}; residual = []; degrees = []; momentTime = 0;
for L = levels(:).'
  info.lastBandwidth = L; d = NaN;
  stageClock = tic;
  % budget dense degree projectors before allocating them
  if 64*(2*L+1)^4 + 16*deg2dim(L+1)^2 > mem
    info.status = 'memory_limit';
    info.history = [info.history; record(L,NaN,0,0,NaN,NaN,NaN,NaN,NaN, ...
      info.lowerBound,info.status,momentTime,0,0,struct)];
    break
  end
  for l = numel(blocks)+1:L
    B = degreeBasis(l,f);
    blocks{l} = B; %#ok<AGROW>
    ix = deg2dim(l)+1:deg2dim(l+1);
    fh = zeros(numel(ix),1);
    present = ix<=numel(f.fhat); fh(present) = f.fhat(ix(present));
    moments = zeros(size(B,2),1);
    if isDensity
      % the moments of a density are its harmonic coefficients
      gh = zeros(numel(ix),1);
      present = ix<=numel(g.fhat); gh(present) = g.fhat(ix(present));
      moments = real(B'*gh);
    elseif ~isempty(B)
      p = makePotential([zeros(deg2dim(l),size(B,2)); B],f);
      for first = 1:batch:numel(ori)
        j = first:min(first+batch-1,numel(ori));
        values = reshape(real(eval(p,rotation(ori(j)),'noNFFT')),numel(j),[]);
        moments = moments + values'*w(j);
      end
    end
    residual = [residual; moments-real(B'*fh)]; %#ok<AGROW>
    degrees = [degrees; repmat(l,size(B,2),1)]; %#ok<AGROW>
  end
  momentTime = momentTime + toc(stageClock);
  K = numel(residual);
  T = zeros(deg2dim(L+1),K); offset = 0;
  for l = 1:L
    nk = size(blocks{l},2);
    T(deg2dim(l)+1:deg2dim(l+1),offset+(1:nk)) = blocks{l}; offset = offset+nk;
  end
  info.basis = struct('coefficients',T,'degrees',degrees,'momentDifference',residual);
  if useEmbedding
    if ~strcmp(info.embedding.status,'available')
      [embeddingMap,info.embedding] = wassersteinEmbedding(T,degrees,f,batch,mem);
      if strcmp(info.embedding.status,'available')
        embeddingInverse = pinv(embeddingMap,1e-10*max(1,norm(embeddingMap,2)));
      end
    else
      embeddingMap(end+1:K,:) = 0;
      embeddingInverse(:,end+1:K) = 0;
    end
    if strcmp(info.embedding.status,'available')
      er = embeddingMap'*residual; nr = norm(er);
      kappa = info.embedding.lipschitzConstant;
      info.embedding.lowerBound = nr/kappa;
      info.embedding.coefficientMap = embeddingMap; info.embedding.meanDifference = er;
      info.embedding.potential = zero;
      if nr>0
        info.embedding.potential = makePotential(T*(embeddingMap*(er/(kappa*nr))),f);
      end
      if info.embedding.lowerBound>info.lowerBound
        info.lowerBound = info.embedding.lowerBound;
        info.bestFeasiblePotential = info.embedding.potential;
        info.boundMethod = 'embedding_mean';
      end
    end
  end
  if embeddingOnly
    info.status = 'embedding_bound_only';
    if ~strcmp(info.embedding.status,'available'), info.status = 'embedding_unavailable'; end
    entry = record(L,K,0,0,NaN,NaN,NaN,NaN,NaN,info.lowerBound, ...
      info.status,momentTime,0,0,struct);
    entry.boundMethod = info.boundMethod;
    info.history = [info.history; entry];
    continue
  end
  if K==0 || all(residual==0)
    d = 0; info.status = 'zero_spectral_discrepancy';
    info.lastSampledObjective = 0; info.lastCandidatePotential = zero;
    info.lastCandidateBandwidth = L;
    entry = record(L,K,0,0,0,0,0,0,1,info.lowerBound,info.status,momentTime,0,0,struct);
    info.history = [info.history; entry];
    continue
  end
  assert(exist('coneprog','file')==2 && license('test','Optimization_Toolbox'), ...
    'MTEX:wasserstein:solver','wasserstein requires Optimization Toolbox (coneprog).');
  options = get_option(varargin,'solverOptions',optimoptions('coneprog','Display','none', ...
    'OptimalityTolerance',1e-10,'ConstraintTolerance',1e-10));
  Q = get_option(varargin,'constraintGrid',[]);
  if isempty(Q)
    Q = quadratureSO3Grid(max(1,2*L),stripSym(f.CS),stripSym(f.SS),'ClenshawCurtis');
  else
    checkPoints(Q,f);
  end
  V = get_option(varargin,'validationGrid',[]); customValidation = ~isempty(V);
  if isempty(V)
    V = quadratureSO3Grid(max(1,4*L),stripSym(f.CS),stripSym(f.SS),'GaussLegendre');
  else
    checkPoints(V,f);
  end
  Q = orientation(rotation(Q(:)),f.CS,f.SS);
  V = orientation(rotation(V(:)),f.CS,f.SS);
  for first = 1:batch:numel(V)
    r = rotation(V(first:min(first+batch-1,numel(V))));
    checkValues(eval(f,r,'noNFFT'),signed);
    if isDensity, checkValues(eval(g,r,'noNFFT'),signed); end
  end
  for k = numel(gradients)+1:K
    gradients{k} = grad(makePotential(T(:,k),f),SO3TangentSpace.leftVector); %#ok<AGROW>
  end
  A = zeros(0,K); built = 0;
  for round = 1:rounds
    % budget A, cone copies, factorization workspace and coefficient maps
    if 96*numel(Q)*K + 32*K*K + 64*numel(T) > mem
      info.status = 'memory_limit'; break
    end
    A = [A; gradientMatrix(gradients,Q(built+1:end),batch)]; %#ok<AGROW>
    built = numel(Q);
    if rank(A) < K
      extra = distinctPoints(V,Q);
      if isempty(extra) || round==rounds
        info.status = 'rank_deficient'; break
      end
      Q = [Q; extra]; continue %#ok<AGROW>
    end
    soc = repmat(secondordercone(zeros(3,K),zeros(3,1),zeros(K,1),-1),1,numel(Q));
    for j = 1:numel(Q)
      soc(j) = secondordercone(A(3*j-2:3*j,:),zeros(3,1),zeros(K,1),-1);
    end
    solveClock = tic;
    [c,~,flag,out] = coneprog(-residual,soc,[],[],[],[],[],[],options);
    solveTime = toc(solveClock);
    if isempty(c) || any(~isfinite(c))
      info.status = 'solver_failed';
      entry = record(L,K,numel(Q),round,NaN,NaN,NaN,NaN,NaN,info.lowerBound, ...
        info.status,momentTime,solveTime,0,out);
      entry.solverExitflag = flag;
      info.history = [info.history; entry]; break
    end
    p = makePotential(T*c,f); objective = residual'*c;
    analyticBound = degreeBound(c,degrees);
    bound = analyticBound; embeddingGradientBound = NaN;
    boundMethod = 'analytic_degree_bound';
    if useEmbedding && strcmp(info.embedding.status,'available')
      a = embeddingInverse*c;
      remainder = c-embeddingMap*a;
      embeddingGradientBound = info.embedding.lipschitzConstant*norm(a) + degreeBound(remainder,degrees);
      if embeddingGradientBound<bound
        bound = embeddingGradientBound; boundMethod = 'embedding_plus_degree_bound';
      end
    end
    scale = max(1,bound); lower = max(0,objective/scale);
    if lower>info.lowerBound
      info.lowerBound = lower; info.bestFeasiblePotential = makePotential(T*(c/scale),f);
      info.boundMethod = boundMethod;
    end
    info.lastCandidatePotential = p; info.lastSampledObjective = objective;
    info.lastCandidateBandwidth = L;
    validationClock = tic;
    gp = grad(p,SO3TangentSpace.leftVector);
    [vm,bad] = violations(gp,V,batch,tol);
    [om,obad] = violations(gp,ori,batch,tol);
    validationMax = max(vm,om);
    sampledMax = max(sqrt(sum(reshape(A*c,3,[]).^2,1)));
    extra = distinctPoints([bad; obad],Q);
    info.status = 'refinement_limit';
    if flag~=1
      info.status = 'solver_failed';
    elseif validationMax<=1+tol && sampledMax<=1+tol
      info.status = 'sampled_validation'; d = objective;
    end
    entry = record(L,K,numel(Q),round,objective,sampledMax,validationMax,bound, ...
      scale,info.lowerBound,info.status,momentTime,solveTime,toc(validationClock),out);
    entry.stageLowerBound = lower; entry.solverExitflag = flag;
    entry.analyticGradientBound = analyticBound;
    entry.embeddingGradientBound = embeddingGradientBound; entry.boundMethod = boundMethod;
    entry.validationGridDescription = 'GaussLegendre at 4*L plus all input orientations';
    if customValidation
      entry.validationGridDescription = 'user grid plus all input orientations';
    end
    entry.nValidationPoints = numel(V)+numel(ori);
    info.history = [info.history; entry];
    if flag~=1 || isfinite(d) || isempty(extra), break; end
    Q = [Q; extra]; %#ok<AGROW>
  end
  if any(strcmp(info.status,{'memory_limit','rank_deficient'}))
    info.history = [info.history; record(L,K,numel(Q),round,NaN,NaN,NaN,NaN,NaN, ...
      info.lowerBound,info.status,momentTime,0,0,struct)];
  end
end
end

function bound = degreeBound(c,degrees)
bound = 0;
for l = unique(degrees).'
  bound = bound + sqrt(l*(l+1))*(2*l+1)*norm(c(degrees==l));
end
end

function [f,correction,mass] = checkDensityInput(f,name)
% reality, mass and symmetry contract of a harmonic density
assert(isa(f,'SO3FunHarmonic') && isscalar(f), ...
  'MTEX:wasserstein:input','Expected a scalar harmonic %s.',name);
h = f.fhat(:);
assert(~isempty(h) && all(isfinite(h)), ...
  'MTEX:wasserstein:input','Nonfinite %s coefficients.',name);
hr = h;
for l = 0:f.bandwidth
  ix = deg2dim(l)+1:deg2dim(l+1);
  hr(ix) = conj(flip(h(ix)));
end
assert(norm(h-hr) <= 1e-10*max(1,norm(h)), ...
  'MTEX:wasserstein:input','The %s must be real.',name);
mass = real(h(1));
assert(abs(mass-1)<=1e-10,'MTEX:wasserstein:mass','The %s must have mean one.',name);
f.fhat = (h+hr)/(2*mass);
symmetric = symmetrise(f);
assert(norm(symmetric.fhat-f.fhat)<=1e-8*max(1,norm(f.fhat)), ...
  'MTEX:wasserstein:symmetry','%s coefficients do not satisfy their declared symmetries.',name);
correction = norm(h-hr)/2;
end

function q = emptyOrientation(f)
q = orientation(rotation.id,f.CS,f.SS); q = q([]);
end

function checkValues(v,signed)
assert(all(isfinite(v(:))), ...
  'MTEX:wasserstein:negativeODF','ODF is nonfinite on validation points.');
assert(signed || min(real(v(:)))>=-1e-10, ...
  'MTEX:wasserstein:negativeODF','ODF is negative on validation points.');
end

function p = makePotential(h,f)
% retain all requested modes, including coefficients below constructor tolerance
p = SO3FunHarmonic(0,f.CS,f.SS); p.fhat = h;
end

function B = degreeBasis(l,f)
n = (2*l+1)^2; R = zeros(n,n); mid = (n+1)/2;
for j = 1:mid-1
  R(j,2*j-1) = 1/sqrt(2); R(n+1-j,2*j-1) = 1/sqrt(2);
  R(j,2*j) = 1i/sqrt(2); R(n+1-j,2*j) = -1i/sqrt(2);
end
R(mid,n) = 1;
p = makePotential([zeros(deg2dim(l),n); R],f);
p = symmetrise(p);
P = real(R'*p.fhat(deg2dim(l)+1:deg2dim(l+1),:));
[U,S,~] = svd((P+P')/2);
B = R*U(:,diag(S)>1e-8);
end

function checkPoints(q,f)
assert(isa(q,'orientation') && ~isempty(q), ...
  'MTEX:wasserstein:input','Grids must be nonempty orientation arrays.');
ensureCompatibleSymmetries(f,q);
assert(sameGroup(f.CS,q.CS) && sameGroup(f.SS,q.SS), ...
  'MTEX:wasserstein:symmetry','The proper symmetry operations must match.');
assert(all(isfinite(q.a(:))) && all(isfinite(q.b(:))) && ...
  all(isfinite(q.c(:))) && all(isfinite(q.d(:))) && ~any(q.i(:)) && ...
  all(abs(q.a(:).^2+q.b(:).^2+q.c(:).^2+q.d(:).^2-1)<1e-8), ...
  'MTEX:wasserstein:input','Orientations must be finite proper unit rotations.');
end

function ok = sameGroup(a,b)
a = a.properGroup.rot; b = b.properGroup.rot;
ok = numel(a)==numel(b);
if ~ok, return; end
for j = 1:numel(a)
  if min(angle(rotation(a(j)),rotation(b)))>1e-8, ok = false; return; end
end
end

function A = gradientMatrix(g,q,batch)
A = zeros(3*numel(q),numel(g));
for first = 1:batch:numel(q)
  ix = first:min(first+batch-1,numel(q));
  rows = reshape([3*ix-2;3*ix-1;3*ix],[],1);
  for k = 1:numel(g)
    v = eval(g{k},rotation(q(ix)),'noNFFT');
    xyz = [v.x(:),v.y(:),v.z(:)].';
    A(rows,k) = real(xyz(:));
  end
end
end

function [m,bad] = violations(g,q,batch,tol)
m = 0; selected = false(numel(q),1);
for first = 1:batch:numel(q)
  ix = first:min(first+batch-1,numel(q));
  v = eval(g,rotation(q(ix)),'noNFFT'); nv = real(norm(v));
  m = max(m,max(nv(:))); selected(ix) = nv(:)>1+tol;
end
bad = q(selected);
end

function extra = distinctPoints(points,q)
keep = false(numel(points),1);
for j = 1:numel(points)
  if all(angle(points(j),q)>1e-7) && all(angle(points(j),points(keep))>1e-7)
    keep(j) = true;
  end
end
extra = points(keep);
end

function e = record(L,K,M,round,obj,sm,vm,bound,scale,lb,status,mt,st,vt,out)
e = struct('bandwidth',L,'nCoefficients',K,'nConstraints',M,'round',round, ...
  'sampledObjective',obj,'sampledGradientMax',sm,'validationGradientMax',vm, ...
  'globalGradientBound',bound,'scalingFactor',scale,'stageLowerBound',0, ...
  'bestLowerBound',lb,'status',status,'momentTime',mt,'solveTime',st, ...
  'validationTime',vt,'solverOutput',out,'solverExitflag',NaN, ...
  'validationGridDescription','','nValidationPoints',0, ...
  'analyticGradientBound',NaN,'embeddingGradientBound',NaN,'boundMethod','analytic_degree_bound');
end
