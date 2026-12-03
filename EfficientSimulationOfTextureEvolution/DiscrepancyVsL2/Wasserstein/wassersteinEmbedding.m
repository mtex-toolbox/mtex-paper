function [C,info] = wassersteinEmbedding(T,degrees,f,batch,memoryLimit)
% convert tensor embedding coordinates into Haar-orthonormal harmonic coordinates

C = [];
info = struct('status','unsupported_symmetry','bandwidth',NaN,'dimension',0, ...
  'lipschitzConstant',NaN,'lowerBound',0,'time',0);
supported = [2 5 8 11 16 18 21 24 27 32 35 40 42 45];
if ~isa(f.CS,'crystalSymmetry') || ~ismember(f.CS.Laue.id,supported), return; end
[~,ranks] = embedding.coefficients(f.CS);
L = max(ranks); info.bandwidth = L;
if size(T,1)<deg2dim(L+1)
  info.status = 'bandwidth_too_low'; return
end
% budget tensor evaluation and harmonic conversion workspaces
if 64*batch*(sum(3.^ranks)+size(T,2)) + 16*numel(T)>memoryLimit
  info.status = 'memory_limit'; return
end
timer = tic;
e = embedding.id(f.CS);
info.dimension = e.dim;
info.lipschitzConstant = differentialNorm(e);
assert(isfinite(info.lipschitzConstant) && info.lipschitzConstant>0, ...
  'MTEX:wasserstein:embedding','The embedding differential must be nonzero and finite.');

% exact polynomial quadrature converts the embedding, not the ODF objective
q = quadratureSO3Grid(L,stripSym(f.CS),stripSym(f.SS),'GaussLegendre');
r = rotation(q.fullGrid); r = r(:); weights = q.weights(:);
low = degrees<=L;
p = SO3FunHarmonic(0,f.CS,f.SS);
p.fhat = T(1:deg2dim(L+1),low);
C = zeros(size(T,2),e.dim);
if any(low)
  for first = 1:batch:numel(r)
    ix = first:min(first+batch-1,numel(r));
    Y = reshape(real(eval(p,r(ix),'noNFFT')),numel(ix),[]);
    E = double(r(ix)*e);
    C(low,:) = C(low,:) + Y'*(weights(ix).*E);
  end
end
% invariant harmonic coordinates implement the specimen-symmetry average
info.status = 'available'; info.time = toc(timer);
end

function kappa = differentialNorm(e)
% equivariance makes the differential's operator norm constant on SO(3)
S = cat(3,[0 0 0;0 0 -1;0 1 0],[0 0 1;0 0 0;-1 0 0],[0 -1 0;1 0 0;0 0 0]);
J = zeros(sum(3.^e.rank),3); offset = 0;
for k = 1:numel(e.u)
  v = reshape(double(e.u{k}),[],1); n = e.rank(k);
  for a = 1:3
    g = zeros(size(v));
    for j = 1:n
      g = g + reshape(pagemtimes(reshape(v,3^(j-1),3,[]),'none',S(:,:,a),'transpose'),[],1);
    end
    J(offset+(1:numel(v)),a) = g;
  end
  offset = offset+numel(v);
end
kappa = norm(J,2);
end
