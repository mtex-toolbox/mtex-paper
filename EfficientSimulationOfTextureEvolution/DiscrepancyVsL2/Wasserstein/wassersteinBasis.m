function basis = wassersteinBasis(L,f)
% factor each real invariant degree block into crystal and specimen ranges

cs = f.CS.WignerD('bandwidth',L); ss = f.SS.WignerD('bandwidth',L);
blocks = cell(L,1); degrees = []; offset = 0;
for l = 1:L
  n = 2*l+1; ix = deg2dim(l)+1:deg2dim(l+1);
  U = zeros(n); mid = l+1;
  for j = 1:l
    U(j,2*j-1) = 1/sqrt(2); U(n+1-j,2*j-1) = 1/sqrt(2);
    U(j,2*j) = 1i/sqrt(2); U(n+1-j,2*j) = -1i/sqrt(2);
  end
  U(mid,n) = 1;
  left = invariantRange(reshape(cs(ix),n,n)/sqrt(n),U);
  right = invariantRange(reshape(ss(ix),n,n)/sqrt(n),U);
  k = size(left,2)*size(right,2);
  m = -l:l-1; dd = (-1).^(m<0).*sqrt((l+m+1).*(l-m))/2;
  Gx = sparse(1:n-1,2:n,1i*dd,n,n) + sparse(2:n,1:n-1,1i*dd,n,n);
  Gy = sparse(1:n-1,2:n,-dd,n,n) + sparse(2:n,1:n-1,dd,n,n);
  Gz = spdiags(-1i*(-l:l)',0,n,n);
  blocks{l} = struct('left',left,'right',right,'indices',offset+(1:k), ...
    'harmonics',ix,'generators',{{Gx,Gy,Gz}});
  degrees = [degrees; repmat(l,k,1)]; %#ok<AGROW>
  offset = offset+k;
end
basis = struct('representation','factored_real_harmonics','blocks',{blocks}, ...
  'degrees',degrees,'dimension',offset,'bandwidth',L);
basis.toHarmonic = @(c) toHarmonic(c,blocks,L);
basis.fromHarmonic = @(h) fromHarmonic(h,blocks,offset);
end

function Q = invariantRange(P,U)
P = real(U'*P*U); P = (P+P')/2;
[V,D] = eig(P);
Q = U*V(:,diag(D)>.5);
end

function h = toHarmonic(c,blocks,L)
h = zeros(deg2dim(L+1),size(c,2));
for l = 1:L
  b = blocks{l};
  for j = 1:size(c,2)
    F = b.left*reshape(c(b.indices,j),size(b.left,2),size(b.right,2))*b.right';
    h(b.harmonics,j) = F(:);
  end
end
end

function c = fromHarmonic(h,blocks,K)
c = zeros(K,size(h,2));
for l = 1:numel(blocks)
  b = blocks{l};
  if b.harmonics(end)>size(h,1), break; end
  for j = 1:size(h,2)
    F = b.left'*reshape(h(b.harmonics,j),2*l+1,2*l+1)*b.right;
    c(b.indices,j) = real(F(:));
  end
end
end
