function op = wassersteinOperator(basis,f,Q)
% degree-preconditioned gradient with the normalized Haar quadrature adjoint

% only cyclic symmetry is used by the grid; the adjoint projects the full group
names = {'1','112','3','4','','6'};
if isa(f.CS,'crystalSymmetry')
  gridCS = crystalSymmetry(names{f.CS.multiplicityZ});
else
  gridCS = specimenSymmetry(names{f.CS.multiplicityZ});
end
gridCS.frame = f.CS.frame;
Q = quadratureSO3Grid(Q.bandwidth,gridCS,stripSym(f.SS),'ClenshawCurtis');
scale = 1./sqrt(basis.degrees.*(basis.degrees+1));
w = accumarray(Q.iuniqueGrid(:),Q.weights(:),[numel(Q),1]);
scalar = SO3FunHarmonic(0,gridCS,stripSym(f.SS));
op = struct('weights',w,'scale',scale,'grid',Q);
op.forward = @forward;
op.adjoint = @adjoint;
op.points = @pointMatrix;

  function v = forward(u)
    h = basis.toHarmonic(scale.*u);
    g = scalar; g.fhat = derivative(h,false);
    v = real(eval(g,Q));
    v = reshape(v,numel(Q),3);
  end

  function u = adjoint(v)
    g = SO3FunHarmonic.adjoint(Q,v,'bandwidth',basis.bandwidth,'skipSymmetrise','silent');
    h = g.fhat;
    h(end+1:deg2dim(basis.bandwidth+1),:) = 0;
    h = h(1:deg2dim(basis.bandwidth+1),:);
    u = scale.*basis.fromHarmonic(derivative(h,true));
  end

  function h = derivative(h,adj)
    if adj, out = zeros(size(h,1),1); else, out = zeros(size(h,1),3); end
    for ell = 1:basis.bandwidth
      b = basis.blocks{ell}; n = 2*ell+1;
      for a = 1:3
        if adj
          F = -reshape(h(b.harmonics,a),n,n)*b.generators{a};
          out(b.harmonics) = out(b.harmonics)+F(:);
        else
          F = reshape(h(b.harmonics),n,n)*b.generators{a};
          out(b.harmonics,a) = F(:);
        end
      end
    end
    h = out;
  end

  function A = pointMatrix(q)
    A = zeros(3*numel(q),basis.dimension);
    for ell = 1:basis.bandwidth
      b = basis.blocks{ell};
      if isempty(b.indices), continue; end
      D = conj(WignerD(rotation(q),'degree',ell,'normalize'));
      D = pagemtimes(b.left',D);
      for a = 1:3
        Z = pagemtimes(D,-b.generators{a}*b.right);
        A(a:3:end,b.indices) = reshape(real(Z),numel(b.indices),[])' ...
          /sqrt(ell*(ell+1));
      end
    end
  end
end
