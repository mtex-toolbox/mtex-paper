%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%   The Dirichlet kernel becomes narrower with increasing bandwidth
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% fig:DirichletKernel. The Dirichlet kernel phi_L on SO(3) as a function of
% the rotation angle omega for several bandwidths L, each divided by its
% peak value phi_L(0) = (L+1)(2L+1)(2L+3)/3, so that all curves start at 1.
%
% Output: DirichletKernel.txt (columns Omega in degree, L4, ..., L128).

clear

bws = [4 8 16 32 64 128];
omega = linspace(0,pi/2,500)';

T = table(omega/degree,'VariableNames',{'Omega'});
for bw = bws
  v = SO3DirichletKernel(bw).eval(cos(omega/2));
  T.(sprintf('L%d',bw)) = v(:)./v(1);
end

writetable(T,'DirichletKernel.txt','Delimiter','tab');
