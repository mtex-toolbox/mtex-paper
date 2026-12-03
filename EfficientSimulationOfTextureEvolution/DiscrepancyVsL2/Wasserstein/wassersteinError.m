function [d,info] = wassersteinError(f,g,c,varargin)
% Wasserstein-1 error in degrees, in the setting shared by all experiments
%
% Syntax
%   d = wassersteinError(f,ori)           % equal weights 1/M
%   d = wassersteinError(f,ori,c)         % volume fractions c
%   d = wassersteinError(f,g)             % a second ODF instead of a sample
%   [d,info] = wassersteinError(f,g,[],'bandwidth',24)
%
% Input
%  f   - @SO3Fun, the reference ODF
%  g   - @orientation / @rotation list, or a second @SO3Fun
%  c   - volume fractions of the orientations, normalized to sum one
%        (default 1/M); ignored when g is an ODF
%
% Output
%  d    - the distance in DEGREES, NaN if the solver did not converge
%  info - the diagnostics of <wasserstein.html wasserstein>, in particular
%         info.status and info.lowerBound (the latter in radians)
%
% Options
%  bandwidth       - harmonic degree of the potentials (default 16)
%  maxTime         - solver budget per bandwidth in seconds (default 120)
%  maxIterations   - ADMM iteration budget (default 400)
%  maxRefinements  - solves per bandwidth (default 10)
%  solverTolerance - sampled primal-dual gap (default 1e-2)
%
% Description
% This is the third of the three error measures the experiments of the paper
% report for every sample, next to discrepancySO3 and the relative $L^2$ error
% of a kernel density reconstruction. Unlike those two it is a *distance on
% orientation space*: it is returned in degrees and says how far, on average,
% orientation mass has to be moved to turn one measure into the other. That
% makes it the only one of the three whose value can be read without knowing
% the bandwidth or the kernel it was computed with.
%
% Two parameters do not carry over from the other two measures:
%
%  * 'bandwidth' here is the degree of the *potentials* of the Kantorovich
%    dual, not the degree the sample is required to reproduce. It is therefore
%    independent of the bandwidth passed to discrepancySO3 or optimalSample.
%    The value is a finite-bandwidth approximation of W1 and neither a
%    guaranteed upper nor lower bound; raising the bandwidth can only raise
%    it. 16 resolves transport down to roughly 180/16 = 11 degrees, which is
%    the scale of the textures used here.
%
%  * the flag 'signed' is always set. Every ODF in these experiments is
%    band-limited and therefore rings slightly below zero - the fibre ODF of
%    the magnesium example reaches -3e-4, the deformed harmonic solution
%    -0.18 - which the nonnegativity contract of wasserstein refuses. What is
%    returned is then the Kantorovich-Rubinstein norm of the signed
%    difference, which is W1 up to that ringing. Clipping the ODF instead
%    changes the reference itself and was measured to cost more than the
%    ringing.
%
% A call that exhausts its time or iteration budget returns NaN and warns; the
% feasible lower bound it did reach is in info.lowerBound. Raise 'maxTime'
% rather than accepting the NaN, since a NaN in an error table is silently
% dropped by pgfplots.
%
% See also
% wasserstein wassersteinFun discrepancySO3

if nargin < 3, c = []; end

% defaults first - get_option takes the last occurrence, so the caller wins
opt = [{'bandwidth',16,'maxTime',120,'maxIterations',400, ...
  'maxRefinements',10,'solverTolerance',1e-2,'signed'},varargin];
L = max(get_option(opt,'bandwidth',16));

% only the degrees below L enter the functional, so truncating there is exact
f = SO3FunHarmonic(f);
f.bandwidth = L;
f = f./mean(f);

if isa(g,'SO3Fun')
  g = SO3FunHarmonic(g);
  g.bandwidth = L;
  g = g./mean(g);
  [d,info] = wassersteinFun(f,g,opt{:});
else
  % the nodes have to carry the symmetries of f, as in discrepancySO3
  ori = orientation(g(:),f.CS,f.SS);
  if isempty(c)
    [d,info] = wasserstein(f,ori,opt{:});
  else
    c = double(c(:)); c = c/sum(c);
    [d,info] = wasserstein(f,ori,'weights',c,opt{:});
  end
end

d = d/degree;

if ~isfinite(d)
  warning('MTEX:wassersteinError:status', ...
    ['the W1 solver returned ''%s'' at bandwidth %d; ' ...
    'the feasible lower bound was %.4f degree'], ...
    info.status,L,info.lowerBound/degree);
end

end
