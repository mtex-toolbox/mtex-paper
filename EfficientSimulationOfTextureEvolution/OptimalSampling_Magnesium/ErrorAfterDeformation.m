%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%                       Compute error after Deformation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% fig:DeformSamplingErrorHarmonic: the samples of OptimalSamplingMagnesium.m
% are deformed by the particle method and compared with the smoothed
% harmonic solution of ../PlasticityMagnesium, run both first.

clear

cs = crystalSymmetry.load('Mg-Magnesium.cif');
cs = cs.properGroup;

odf = fibreODF(cs.cAxis, vector3d.Z,'halfwidth',20*degree);
odf0 = SO3FunHarmonic(odf);

bw      = 48;           % bandwidth of the spin tensor
epsEq   = 0.7;          % von Mises equivalent strain, as in ../PlasticityMagnesium
numIter = 180;          % explicit Euler steps
MExtra  = 2.^(14:20);   % random sample sizes beyond those of OptimalSamplingMagnesium.m

% truncated L2 discrepancy at 2*bw, see ../DiscrepancyVsL2
discrOpt = {'metric','L2','bandwidth',2*bw,'degreeWeights', ...
  @(l) (l>0) .* 64 ./ ((2*l-1).*(2*l+1).^2.*(2*l+3))};

maxBWold = getMTEXpref('maxSO3Bandwidth');
setMTEXpref('maxSO3Bandwidth',2*bw);

% the file name of the Taylor model carries epsEq, the reference stores it
taylorFile = sprintf('../PlasticityMagnesium/MagnesiumTaylor_bw%d_EpsEq%0.2f.mat',bw,epsEq);
refFile = sprintf('../PlasticityMagnesium/MagnesiumReference_bw%d.mat',bw);
if ~exist(taylorFile,'file') || ~exist(refFile,'file')
  error('Run ../PlasticityMagnesium/PlasticityMagnesium.m first.')
end
taylor = load(taylorFile);
ref = load(refFile);
assert(isfield(ref,'epsEq') && ref.epsEq == epsEq, ...
  'The reference was not computed for epsEq = %g.',epsEq)
assert(ref.numIter == numIter,'The reference was computed with %d steps.',ref.numIter)
W = taylor.W;
odfH = ref.odfHs;


%% Simulation and Error-Computation - Optimal Sample
% with numIter as third argument doEulerStep divides W by numIter itself

load('OptimalOri.mat','oriOpt','oriWOpt','weightWOpt','M')
MOpt = M;
discrOptSampl  = zeros(1,length(oriOpt));
discrOptWSampl = zeros(1,length(oriWOpt));
for i = 1:length(oriOpt)
  ori = doEulerStep(-W,oriOpt{i},numIter,'silent');
  discrOptSampl(i) = discrepancy(odfH,ori,discrOpt{:}) / sum(odfH);
  ori = doEulerStep(-W,oriWOpt{i},numIter,'silent');
  discrOptWSampl(i) = discrepancy(odfH,ori,'weights',weightWOpt{i},discrOpt{:}) / sum(odfH);
  fprintf('Optimal samples %d/%d\n',i,length(oriOpt))
end

save('DeformationSampleVariablesOpt','MOpt','bw', 'discrOptSampl','discrOptWSampl')

%% Simulation and Error-Computation - random sample

% the random samples of OptimalSamplingMagnesium.m, plus new draws of size MExtra
load('RandomOri.mat')
load('DeformationSampleVariablesOpt.mat')

nRand = size(oriRand,2);
nFile = length(MRand);
MRand = [MRand,MExtra];
discrRandSampl = zeros(length(MRand),nRand);
rng(0)
for i = 1:length(MRand)
  for j = 1:nRand
    if i <= nFile
      ori = oriRand{i,j};
    else
      ori = odf0.discreteSample(MRand(i));
    end
    ori = doEulerStep(-W,ori,numIter,'silent');
    discrRandSampl(i,j) = discrepancy(odfH,ori,discrOpt{:}) / sum(odfH);
  end
  fprintf('Random samples M = %d done\n',MRand(i))
end

save('DeformationSampleVariables','MOpt','MRand','bw', ...
  'discrOptSampl','discrOptWSampl','discrRandSampl')

setMTEXpref('maxSO3Bandwidth',maxBWold);


%% Precompute and save the data for tikz

load('DeformationSampleVariables.mat')

NumPoints = MOpt(:);
DiscrOpt = discrOptSampl(:);
DiscrOptWeights = discrOptWSampl(:);
writetable(table(NumPoints,DiscrOpt,DiscrOptWeights), ...
  'DeformationSamplingErrorOptimal.txt','Delimiter','tab');

NumPoints = MRand(:);
DiscrMeanRand = mean(discrRandSampl,2);
[DiscrQ1,DiscrMedian,DiscrQ3,DiscrLowerWhisker,DiscrUpperWhisker] = boxStats(discrRandSampl);
writetable(table(NumPoints,DiscrMeanRand,DiscrQ1,DiscrMedian,DiscrQ3, ...
  DiscrLowerWhisker,DiscrUpperWhisker), ...
  'DeformationSamplingErrorRandom.txt','Delimiter','tab');


% the five numbers of a boxplot, row by row
function [Q1,Median,Q3,LowerWhisker,UpperWhisker] = boxStats(Y)
n = size(Y,1);
Q1 = zeros(n,1); Median = Q1; Q3 = Q1; LowerWhisker = Q1; UpperWhisker = Q1;
for k = 1:n
  y = Y(k,:);
  q = quantile(y, [0.25, 0.5, 0.75]);
  Q1(k) = q(1); Median(k) = q(2); Q3(k) = q(3);
  inliers = y >= q(1) - 1.5*(q(3)-q(1)) & y <= q(3) + 1.5*(q(3)-q(1));
  LowerWhisker(k) = min(y(inliers));
  UpperWhisker(k) = max(y(inliers));
end
end
