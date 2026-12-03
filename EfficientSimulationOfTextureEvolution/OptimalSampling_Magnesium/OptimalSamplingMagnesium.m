%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%                   Optimal Sampling for Rolled Magnesium
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear

cs = crystalSymmetry.load('Mg-Magnesium.cif');
cs = cs.properGroup;

odf = fibreODF(cs.cAxis, vector3d.Z,'halfwidth',20*degree);
odf = SO3FunHarmonic(odf);

% optimal samples up to 2^17, stored random samples up to 2^13, and for the
% error figure further random draws up to 2^20 that are not stored, i.e. the
% same sample sizes as in ErrorAfterDeformation.m
M = 2.^(3:17);
MRand = 2.^(3:13);
MExtra = 2.^(14:20);

bw = 48;    % bandwidth the samples are optimal for

% truncated L2 discrepancy at 2*bw, see ../DiscrepancyVsL2
discrOpt = {'metric','L2','bandwidth',2*bw,'degreeWeights', ...
  @(l) (l>0) .* 64 ./ ((2*l-1).*(2*l+1).^2.*(2*l+3))};
% the same discrepancy truncated at bw, i.e. only the degrees the samples are
% optimized for - for the interpretation of the error figure, since the
% difference of the two is the part of the degrees bw+1..2*bw
discrOptL = {'metric','L2','bandwidth',bw,'degreeWeights', ...
  @(l) (l>0) .* 64 ./ ((2*l-1).*(2*l+1).^2.*(2*l+3))};

% M(i0) = 512, shown in fig:MgSampling and used by ../PlasticityMagnesium
i0 = 7;


%% Compute Optimal Sampling

sampleOpt = {'bandwidth',bw,'maxIter',10000,'tol',0.0001*degree,'lbfgs'};

oriOpt = cell(size(M)); oriWOpt = oriOpt; weightWOpt = oriOpt;
for i = 1:length(M)
  fprintf('M = %d\n',M(i))
  rng(0)
  v = discreteSample(odf,M(i));
  oriOpt{i} = optimalSample(odf,v,sampleOpt{:});
  [oriWOpt{i},weightWOpt{i}] = optimalSample(odf,v,sampleOpt{:});
  save('OptimalOri','oriOpt','oriWOpt','weightWOpt','M','bw')
end


%% Compute Random Sampling

rng(0)
oriRand = cell(length(MRand),100);
for i = 1:length(MRand)
  fprintf('M = %d\n',MRand(i))
  for j = 1:100
    oriRand{i,j} = odf.discreteSample(MRand(i));
  end
  save('RandomOri','oriRand','MRand')
end


%% Compute Error
% all optimal samples; the stored random samples plus new draws of size MExtra

maxBWold = getMTEXpref('maxSO3Bandwidth');
setMTEXpref('maxSO3Bandwidth',2*bw);
load('OptimalOri'), load('RandomOri')

Ediscr_OptSampl  = zeros(1,length(M));
Ediscr_OptWSampl = zeros(1,length(M));
EdiscrL_OptSampl  = zeros(1,length(M));
EdiscrL_OptWSampl = zeros(1,length(M));
for i = 1:length(M)
  fprintf('optimal M = %d\n',M(i))
  Ediscr_OptSampl(i) = discrepancy(odf,oriOpt{i},discrOpt{:}) / sum(odf);
  Ediscr_OptWSampl(i) = discrepancy(odf,oriWOpt{i},'weights',weightWOpt{i},discrOpt{:}) / sum(odf);
  EdiscrL_OptSampl(i) = discrepancy(odf,oriOpt{i},discrOptL{:}) / sum(odf);
  EdiscrL_OptWSampl(i) = discrepancy(odf,oriWOpt{i},'weights',weightWOpt{i},discrOptL{:}) / sum(odf);
end

nRand = size(oriRand,2);
nFile = length(MRand);
MRand = [MRand,MExtra];
Ediscr_RandSampl = zeros(length(MRand),nRand);
EdiscrL_RandSampl = zeros(length(MRand),nRand);
rng(0)
for i = 1:length(MRand)
  fprintf('random M = %d\n',MRand(i))
  for j = 1:nRand
    if i <= nFile
      ori = oriRand{i,j};
    else
      ori = odf.discreteSample(MRand(i));
    end
    Ediscr_RandSampl(i,j) = discrepancy(odf,ori,discrOpt{:}) / sum(odf);
    EdiscrL_RandSampl(i,j) = discrepancy(odf,ori,discrOptL{:}) / sum(odf);
  end
end
setMTEXpref('maxSO3Bandwidth',maxBWold);
save('DiscrepancyError','Ediscr_RandSampl','Ediscr_OptSampl','Ediscr_OptWSampl', ...
  'EdiscrL_RandSampl','EdiscrL_OptSampl','EdiscrL_OptWSampl','M','MRand','bw')

fprintf('\n          discrepancy up to 2*bw       discrepancy up to bw\n')
fprintf('      M     eq          w           eq          w\n')
for i = 1:length(M)
  fprintf('%7d  %.4e  %.4e  %.4e  %.4e\n',M(i),Ediscr_OptSampl(i), ...
    Ediscr_OptWSampl(i),EdiscrL_OptSampl(i),EdiscrL_OptWSampl(i))
end
fprintf('\n      M   rand 2*bw   rand bw\n')
for i = 1:length(MRand)
  fprintf('%7d  %.4e  %.4e\n',MRand(i),mean(Ediscr_RandSampl(i,:)), ...
    mean(EdiscrL_RandSampl(i,:)))
end


%% Kernel Halfwidth for the Reconstructions of fig:MgSampling
% minimizes the relative L2 error of the reconstruction

load('OptimalOri')
ori = oriOpt{i0};
errorFun = @(hw) norm(odf-calcDensity(ori,'halfwidth',hw*degree))/norm(odf);
hwOpt = fminbnd(errorFun, 2.5, 25,optimset('TolX',0.1));
ori = oriWOpt{i0}; w = weightWOpt{i0};
errorFun = @(hw) norm(odf-calcDensity(ori,'weights',w,'halfwidth',hw*degree))/norm(odf);
hwWOpt = fminbnd(errorFun, 2.5, 25,optimset('TolX',0.1));
save('KernelHalfwidth','hwOpt','hwWOpt')


%% Plotting the Data

figure(1)
plot3d(odf,'AxisAngle')
exportAxisAngle('MgODF.png')

load('OptimalOri')
load('KernelHalfwidth')
w = weightWOpt{i0};

figure(1)
scatter(oriOpt{i0},'AxisAngle','MarkerSize',7,'MarkerEdgeColor','k','MarkerFaceColor','b')
exportAxisAngle('OptimalSamplingMgODF.png')

figure(1)
plot3d(calcDensity(oriOpt{i0},'halfwidth',hwOpt*degree),'AxisAngle')
exportAxisAngle('DensityEstimationMgODF.png')

figure(1)
scatter(oriWOpt{i0},'AxisAngle','MarkerSize',w/max(w)*15,'MarkerEdgeColor','k','MarkerFaceColor','b')
exportAxisAngle('OptimalSamplingMgODF_Weights.png')

figure(1)
plot3d(calcDensity(oriWOpt{i0},'weights',w,'halfwidth',hwWOpt*degree),'AxisAngle')
exportAxisAngle('DensityEstimationMgODF_Weights.png')

% histogram data, and the range quoted in the text in units of 1/M
writematrix(w(:),'optimizedWeights_hist.txt')
fprintf('volume fractions range from %.2f to %.2f times 1/M\n',M(i0)*min(w),M(i0)*max(w))


%% Precompute and save the data for tikz
% two tables, since optimal and random samples are evaluated at different sizes

load('DiscrepancyError')

NumPoints = M(:);
DiscrOpt = Ediscr_OptSampl(:);
DiscrOptWeights = Ediscr_OptWSampl(:);
DiscrLOpt = EdiscrL_OptSampl(:);
DiscrLOptWeights = EdiscrL_OptWSampl(:);
writetable(table(NumPoints,DiscrOpt,DiscrOptWeights,DiscrLOpt,DiscrLOptWeights), ...
  'SamplingErrorOptimal.txt','Delimiter','tab');

NumPoints = MRand(:);
DiscrMeanRand = mean(Ediscr_RandSampl,2);
[DiscrQ1,DiscrMedian,DiscrQ3,DiscrLowerWhisker,DiscrUpperWhisker] = boxStats(Ediscr_RandSampl);
% the same for the discrepancy up to bw, prefix DiscrL for \randomBoxplots
DiscrLMeanRand = mean(EdiscrL_RandSampl,2);
[DiscrLQ1,DiscrLMedian,DiscrLQ3,DiscrLLowerWhisker,DiscrLUpperWhisker] = boxStats(EdiscrL_RandSampl);
writetable(table(NumPoints,DiscrMeanRand,DiscrQ1,DiscrMedian,DiscrQ3, ...
  DiscrLowerWhisker,DiscrUpperWhisker,DiscrLMeanRand,DiscrLQ1,DiscrLMedian, ...
  DiscrLQ3,DiscrLLowerWhisker,DiscrLUpperWhisker), ...
  'SamplingErrorRandom.txt','Delimiter','tab');


function exportAxisAngle(file)
h = gcf(); h.Children(2).Visible = 'off';
set(h,'position',[10,10,850,850])
drawnow
exportgraphics(h,file,'Resolution',100);
close(h)
end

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
