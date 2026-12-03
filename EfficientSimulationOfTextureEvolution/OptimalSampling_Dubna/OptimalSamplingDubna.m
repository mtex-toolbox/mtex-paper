%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%                    Optimal Sampling on SO(3)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear

odf = SO3FunHarmonic(SO3Fun.dubna);
cs = odf.CS;

M = 2.^(3:13);

% for the error figure further random draws up to 2^20, which are not
% stored, cf. ../OptimalSampling_Magnesium
MExtra = 2.^(14:20);

bw = 64;    % bandwidth the samples are optimal for

% truncated L2 discrepancy at 2*bw, see ../DiscrepancyVsL2
discrOpt = {'metric','L2','bandwidth',2*bw,'degreeWeights', ...
  @(l) (l>0) .* 64 ./ ((2*l-1).*(2*l+1).^2.*(2*l+3))};
% the same discrepancy truncated at bw, i.e. the value of the functional the
% samples are optimized for, cf. ../OptimalSampling_Magnesium
discrOptL = {'metric','L2','bandwidth',bw,'degreeWeights', ...
  @(l) (l>0) .* 64 ./ ((2*l-1).*(2*l+1).^2.*(2*l+3))};

% M(i0) = 512, shown in fig:DubnaSampling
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
oriRand = cell(length(M),100);
for i = 1:length(M)
  fprintf('M = %d\n',M(i))
  for j = 1:100
    oriRand{i,j} = odf.discreteSample(M(i));
  end
  save('RandomOri','oriRand','M')
end


%% Compute Error
% of all optimal samples, of the stored random samples, and of new random
% draws of size MExtra (not stored):
% (1) relative L2 error of a kernel density estimate with optimal halfwidth
%     (not plotted; the halfwidth is used for the reconstructions of
%     fig:DubnaSampling)
% (2) discrepancy up to 2*bw, (3) discrepancy up to bw

load('OptimalOri'), load('RandomOri')

[Erel_OptSampl,hw_OptSampl,Ediscr_OptSampl,EdiscrL_OptSampl, ...
  Erel_OptWSampl,hw_OptWSampl,Ediscr_OptWSampl,EdiscrL_OptWSampl] = deal(zeros(1,length(M)));
for i = 1:length(M)
  fprintf('optimal M = %d\n',M(i))
  [Erel_OptSampl(i),hw_OptSampl(i),Ediscr_OptSampl(i),EdiscrL_OptSampl(i)] = ...
    sampleError(odf,oriOpt{i},bw,discrOpt,discrOptL);
  [Erel_OptWSampl(i),hw_OptWSampl(i),Ediscr_OptWSampl(i),EdiscrL_OptWSampl(i)] = ...
    sampleError(odf,oriWOpt{i},bw,discrOpt,discrOptL,'weights',weightWOpt{i});
end

nRand = size(oriRand,2);
nFile = length(M);
MRand = [M,MExtra];
[Erel_RandSampl,hw_RandSampl,Ediscr_RandSampl,EdiscrL_RandSampl] = deal(zeros(length(MRand),nRand));
rng(0)
for i = 1:length(MRand)
  fprintf('random M = %d\n',MRand(i))
  for j = 1:nRand
    if i <= nFile
      ori = oriRand{i,j};
    else
      ori = odf.discreteSample(MRand(i));
    end
    [Erel_RandSampl(i,j),hw_RandSampl(i,j),Ediscr_RandSampl(i,j),EdiscrL_RandSampl(i,j)] = ...
      sampleError(odf,ori,bw,discrOpt,discrOptL);
  end
  save('SamplingError','Erel_RandSampl','hw_RandSampl','Ediscr_RandSampl', ...
    'EdiscrL_RandSampl','Erel_OptSampl','hw_OptSampl','Ediscr_OptSampl', ...
    'EdiscrL_OptSampl','Erel_OptWSampl','hw_OptWSampl','Ediscr_OptWSampl', ...
    'EdiscrL_OptWSampl','M','MRand','bw')
end

fprintf('\n        L2 error               discrepancy up to 2*bw       discrepancy up to bw\n')
fprintf('      M   eq      w           eq          w           eq          w\n')
for i = 1:length(M)
  fprintf('%7d  %6.4f  %6.4f   %.4e  %.4e   %.4e  %.4e\n',M(i), ...
    Erel_OptSampl(i),Erel_OptWSampl(i),Ediscr_OptSampl(i), ...
    Ediscr_OptWSampl(i),EdiscrL_OptSampl(i),EdiscrL_OptWSampl(i))
end
fprintf('\n      M   rand L2   rand 2*bw   rand bw\n')
for i = 1:length(MRand)
  fprintf('%7d  %6.4f   %.4e  %.4e\n',MRand(i),mean(Erel_RandSampl(i,:)), ...
    mean(Ediscr_RandSampl(i,:)),mean(EdiscrL_RandSampl(i,:)))
end


%% Plotting the Data

figure(1)
plot3d(odf,'AxisAngle')
exportAxisAngle('DubnaODF.png')

load('OptimalOri')
load('SamplingError')
w = weightWOpt{i0};

figure(1)
scatter(oriOpt{i0},'AxisAngle','MarkerSize',7,'MarkerEdgeColor','k','MarkerFaceColor','b')
exportAxisAngle('OptimalSamplingDubnaODF.png')

figure(1)
plot3d(calcDensity(oriOpt{i0},'halfwidth',hw_OptSampl(i0)*degree),'AxisAngle')
exportAxisAngle('DensityEstimationDubnaODF.png')

figure(1)
scatter(oriWOpt{i0},'AxisAngle','MarkerSize',w/max(w)*15,'MarkerEdgeColor','k','MarkerFaceColor','b')
exportAxisAngle('OptimalSamplingDubnaODF_Weights.png')

figure(1)
plot3d(calcDensity(oriWOpt{i0},'weights',w,'halfwidth',hw_OptWSampl(i0)*degree),'AxisAngle')
exportAxisAngle('DensityEstimationDubnaODF_Weights.png')

writematrix(w(:),'optimizedWeights_hist.txt')


%% Precompute and save the data for tikz
% two tables as in ../OptimalSampling_Magnesium, since the random samples go
% up to 2^20; columns without prefix: L2 error of the reconstruction (not
% plotted), prefix Discr: discrepancy up to 2*bw, prefix DiscrL: up to bw

load('SamplingError')

NumPoints = M(:);
ErelOpt = Erel_OptSampl(:);
ErelOptWeights = Erel_OptWSampl(:);
DiscrOpt = Ediscr_OptSampl(:);
DiscrOptWeights = Ediscr_OptWSampl(:);
DiscrLOpt = EdiscrL_OptSampl(:);
DiscrLOptWeights = EdiscrL_OptWSampl(:);
writetable(table(NumPoints,ErelOpt,ErelOptWeights,DiscrOpt,DiscrOptWeights, ...
  DiscrLOpt,DiscrLOptWeights),'SamplingErrorOptimal.txt','Delimiter','tab');

NumPoints = MRand(:);
MeanRand = mean(Erel_RandSampl,2);
[Q1,Median,Q3,LowerWhisker,UpperWhisker] = boxStats(Erel_RandSampl);
DiscrMeanRand = mean(Ediscr_RandSampl,2);
[DiscrQ1,DiscrMedian,DiscrQ3,DiscrLowerWhisker,DiscrUpperWhisker] = boxStats(Ediscr_RandSampl);
DiscrLMeanRand = mean(EdiscrL_RandSampl,2);
[DiscrLQ1,DiscrLMedian,DiscrLQ3,DiscrLLowerWhisker,DiscrLUpperWhisker] = boxStats(EdiscrL_RandSampl);
writetable(table(NumPoints,MeanRand,Q1,Median,Q3,LowerWhisker,UpperWhisker, ...
  DiscrMeanRand,DiscrQ1,DiscrMedian,DiscrQ3,DiscrLowerWhisker,DiscrUpperWhisker, ...
  DiscrLMeanRand,DiscrLQ1,DiscrLMedian,DiscrLQ3,DiscrLLowerWhisker,DiscrLUpperWhisker), ...
  'SamplingErrorRandom.txt','Delimiter','tab');


% relative L2 error of the kernel density estimate with optimal halfwidth,
% and discrepancy of the sample up to 2*bw and up to bw; maxSO3Bandwidth is
% raised for the discrepancies only, since it changes the density estimate
function [Erel,hw,Ediscr,EdiscrL] = sampleError(odf,ori,bw,discrOpt,discrOptL,varargin)
errorFun = @(hw) norm(odf-calcDensity(ori,varargin{:},'halfwidth',hw*degree))/norm(odf);
[hw,Erel] = fminbnd(errorFun, 2.5, 25,optimset('TolX',0.1));
maxBWold = getMTEXpref('maxSO3Bandwidth');
setMTEXpref('maxSO3Bandwidth',2*bw);
Ediscr = discrepancy(odf,ori,varargin{:},discrOpt{:}) / sum(odf);
EdiscrL = discrepancy(odf,ori,varargin{:},discrOptL{:}) / sum(odf);
setMTEXpref('maxSO3Bandwidth',maxBWold);
end

function exportAxisAngle(file)
h = gcf(); h.Children(2).Visible = 'off';
set(h,'position',[10,10,1000,1000])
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
