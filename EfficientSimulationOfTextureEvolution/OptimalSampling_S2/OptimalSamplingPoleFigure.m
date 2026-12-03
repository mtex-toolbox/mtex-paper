%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%      Optimal Sampling on S2 - a Pole Figure of the Dubna Quartz Data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear

pfIndex = 2;    % which of the seven Dubna pole figures
bwFit   = 32;   % bandwidth of the fit, the 5 degree grid does not resolve more
bw      = 128;  % bandwidth the samples are optimal for

% truncated spherical L2 discrepancy at 2*bw
discrOpt = {'metric','L2','bandwidth',2*bw,'degreeWeights', ...
  @(l) (l>0) .* 4*pi ./ ((2*l-1).*(2*l+1).*(2*l+3))};
% the same discrepancy truncated at bw, i.e. the value of the functional the
% samples are optimized for, cf. ../OptimalSampling_Dubna
discrOptL = {'metric','L2','bandwidth',bw,'degreeWeights', ...
  @(l) (l>0) .* 4*pi ./ ((2*l-1).*(2*l+1).*(2*l+3))};

% optimal samples of the error figure, up to about the number of even
% harmonics of degree <= bw, (bw/2+1)*(bw+1) = 8385, so that the saturation
% of the optimal samples is visible; maxS2Bandwidth (default 512) already
% covers 2*bw
MM = 2.^(3:13);

% random draws on the same grid, continued up to 2^20 as in the other
% sampling figures; they are cheap and not stored, cf. ../OptimalSampling_Dubna
MRand = 2.^(3:20);
nRand = 100;

M  = 256;       % sample size shown in the figures
i0 = find(MM==M,1);


%% The Pole Figure as a Spherical Density Function

pf = mtexdata('dubna');
pf = pf({pfIndex});

fprintf('Pole figure %s of %s, %d measurements.\n',char(pf.h),pf.CS.mineral,length(pf.r))

% average duplicate grid points (pole, antipodal equator) before the fit
r = vector3d(pf.r(:)); r.antipodal = true;
[r,~,ind] = unique(r);
I = accumarray(ind,pf.intensities(:),[],@mean);

f = S2FunHarmonic.interpolate(r,I,'bandwidth',bwFit,'regularization',1e-6,'SobolevIndex',2,'maxit',300);
fprintf('Relative residual of the fit: %.3f\n',norm(f.eval(r)-I)/norm(I))

% non negative with mean 1
f = max(f,0);
f.bandwidth = bwFit;
f.antipodal = true;
f = f ./ mean(f);
f.frame = pf.frame;   % plotting convention of the measured pole figure

fprintf('Pole density function: max %.1f times uniform.\n',max(f))


%% Optimal Sampling

sampleOpt = {'bandwidth',bw,'maxIter',10000,'tol',1e-10*degree,'lbfgs'};

vOpt = cell(size(MM)); vOptW = cell(size(MM)); cOptW = cell(size(MM));
timeOpt = zeros(size(MM)); timeOptW = zeros(size(MM));
for i = 1:length(MM)
  fprintf('M = %d\n',MM(i))
  rng(0)
  v = discreteSample(f,MM(i));

  tic
  vi = optimalSample(f,v,sampleOpt{:});
  timeOpt(i) = toc;
  vi.antipodal = true; vi.frame = f.frame;
  vOpt{i} = vi;

  tic
  [vi,cOptW{i}] = optimalSample(f,v,sampleOpt{:});
  timeOptW(i) = toc;
  vi.antipodal = true; vi.frame = f.frame;
  vOptW{i} = vi;

  save('PoleFigureOptimalSample','vOpt','vOptW','cOptW','timeOpt','timeOptW','MM')
end


%% Error of the Samples
% discrepancy up to 2*bw (Ediscr) and up to bw (EdiscrL)

load('PoleFigureOptimalSample')

discr = @(v,varargin) [discrepancy(f,v,varargin{:},discrOpt{:}), ...
  discrepancy(f,v,varargin{:},discrOptL{:})] / sum(f);

[Ediscr_Opt,Ediscr_OptW,EdiscrL_Opt,EdiscrL_OptW] = deal(zeros(size(MM)));
for i = 1:length(MM)
  fprintf('optimal M = %d\n',MM(i))
  d = discr(vOpt{i});
  Ediscr_Opt(i) = d(1); EdiscrL_Opt(i) = d(2);
  d = discr(vOptW{i},'weights',cOptW{i});
  Ediscr_OptW(i) = d(1); EdiscrL_OptW(i) = d(2);
end

[Ediscr_Rand,EdiscrL_Rand] = deal(zeros(length(MRand),nRand));
rng(0)
for i = 1:length(MRand)
  fprintf('random M = %d\n',MRand(i))
  for j = 1:nRand
    vj = discreteSample(f,MRand(i));
    vj.antipodal = true;
    d = discr(vj);
    Ediscr_Rand(i,j) = d(1); EdiscrL_Rand(i,j) = d(2);
  end
  save('PoleFigureSamplingError','Ediscr_Opt','Ediscr_OptW','Ediscr_Rand', ...
    'EdiscrL_Opt','EdiscrL_OptW','EdiscrL_Rand','MM','MRand','bw')
end

fprintf('\n        discrepancy up to 2*bw = %d    discrepancy up to bw = %d\n',2*bw,bw)
fprintf('      M   eq          w             eq          w\n')
for i = 1:length(MM)
  fprintf('%7d  %.4e  %.4e    %.4e  %.4e\n',MM(i), ...
    Ediscr_Opt(i),Ediscr_OptW(i),EdiscrL_Opt(i),EdiscrL_OptW(i))
end
fprintf('\n      M   rand 2*bw    rand bw\n')
for i = 1:length(MRand)
  fprintf('%7d  %.4e  %.4e\n',MRand(i),mean(Ediscr_Rand(i,:)),mean(EdiscrL_Rand(i,:)))
end


%% Kernel Halfwidth for the Reconstructions of fig:CompactificationPoleFigure
% minimizes the relative L2 error of the reconstruction

optHalfwidth = @(g) fminbnd(@(hw) norm(f-g(hw))./norm(f),1,25,optimset('TolX',0.1));

load('PoleFigureOptimalSample')
hwOpt  = optHalfwidth(@(hw) calcDensity(vOpt{i0},'halfwidth',hw*degree));
hwOptW = optHalfwidth(@(hw) calcDensity(vOptW{i0},'weights',cOptW{i0},'halfwidth',hw*degree));

% a random sample for comparison, the same draw the optimal samples start from
rng(0)
vRand  = discreteSample(f,MM(i0));
hwRand = optHalfwidth(@(hw) calcDensity(vRand,'halfwidth',hw*degree));

fprintf('\nKernel halfwidths for M = %d: random %.1f deg, equal weights %.1f deg, volume fractions %.1f deg\n', ...
  M,hwRand,hwOpt,hwOptW)


%% Plotting the Pole Figure and the Samples

load('PoleFigureOptimalSample')
c = cOptW{i0};
mk = {'MarkerEdgeColor','k','MarkerFaceColor','k','upper'};
Clim = [0,8.7];

plot(f,'contourf','upper','noGrid')
setColorRange(Clim)
exportPF('PoleFigureDubna.png')

plot(f,'contourf','upper','noGrid','FaceAlpha',0.2)
hold on
plot(vOpt{i0},'MarkerSize',10,mk{:})
hold off
setColorRange(Clim)
exportPF('OptimalSamplingPF.png')

plot(calcDensity(vOpt{i0},'halfwidth',hwOpt*degree),'contourf','upper','noGrid')
setColorRange(Clim)
exportPF('DensityEstimationPF.png')

% marker diameter proportional to the volume fraction
% relative to the equal weight 1/M, so that a point of weight 1/M has the same
% diameter ms as in the other figures. A scalar MarkerSize is the diameter, a
% vector one is passed to scatter as SizeData, which MTEX sets to MarkerSize^2
% for a scalar, hence d.^2.
plot(f,'contourf','upper','noGrid','FaceAlpha',0.2)
hold on
scatter(vOptW{i0},'MarkerSize',(10*M*c).^2,mk{:})
hold off
setColorRange(Clim)
drawnow
exportPF('OptimalSamplingPFWeights.png')

plot(calcDensity(vOptW{i0},'weights',c,'halfwidth',hwOptW*degree),'contourf','upper','noGrid')
setColorRange(Clim)
exportPF('DensityEstimationPFWeights.png')

% the random sample for comparison
plot(f,'contourf','upper','noGrid','FaceAlpha',0.2)
hold on
plot(vRand,'MarkerSize',10,mk{:})
hold off
setColorRange(Clim)
exportPF('DiscreteSamplingPF.png')

plot(calcDensity(vRand,'halfwidth',hwRand*degree),'contourf','upper','noGrid')
setColorRange(Clim)
exportPF('DensityEstimationPFDiscreteSampling.png')

writematrix(c(:),'optimizedWeights_hist.txt')

plot(f,'contourf','upper','noGrid')
mtexColorbar
setColorRange(Clim)
exportPF('ColorbarPF.png')


%% Precompute and Save the Data for tikz
% two tables as in ../OptimalSampling_Dubna, since optimal and random samples
% have different sizes; prefix Discr: discrepancy up to 2*bw, prefix DiscrL:
% up to bw

load('PoleFigureSamplingError')

NumPoints = MM(:);
DiscrOpt = Ediscr_Opt(:);
DiscrOptWeights = Ediscr_OptW(:);
DiscrLOpt = EdiscrL_Opt(:);
DiscrLOptWeights = EdiscrL_OptW(:);
writetable(table(NumPoints,DiscrOpt,DiscrOptWeights,DiscrLOpt,DiscrLOptWeights), ...
  'PoleFigureSamplingErrorOptimal.txt','Delimiter','tab');

NumPoints = MRand(:);
DiscrMeanRand = mean(Ediscr_Rand,2);
[DiscrQ1,DiscrMedian,DiscrQ3,DiscrLowerWhisker,DiscrUpperWhisker] = boxStats(Ediscr_Rand);
DiscrLMeanRand = mean(EdiscrL_Rand,2);
[DiscrLQ1,DiscrLMedian,DiscrLQ3,DiscrLLowerWhisker,DiscrLUpperWhisker] = boxStats(EdiscrL_Rand);
writetable(table(NumPoints,DiscrMeanRand, ...
  DiscrQ1,DiscrMedian,DiscrQ3,DiscrLowerWhisker,DiscrUpperWhisker, ...
  DiscrLMeanRand,DiscrLQ1,DiscrLMedian,DiscrLQ3,DiscrLLowerWhisker,DiscrLUpperWhisker), ...
  'PoleFigureSamplingErrorRandom.txt','Delimiter','tab');


function exportPF(file)
set(gcf,'position',[10,10,1000,1000])
drawnow
exportgraphics(gcf,file,'Resolution',100);
close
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
