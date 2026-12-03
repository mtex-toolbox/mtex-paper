%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%   Which error measure notices that a sample does not belong to an ODF?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% fig:DiscvsL2. Samples of M orientations drawn from a unimodal ODF f are
% compared with f and with f rotated by delta degrees about the specimen
% y-axis. Measures (all divided by the integral of f):
%   Discr   untruncated L2 discrepancy D_2
%   DiscrL  D_2 truncated at L, as everywhere else in the paper
%   Dirich  plain L2 distance at bandwidth L
%   L2Opt   relative L2 error of a kernel density estimate, optimal halfwidth
%   W1      Wasserstein-1 distance, see Wasserstein/
%
% Output: Contrast.txt and Detection.txt. Run the first cell first.

clear
addpath('Wasserstein')

cs = crystalSymmetry('432');

% copper component
hwODF = 10*degree;
ori0 = orientation.byEuler(90*degree,35*degree,45*degree,cs);
odf1 = unimodalODF(ori0,'halfwidth',hwODF);

% misalignment in degree; delta = 0 is the anchor (contrast 1)
deltaCoarse = 0:8;
deltaFine   = 0:0.25:5;
delta = unique([deltaCoarse,deltaFine]);

M = 512;
L = 96;                         % = 2*bw of the rest of the paper
hwGrid = 1.5:0.5:25;            % halfwidths for the reconstruction
nTrials = 100;
wassBW = 16;                    % the W1 solver returns NaN at 48

maxBWold = getMTEXpref('maxSO3Bandwidth');
setMTEXpref('maxSO3Bandwidth',L);

% candidate ODFs at bandwidth L, index 1 is the true one
odfCand = {odf1};
for i = 1:length(delta)
  rot = rotation.byAxisAngle(vector3d.Y,delta(i)*degree);
  odfCand{i+1} = unimodalODF(orientation(rot.*rotation(ori0),cs),'halfwidth',hwODF);
end
nCand = numel(odfCand);

massCand = zeros(nCand,1); normCand = zeros(nCand,1);
for i = 1:nCand
  f = SO3FunHarmonic(odfCand{i},'bandwidth',L);
  f.bandwidth = L;              % MTEX truncates, pad back up
  odfCand{i} = f;
  massCand(i) = sum(f);
  normCand(i) = norm(f);
end

% tag, options of discrepancy
dSpec = {
  'Discr'   {'metric','D_2'}
  'DiscrL'  {'metric','L2','degreeWeights',@(l) (l>0) .* 64 ./ ((2*l-1).*(2*l+1).^2.*(2*l+3))}
  'Dirich'  {'metric','L2'}};
nD = size(dSpec,1);


%% Draw the samples
% from the SO3FunRBF itself, which is unbiased at every degree

rng(0)
oriSample = cell(1,nTrials);
for j = 1:nTrials
  oriSample{j} = discreteSample(odf1,M);
end
save('Samples','oriSample','M','nTrials')


%% Discrepancies

load('Samples')

S_D = zeros(nTrials,nCand,nD);
for j = 1:nTrials
  fprintf('Discrepancies, sample %d\n',j)
  for b = 1:nD
    for k = 1:nCand
      S_D(j,k,b) = discrepancy(odfCand{k},oriSample{j},dSpec{b,2}{:}, ...
        'bandwidth',L) / massCand(k);
    end
  end
end
save('DScores','S_D')


%% L2 error of a kernel density estimate
% one adjoint transform per sample, the halfwidths by convolution

load('Samples')

Erel_L2opt = zeros(nTrials,nCand);
hw_L2opt = zeros(nTrials,nCand);
for j = 1:nTrials
  fprintf('Reconstruction, sample %d\n',j)
  ori = oriSample{j};
  muH = SO3FunHarmonic.adjoint(ori(:),ones(numel(ori),1)/numel(ori),'bandwidth',L);
  E = zeros(length(hwGrid),nCand);
  for h = 1:length(hwGrid)
    kde = symmetrise(conv(muH,SO3DeLaValleePoussinKernel('halfwidth',hwGrid(h)*degree)));
    for k = 1:nCand
      E(h,k) = norm(odfCand{k}-kde)/normCand(k);
    end
  end
  [Erel_L2opt(j,:),h0] = min(E,[],1);
  hw_L2opt(j,:) = hwGrid(h0);
end
save('L2Scores','Erel_L2opt','hw_L2opt')

nEdge = nnz(hw_L2opt == hwGrid(1) | hw_L2opt == hwGrid(end));
if nEdge > 0
  fprintf('\nWARNING: %d optimal halfwidths on the edge of hwGrid\n',nEdge)
end


%% Wasserstein-1 distance
% the most expensive cell; resumes from WScores.mat

load('Samples')

if exist('WScores.mat','file')
  W = load('WScores');
  assert(W.wassBW == wassBW && isequal(W.delta,delta), ...
    'WScores.mat belongs to other settings, delete it to start over')
  S_W = W.S_W; doneW = W.doneW;
else
  S_W = NaN(nTrials,nCand);
  doneW = false(nTrials,1);
end

for j = find(~doneW).'
  fprintf('Wasserstein, sample %d\n',j)
  for k = 1:nCand
    S_W(j,k) = wassersteinError(odfCand{k},oriSample{j},[],'bandwidth',wassBW);
  end
  doneW(j) = true;
  save('WScores','S_W','doneW','wassBW','delta','nTrials')
end

if any(isnan(S_W),'all')
  fprintf('\nWARNING: %d Wasserstein calls did not converge (NaN)\n',nnz(isnan(S_W)))
end


%% Precompute and save the data for tikz
% contrast: mean score of the wrong ODF / mean score of the true one
% detection: fraction of wrong scores above the 95% quantile of the true ones

load('DScores'), load('L2Scores'), load('WScores','S_W')

tags = [dSpec(:,1)',{'L2Opt','W1'}];
scores = [arrayfun(@(b) S_D(:,:,b),1:nD,'UniformOutput',false),{Erel_L2opt,S_W}];

[~,iC] = ismember(deltaCoarse,delta);
[~,iF] = ismember(deltaFine,delta);
TC = table(deltaCoarse(:),'VariableNames',{'Delta'});
TF = table(deltaFine(:),'VariableNames',{'Delta'});
for m = 1:numel(tags)
  S = scores{m};
  contrast = mean(S(:,2:end),1) / mean(S(:,1));
  detRate = mean(S(:,2:end) > quantile(S(:,1),0.95),1);
  col = sprintf('%s%d',tags{m},M);
  TC.(col) = contrast(iC)';
  TF.(col) = detRate(iF)';
end
writetable(TC,'Contrast.txt','Delimiter','tab');
writetable(TF,'Detection.txt','Delimiter','tab');

setMTEXpref('maxSO3Bandwidth',maxBWold);
