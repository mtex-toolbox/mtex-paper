%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%          Texture Evolution for Olivine - Single Slip Model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Uniform initial texture and a single slip system, for which the analytic
% solution is known (SO3FunSBF, Ribe et al. 2018, doi 10.1093/gji/ggy442).
% It is compared, by the truncated L2 discrepancy, with
%   the particle method on numOri optimal orientations,
%   the particle method on numOriRand random orientations,
%   the harmonic method.
%
% Output: SimulationError.txt, images/*Ol_<k>.png and images/ColorbarOl.png
% for fig:OlivineEvolution, Frames/Ol_<k>.png for make_video.sh.

clear

bw         = 48;     % bandwidth of the spin tensor and of the ODF
numIter    = 200;    % explicit Euler steps
numOri     = 512;    % optimal particle route
numOriRand = 2^15;   % random particle route
bwRef      = 2*bw;   % bandwidth of the exact solution and of the discrepancy

% truncated L2 discrepancy at bwRef, see ../DiscrepancyVsL2
discrOpt = {'metric','L2','bandwidth',bwRef,'degreeWeights', ...
  @(l) (l>0) .* 64 ./ ((2*l-1).*(2*l+1).^2.*(2*l+3))};

maxBWold = getMTEXpref('maxSO3Bandwidth');
setMTEXpref('maxSO3Bandwidth',bwRef);


%% Setup

cs = crystalSymmetry('222',[4.779 10.277 5.995],'mineral','olivine');
sSOli = slipSystem(Miller({1,0,0},{1,0,0},{0,0,1},cs,'uvw'),Miller({0,1,0},{0,0,1},{0,1,0},cs,'hkl'));

% slip system: 1 (010)[100], 2 (001)[100], 3 (010)[001]. Not 1: its c-axis
% pole figure stays uniform.
iSS = 2;
sS = sSOli(iSS);

% plane strain, extension along x, shortening along z
E = 0.5 * strainRateTensor([1 0 0; 0 0 0; 0 0 -1]);

cAxis = Miller(0,0,1,cs);
odf0  = SO3FunHarmonic(uniformODF(cs),'bandwidth',bw);

% spin tensor of the ansatz e(g) = 2 <S(g),E> S(g)
S = sSOli.deformationTensor;
fOmega = @(ori) SO3TangentVector(spinTensor(((ori*S(iSS)) : E) .* (ori*S(iSS))),ori);
W = 2 * SO3VectorFieldHarmonic.quadrature(fOmega,cs,'bandwidth',bw);


%% Initial Point Sets and Kernel Halfwidth

% equal weights only, for the uniform ODF the volume fractions stay equal
file = sprintf('OptimalSampling_bw_%02d_M_%03d.mat',bw,numOri);
if exist(file,'file')
  load(file)
else
  rng(0)
  v = orientation.rand(numOri,cs);
  oriOpt = optimalSample(odf0,v,'bandwidth',bw,'maxIter',10000,'tol',0.0001*degree,'lbfgs');
  save(file,"oriOpt")
end

rng(0)
oriRand = orientation.rand(numOriRand,cs);

% for a uniform ODF a wider kernel is always better, so the halfwidth is
% fixed to match the bandwidth instead of fitted
hw = 10;


%% Time Loop

Clim = [0 2.15];   % maximum of all c-axis pole figures of all routes

odfH = odf0;
err_discr = NaN(numIter+1,3);   % harmonic, optimal, random
if ~exist('images','dir'), mkdir('images'); end
if ~exist('Frames','dir'), mkdir('Frames'); end

for k = 0:numIter

  % exact solution at strain k/numIter*E
  if k == 0
    odfE = odf0;
  else
    odfE = SO3FunHarmonic(SO3FunSBF(sS,k/numIter*E),'bandwidth',bwRef);
  end

  if k > 0
    oriRand = doEulerStep(-W/numIter,oriRand,[],'silent');
    oriOpt = doEulerStep(-W/numIter,oriOpt,[],'silent');
    odfH = doEulerStep(-W/numIter,odfH,[],'silent');
    odfH.bandwidth = bw;   % truncate back to bw
  end

  % reconstructions, for the images only
  odfOpt  = calcDensity(oriOpt,'halfwidth',hw*degree);
  odfRand = calcDensity(oriRand,'halfwidth',hw*degree);

  err_discr(k+1,1) = discrepancy(odfE,odfH,discrOpt{:}) / sum(odfE);
  err_discr(k+1,2) = discrepancy(odfE,oriOpt,discrOpt{:}) / sum(odfE);
  err_discr(k+1,3) = discrepancy(odfE,oriRand,discrOpt{:}) / sum(odfE);

  if mod(k,50)==0
    saveFrame(odfE,[],cAxis,Clim,sprintf('images/ExactOl_%03d.png',k))
    saveFrame(odfOpt,oriOpt,cAxis,Clim,sprintf('images/ParticleOptOl_%03d.png',k))
    saveFrame(odfH,[],cAxis,Clim,sprintf('images/HarmonicOl_%03d.png',k))
    % too many points to draw
    saveFrame(odfRand,[],cAxis,Clim,sprintf('images/ParticleRand2Power%02d_Ol_%03d.png',log2(numOriRand),k))
  end

  saveVideoFrame(odfE,odfOpt,oriOpt,odfRand,odfH,cAxis,Clim,0.5*k/numIter,err_discr(k+1,:),sprintf('Frames/Ol_%03d.png',k))

  fprintf('render  %3d / %d ;  disc  harmonic %.1e  optimal %.1e  random %.1e\n', ...
    k,numIter,err_discr(k+1,1),err_discr(k+1,2),err_discr(k+1,3));
end

setMTEXpref('maxSO3Bandwidth',maxBWold);

% column names as read by ExampleRibe.tex
colnames = {'iteration','err_discr_Harm','err_discr_Opt', ...
  sprintf('err_discr_Rand_2^%d',log2(numOriRand))};
T = array2table([(0:numIter)', err_discr], 'VariableNames', colnames);
writetable(T,'SimulationError.txt','Delimiter','tab');


%% Colorbar

figure(1)
plotPDF(odf0,cAxis)
h = gcf;
mtexColorbar
mtexColorMap(WhiteJetColorMap(1000))
setColorRange(Clim)
set(h,'position',[10,10,1300,1300])
drawnow
exportgraphics(h,'images/ColorbarOl.png','Resolution',100);


%% Functions

% One video frame, all routes side by side. print instead of exportgraphics
% (which crops to the content), so that all frames have the same pixel size.
function saveVideoFrame(odfE,odfOpt,oriOpt,odfRand,odfH,cAxis,Clim,t,err,file)

figSize = [1900 550];   % pixel
res     = 128;          % dpi

figure(1)
plotPDF(odfE,cAxis,'contours',1000)
mtexColorMap(WhiteJetColorMap(1000))
setColorRange equal
mtexTitle('Exact solution')
nextAxis

plotPDF(odfRand,cAxis,'contours',1000)
mtexColorMap(WhiteJetColorMap(1000))
mtexTitle('Random sample')
nextAxis

plotPDF(odfOpt,cAxis,'contours',1000)
mtexColorMap(WhiteJetColorMap(1000))
hold on
plotPDF(oriOpt,cAxis,'all','MarkerSize',1,'MarkerEdgeColor','k','MarkerFaceColor','k')
hold off
mtexTitle('Optimal sample')
nextAxis

plotPDF(odfH,cAxis,'contours',1000)
mtexColorMap(WhiteJetColorMap(1000))
mtexTitle('Harmonic method')

setColorRange(Clim)

% MTEX accepts the figure size only after it has drawn once
fig = gcf;
for i = 1:5
  set(fig,'position',[10,200,figSize])
  drawnow
end

% strain in whole percent, padded to two digits
p   = round(t*100);
pad = repmat('\phantom{0}', 1, 2-numel(sprintf('%d',p)));
annotation(fig,'textbox',[0.015 0.05 0.30 0.05], ...
  'String', sprintf('$\\varepsilon_{\\mathrm{eq}} = %s%d\\,\\%%$', pad, p), ...
  'Interpreter','latex','FontSize',20,'HorizontalAlignment','left', ...
  'VerticalAlignment','middle','EdgeColor','none');

% discrepancy below random, optimal, harmonic
if all(isfinite(err))
  pos = [0.41 0.66 0.91];
  e = err([3 2 1]);
  for i = 1:3
    if e(i) == 0
      s = '$\mathrm{discr}_2 = 0$';
    else
      s = sprintf('$\\mathrm{discr}_2 = %.1e$',e(i));
    end
    annotation(fig,'textbox',[pos(i) 0.08 0.30 0.05],'String',s, ...
      'Interpreter','latex','FontSize',15,'HorizontalAlignment','left', ...
      'VerticalAlignment','middle','EdgeColor','none');
  end
end

drawnow
print(fig,'-dpng',sprintf('-r%d',res),file);

end


% One snapshot for the paper, without labels
function saveFrame(odf,ori,cAxis,Clim,file)

plotPDF(odf,cAxis,'contours',1000)
mtexColorMap(WhiteJetColorMap(1000))
if ~isempty(ori)
  hold on
  plotPDF(ori,cAxis,'all','MarkerSize',2,'MarkerEdgeColor','k','MarkerFaceColor','k')
  hold off
end
setColorRange(Clim)

fig = gcf;
set(fig,'position',[10,10,500,500])
drawnow
exportgraphics(fig,file,'Resolution',100);

end
