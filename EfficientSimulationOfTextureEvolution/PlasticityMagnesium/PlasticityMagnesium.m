%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%                    Texture Evolution for Rolled Magnesium
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Fibre texture, deformed by
%   the particle method on a random sample of 2^15 orientations and on the
%   optimal samples of 512 orientations of ../OptimalSampling_Magnesium,
%   the harmonic method, once truncated and once smoothed.
%
% Output: images/*.png for the figures, Frames/Mg_<k>.png for
% make_video.sh, MagnesiumTaylor_bw<bw>.mat and MagnesiumReference_bw<bw>.mat
% for ../OptimalSampling_Magnesium/ErrorAfterDeformation.m.

clear

bw      = 48;    % bandwidth of the spin tensor and of the ODF
epsEq   = 0.7;   % von Mises equivalent strain at the end of the deformation
numIter = 180;   % explicit Euler steps
nSnap   = 3;     % snapshots every numIter/nSnap steps, i.e. 0, 15, 30, 45 %

oriFile = '../OptimalSampling_Magnesium/OptimalOri.mat';
if ~exist(oriFile,'file'), error('Run ../OptimalSampling_Magnesium first.'), end
load(oriFile,'oriOpt','oriWOpt','weightWOpt')
oriOpt = oriOpt{7};   % M = 512
oriWOpt = oriWOpt{7};
weightWOpt = weightWOpt{7};

cs = crystalSymmetry.load('Mg-Magnesium.cif');
cs = cs.properGroup;
odf = fibreODF(cs.cAxis, vector3d.Z,'halfwidth',20*degree);
odf0 = SO3FunHarmonic(odf);

rng(0)
oriRand = discreteSample(odf0,2^15);

maxBWold = getMTEXpref('maxSO3Bandwidth');
setMTEXpref('maxSO3Bandwidth',2*bw);


%% Setup

if ~isfolder('images'), mkdir('images'); end
if ~isfolder('Frames'), mkdir('Frames'); end

cAxis = Miller(0,0,1,cs);

% slip systems of warm magnesium, with CRSS
sSwarm = [slipSystem.basal(cs,1),...
  slipSystem.prismatic2A(cs,15),...
  slipSystem.pyramidalCA(cs,10),...
  slipSystem.twinC1(cs,100)];
sS = sSwarm.symmetrise;

% uniaxial tension along x
eps = epsEq * strainTensor(diag([1 -0.5 -0.5]));

taylorFile = sprintf('MagnesiumTaylor_bw%d_EpsEq%0.2f.mat',bw,epsEq);
if exist(taylorFile,'file')
  load(taylorFile,'M','W')
else
  [M,~,W] = calcTaylor(eps,sS,'bandwidth',bw);
  save(taylorFile,'M','W')
end


%% fig:SimpleDeformationMg

sigma = (0:12:48)*degree;

% the orientations move along Omega = -W; mass accumulates where div < 0 (blue)
figure(1)
plotSection(div(-W),'sigma',sigma,'noGrid')
x = linspace(0.25,1,100)';
cmap = [x,x,ones(100,1); ones(99,1),flip(x(1:end-1)),flip(x(1:end-1))];
mtexColorMap(flip(cmap))
mtexColorbar
hold on
plot(-W,'add2all','linewidth',1.2,'color','k','arrowSize',15,'resolution',12*degree,'noGrid')
hold off
exportSections('images/DivergenceSpinTensorMg.png')

% uniform ODF, before and after
f = uniformODF(cs);
plotSections(f,sigma,[0,21.98],'images/uniformODF.png')
f = doEulerStep(-W,f,20); % computed with L=96
plotSections(f.smooth('halfwidth',2.5*degree),sigma,[0,21.98],'images/deformeduniformODF.png')

% Colorbar
figure(1)
plotSection(f,'sigma',0,'noGrid')
h = gcf;
mtexColorbar
setColorRange([0,21.98])
set(h,'position',[10,10,700,650])
drawnow
exportgraphics(h,'images/ColorbarUniformMg.png','Resolution',100);

% fibre ODF with a Gaussian profile, before and after
hw  = 15*degree;
psi = S2KernelHandle(@(t) exp(-log(2)/sin(hw)^2 * t.^2));
f = fibreODF(cs.cAxis,vector3d.Z,psi);
f = SO3FunHarmonic(f,'bandwidth',48);
f = f / mean(f);
plotSections(f,sigma,[0,72.1],'images/fibreODF.png')
f = doEulerStep(-W,f,20);  % computed with L=96
plotSections(f.smooth('halfwidth',2.5*degree),sigma,[0,72.1],'images/deformedfibreODF.png')

% Colorbar
figure(1)
plotSection(f,'sigma',0,'noGrid')
h = gcf;
mtexColorbar
setColorRange([0,72.1])
set(h,'position',[10,10,700,650])
drawnow
exportgraphics(h,'images/ColorbarCrazyFibreMg.png','Resolution',100);


%% Kernel Halfwidth
% optimal for the reconstruction of the initial ODF

errorFun = @(hw) norm(odf0-calcDensity(oriRand,'halfwidth',hw*degree))/norm(odf0);
hwRand = fminbnd(errorFun, 1, 25,optimset('TolX',0.1));

errorFun = @(hw) norm(odf0-calcDensity(oriOpt,'halfwidth',hw*degree))/norm(odf0);
hwOpt = fminbnd(errorFun, 1, 25,optimset('TolX',0.1));

errorFun = @(hw) norm(odf0-calcDensity(oriWOpt,'weights',weightWOpt,'halfwidth',hw*degree))/norm(odf0);
hwWOpt = fminbnd(errorFun, 1, 25,optimset('TolX',0.1));


%% Time Loop

% Clim and the 38.6 below were measured for epsEq = 0.7 and have to be
% re-measured after a change of epsEq
Clim = [0 38];   % maximum of all c-axis pole figures of all routes

% Two harmonic runs, see sec:HarmonicEulerMethod:
%  odfH    truncated to bw every step, which rings (fig:HarmonicODFEvolutionMg)
%  odfH2L  truncated to 2*bw every step. Additionally smoothed with a de la
%          Vallee Poussin kernel of halfwidth hwSmooth at the end and 
%          before plotting
odfH  = odf0;
odfH2L = odf0;
hwSmooth = 1.5*degree;

for k = 0:numIter

  if k > 0
    oriRand = doEulerStep(-W/numIter,oriRand,[],'silent');
    oriOpt = doEulerStep(-W/numIter,oriOpt,[],'silent');
    oriWOpt = doEulerStep(-W/numIter,oriWOpt,[],'silent');
    odfH = doEulerStep(-W/numIter,odfH,[],'silent');
    odfH.bandwidth = bw;
    odfH2L = doEulerStep(-W/numIter,odfH2L,[],'silent');
    odfH2L.bandwidth = 2*bw;
  end

  odfRand = calcDensity(oriRand,'halfwidth',hwRand*degree);
  odfOpt = calcDensity(oriOpt,'halfwidth',hwOpt*degree);
  odfWOpt = calcDensity(oriWOpt,'halfwidth',hwWOpt*degree,'weights',weightWOpt);

  if mod(k,numIter/nSnap)==0
    saveFrame(odfH,[],[],cAxis,Clim,sprintf('images/HarmonicMg_%03d.png',k))
    saveFrame(odfH2L.smooth('halfwidth',hwSmooth),[],[],cAxis,Clim,sprintf('images/HarmonicSmoothMg_%03d.png',k))
    saveFrame(odfRand,[],[],cAxis,Clim,sprintf('images/ParticleRandMg_%03d.png',k))
    saveFrame(odfOpt,oriOpt,[],cAxis,Clim,sprintf('images/ParticleOptMg_%03d.png',k))
    saveFrame(odfWOpt,oriWOpt,weightWOpt,cAxis,Clim,sprintf('images/ParticleWOptMg_%03d.png',k))
  end
   
  saveVideoFrame(odfH2L.smooth('halfwidth',hwSmooth),odfRand,odfOpt,oriOpt,odfWOpt,oriWOpt,weightWOpt,cAxis,Clim,k/numIter*epsEq,sprintf('Frames/Mg_%03d.png',k))

  fprintf('render  %3d / %d\n',k,numIter);
end

setMTEXpref('maxSO3Bandwidth',maxBWold);

odfHs = odfH2L.smooth('halfwidth',hwSmooth);
save(sprintf('MagnesiumReference_bw%d.mat',bw),'odfHs','numIter','epsEq')

%%

saveVideoFrame(odfH2L.smooth('halfwidth',hwSmooth),odfRand,odfOpt,oriOpt,odfWOpt,oriWOpt,weightWOpt,cAxis,Clim,k/numIter*epsEq,sprintf('Frames/Mg_%03d.png',k))


%% Colorbar

figure(1)
plotPDF(odf,Miller(0,0,0,1,cs))
h = gcf;
mtexColorbar
mtexColorMap(WhiteJetColorMap(1000))
setColorRange(Clim)
set(h,'position',[10,10,450,450])
drawnow
exportgraphics(h,'images/ColorbarMg.png','Resolution',100);

figure(1)
plotPDF(odf,Miller(0,0,0,1,cs))
h = gcf;
mtexColorbar
mtexColorMap(WhiteJetColorMap(1000))
setColorRange(Clim)
set(h,'position',[10,10,900,900])
drawnow
exportgraphics(h,'images/ColorbarLargeMg.png','Resolution',100);



%% Functions

function plotSections(f,sigma,clim,file)
figure(1)
plotSection(f,'sigma',sigma,'noGrid')
setColorRange(clim)
exportSections(file)
end

% label the sections with sigma = ...
function exportSections(file)
h = gcf;
tx = findall(h,'type','text');
set(tx,{'String'},regexprep(get(tx,'String'),'^(\$?)(\d+\^\\circ)','$1\\sigma=$2'))
set(h,'position',[10,10,1500,300])
drawnow
exportgraphics(h,file,'Resolution',100);
end

% One video frame, all routes side by side. print instead of exportgraphics
% (which crops to the content), so that all frames have the same pixel size.
function saveVideoFrame(odfH,odfRand,odfOpt,oriOpt,odfWOpt,oriWOpt,weightWOpt,cAxis,Clim,t,file)

figSize = [1800 540];   % pixel
res     = 192;          % dpi

figure(1)
plotPDF(odfRand,cAxis,'contours',1000)
mtexColorMap(WhiteJetColorMap(1000))
setColorRange equal
mtexTitle('Random sample')
nextAxis

plotPDF(odfOpt,cAxis,'contours',1000)
mtexColorMap(WhiteJetColorMap(1000))
hold on
plotPDF(oriOpt,cAxis,'all','MarkerSize',2,'MarkerEdgeColor','k','MarkerFaceColor','k')
hold off
mtexTitle('Optimal sample')
nextAxis

plotPDF(odfWOpt,cAxis,'contours',1000)
mtexColorMap(WhiteJetColorMap(1000))
hold on
plotPDF(oriWOpt,cAxis,'all','MarkerSize',weightWOpt/max(weightWOpt)*12,'MarkerEdgeColor','k','MarkerFaceColor','k')
hold off
mtexTitle('Optimal sample with volume fractions')
nextAxis

plotPDF(odfH,cAxis,'contours',1000)
mtexColorMap(WhiteJetColorMap(1000))
mtexTitle('Harmonic method')

setColorRange(Clim)

% MTEX accepts the figure size only after it has drawn once
fig = gcf;
for i = 1:3
  set(fig,'position',[10,10,figSize])
  drawnow
  if isequal(fig.Position(3:4),figSize), break, end
end

% strain in whole percent, padded to two digits
p   = round(t*100);
pad = repmat('\phantom{0}', 1, 2-numel(sprintf('%d',p)));
annotation(fig,'textbox',[0.015 0.05 0.30 0.05], ...
  'String', sprintf('$\\varepsilon_{\\mathrm{eq}} = %s%d\\,\\%%$', pad, p), ...
  'Interpreter','latex','FontSize',20,'HorizontalAlignment','left', ...
  'VerticalAlignment','middle','EdgeColor','none');

drawnow
print(fig,'-dpng',sprintf('-r%d',res),file);

end


% One snapshot for the paper, without labels
function saveFrame(odf,ori,weights,cAxis,Clim,file)

plotPDF(odf,cAxis,'contours',1000)
if ~isempty(ori)
  if isempty(weights)
    ms = 2;
  else
    ms = weights/max(weights)*15;
  end
  hold on
  plotPDF(ori,cAxis,'all','MarkerSize',ms,'MarkerEdgeColor','k','MarkerFaceColor','k')
  hold off
end
setColorRange(Clim)

fig = gcf;
set(fig,'position',[10,10,500,500])
drawnow
exportgraphics(fig,file,'Resolution',100);

end
