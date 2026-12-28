% MTEX script for the paper
%
%% Parent grain reconstruction by energy minimisation
%
% by Ralf Hielscher
%
% * to run the script at least MTEX 7.3 has to be installed
% * figure 2 needs the four maps |*ContinuousSCMV*.ctf| of the record https://doi.org/10.5281/zenodo.8348372 in |data|
%
%% Section 1 - Introduction
%
%% Figure 1 - two twin bands in a martensite map
% The orientation relationship is fitted on the whole map.

ebsd = mtexdata('martensite','silent');
segmentation = {'angle',2*degree,'minPixel',2,'alpha',12,'closeInnerBoundary'};

[grains,ebsd] = calcGrains(ebsd,segmentation{:});
job = parentGrainReconstructor(ebsd,smoothBoundary(grains));
job.p2c = orientation.KurdjumovSachs(job.csParent,job.csChild);
job.calcParent2Child;
p2c = job.p2c;

%%
% The region energy with one parent orientation per child grain, then per
% pixel. The surroundings of the two bands take about a minute. The paper
% reconstructs the whole map, which takes much longer. The labels of a few
% pixels depend on the section.

ebsd = ebsd(ebsd.inpolygon([255 6 83 68]));
[grains,ebsd] = calcGrains(ebsd,segmentation{:});
job = parentGrainReconstructor(ebsd,smoothBoundary(grains),p2c);

job.calcParentFromRegionEnergy('twin',CSL(3,job.csParent));
byGrain = job.calcParentEBSD;

job.calcTwinPixels('alpha',12);
byPixel = job.calcParentEBSD;

%%
% The largest family. Its host has the twinId 0.

measured = ~isnan(ebsd.rotations);
family = byGrain.prop.familyId;
family = family == mode(family(measured & family > 0));
in = measured & family;

before = byGrain.prop.twinId;
after  = byPixel.prop.twinId;
twinId = mode(after(in & after > 0));

% the pixels on the host or this twin, also those of the child grains without a measured orientation
labelled = family & ismember(before,[0 twinId]) & ismember(after,[0 twinId]);

% the misfit of the measured orientations to the variants of the host and of the twin
host = byPixel.orientations(find(in & after == 0,1));
twin = byPixel.orientations(find(in & after == twinId,1));
misfit = @(p) min(angle_outer(ebsd.orientations(in),variants(p2c,p)),[],2);
fitsHost = misfit(host) <= 5*degree;
fitsTwin = misfit(twin) <= 5*degree;

moved = before(in) ~= after(in);
fprintf('%d of %d reassigned pixels fit host and twin within 5 degree\n',nnz(moved & fitsHost & fitsTwin),nnz(moved))

%%

S = paperFigure; w = (S.width - 2*S.gap)/3; h = w*129/159; [f,T] = S.figure(h + 28);

% columns and rows of the pixels, step 0.5
col = 1 + round(2*(ebsd.pos.x - 257)); row = 1 + round(2*(ebsd.pos.y - 8));

% 1 host, 2 twin, 3 fits both, 4 fits neither
fit = 4*ones(nnz(in),1); fit(fitsHost) = 1; fit(fitsTwin) = 2; fit(fitsHost & fitsTwin) = 3;
shown = {in,labelled,labelled}; class = {fit, 1 + (before(labelled) == twinId), 1 + (after(labelled) == twinId)};
name = {'(a) Orientation fit','(b) One label per child grain','(c) One label per pixel'};
color = [1 1 1; S.host; S.twin; S.both; S.neither];

% the trace of the twin plane
trace = 11*normalize(cross(axis(host,twin),zvector));

for i = 1:3

  label = zeros(129,159); label(sub2ind(size(label),row(shown{i}),col(shown{i}))) = class{i};
  x = (i-1)*(w + S.gap); region = S.outlines(label); V = [region.allV.x(:) region.allV.y(:)];
  ax = S.map(f,[x 16 w h],ones([size(label) 3])); set(ax,'YDir','normal','Visible','off')

  % the outer outline of every region, the largest first
  outer = arrayfun(@(p,n) V(p{1}(1:end-n),:),region.poly,region.inclusionId,'UniformOutput',false);
  [~,order] = sort(cellfun(@(v) polyarea(v(:,1),v(:,2)),outer),'descend');
  for k = order(:).'
    c = color(1 + region.prop.label(k),:);
    patch(ax,outer{k}(:,1),outer{k}(:,2),c,'EdgeColor',c,'LineWidth',.05)
  end
  S.text(T,x,h+21,name{i});

  if i == 1
    S.scaleBar(T,8,24,20*w/159,'10\,$\mu$m')
  else
    plot(T,x+w-14+[-1 1]*trace.x,34+[-1 1]*trace.y,'k','LineWidth',1.2)
    S.text(T,x+w,19,'$\{111\}$ trace','HorizontalAlignment','right');
  end

end

S.legend(T,[0 S.width],1.5,color([2:5 1],:),{'host','twin','fits both','fits neither','no data shown'})
S.save(f,'ambiguityMartensite')

%% Figure 2 - the last map of continuous cooling bainite
% The child map with its retained austenite, the austenite measured before the
% transformation and the two reconstructions published with them.

% rotations between the Euler angles and the axes of the map
turnY = rotation.byAxisAngle(yvector,180*degree);
turnZ = rotation.byAxisAngle(zvector,180*degree);

child   = EBSD.load('data/BainiteContinuousSCMV_415.0DegC.ctf','EulerCorrection',turnY);
hot     = EBSD.load('data/AusteniteContinuousSCMV_496.0DegC.ctf','EulerCorrection',turnY);
aztec   = EBSD.load('data/ReconstructedContinuousSCMVCrystal.ctf','EulerCorrection',turnY);
mtex510 = EBSD.load('data/ReconstructedContinuousSCMVMTex.ctf','EulerCorrection',turnZ);

%% Our reconstructions
% The orientation relationship is measured between the child grains and the austenite.

p2c = orientation(quaternion(0.927235837,0.066317904,-0.050446119,0.365090164),child('Iron fcc').CS,child('Iron bcc').CS);

[grains,child] = calcGrains(child,'angle',3*degree,'minPixel',2,'alpha',12,'closeInnerBoundary');
grains = smoothBoundary(grains);

job = parentGrainReconstructor(child,grains,p2c);
job.calcParentFromRegionEnergy('twin',CSL(3,job.csParent));
R = job.calcParentEBSD;

job.calcTwinPixels('alpha',12);
Rplus = job.calcParentEBSD;

job = parentGrainReconstructor(child,grains,p2c);
job.calcParentFromNeighborEnergy('twin',CSL(3,job.csParent));
N = job.calcParentEBSD;

job.calcTwinPixels('alpha',12);
Nplus = job.calcParentEBSD;

%% The measured austenite at the pixels of the child map

% the austenite grains of the hot map
hot('Iron bcc').phase = 0;
[~,hot] = calcGrains(hot,'angle',5*degree,'minPixel',3);

% the pixel of the hot map at every pixel of the child map
sz = size(child); [y,x] = ndgrid(0:sz(1)-1,0:sz(2)-1);
col = 1 + round(1.000389*x + 0.000083*y + 1.038339);
row = 1 + round(-0.000314*x + 0.99731*y - 8.716518);
in = col >= 1 & col <= sz(2) & row >= 1 & row <= sz(1);
at = sub2ind(sz,row(in),col(in));

measured = orientation.nan(sz,p2c.CS); measured(in) = hot.rotations(at);
label = zeros(sz); label(in) = hot.grainId(at); label(isnan(measured)) = 0; measured(label == 0) = NaN;

% the bainite pixels with a measured austenite orientation
isBainite = reshape(child.phaseId == child.name2id('Iron bcc') & ~isnan(child.rotations(:)),sz);
scored = isBainite & label > 0;

%% The maps and their errors

S = paperFigure; w = (S.width - 5*S.gap)/6; h = w*sz(1)/sz(2); top = h + 35; [f,T] = S.figure(top + h + 19);
color = [1 1 1; S.right; S.twin; S.elsewhere; S.none];
austenite = S.outlines(label(nearest(label > 0,3)));

S.map(f,[0 top w h],S.ipf(measured),austenite); S.text(T,0,top+h+12.5,'measured'); S.text(T,0,top+h+3,'austenite');

ori = orientation(child.rotations,p2c.SS); ori(~isBainite) = NaN; im = reshape(S.ipf(ori),[],3);
im(child.phaseId == child.name2id('Iron fcc') & ~isnan(child.rotations(:)),:) = S.retained(1);
S.map(f,[0 23 w h],reshape(im,[sz 3])); S.text(T,0,h+26,'child map');

parent = {aztec,mtex510,R,N,Nplus,Rplus};
name = {{'','AZtecCrystal'},{'variant graph,','5.10'},{'region','energy'},{'neighbour','energy'},{'neighbour','+ pixel step'},{'region','+ pixel step'}};

for i = 1:6

  ori = reshape(orientation(parent{i}.rotations,p2c.CS),sz);
  ori(parent{i}.phaseId ~= parent{i}.name2id('Iron fcc')) = NaN;
  [class,right] = compare(ori,measured,scored);
  fprintf('%s %s: %.1f %% right\n',name{i}{:},right)
  if i == 6, break, end   % the region energy with pixel step is not in the figure

  % for the display close the narrow gaps between the bainite pixels and give parents under 30 pixels to those around them
  ori = ori(nearest(isBainite | ~isnan(ori),3));
  ebsd = child; ebsd.rotations = rotation(ori); ebsd.phaseId(:) = 1; ebsd.phaseId(~isnan(ori)) = child.name2id('Iron fcc');
  [grains,ebsd] = calcGrains(ebsd,'angle',5*degree,'minPixel',30,'alpha',5);
  ori(isnan(ebsd.rotations(:))) = NaN; ori = ori(nearest(reshape(~ebsd.isIndexed(:) | ~isnan(ori(:)),sz),30));

  x = i*(w + S.gap);
  S.map(f,[x top w h],S.ipf(ori),smoothBoundary(grains),child.dPos);
  S.map(f,[x 23 w h],reshape(color(1 + class(nearest(class > 0,3)),:),[sz 3]),austenite);
  S.text(T,x,top+h+12.5,name{i}{1}); S.text(T,x,top+h+3,name{i}{2});

end

%%

% 30 micrometres at a step of 0.15
t = S.text(T,S.width,h+26,'30\,$\mu$m','HorizontalAlignment','right'); len = 200*w/sz(2);
rectangle(T,'Position',[t.Extent(1)-len-3 h+28 len 1.2],'FaceColor','k','EdgeColor','none')

% the colours of the orientations
key = ipfColorKey(p2c.CS); [x,y] = meshgrid(linspace(0,.42,200),linspace(.37,0,180));
r = vector3d(2*x,2*y,1-x.^2-y.^2); im = key.dirMap.direction2color(Miller(r,p2c.CS)); im(r.x < r.y | r.z < r.x,:) = 1;
ax = S.map(f,[16 .5 22.7 20],reshape(im,[size(x) 3])); ax.Visible = 'off';
t = linspace(0,atan(sqrt(.5)),30); s = 54./(sqrt(2) + cos(t));
plot(T,[16 16+s.*cos(t) 16],[.5 .5+s.*sin(t)*sqrt(2) .5],'k','LineWidth',.4)
S.text(T,14,1,'001','HorizontalAlignment','right'); S.text(T,41,1,'101'); S.text(T,39,14,'111');

S.legend(T,100,12,color(2:4,:),{'within 5$^\circ$ of the measured austenite','on a $\Sigma3$ twin of it','elsewhere'})
S.legend(T,100,1.5,[S.none; S.retained],{'no parent','retained austenite'})
S.save(f,'methodsCcb')

%%

function [class,right] = compare(parent,measured,scored)
% class of the scored pixels: 1 right, 2 on a twin, 3 elsewhere, 4 without a parent, 0 not scored
%
% for the share of right pixels in per cent a pixel without a parent takes the nearest one
open = scored & isnan(parent);
parent = parent(nearest(~isnan(parent),inf));

mori = inv(parent(scored)) .* measured(scored);
c = 3*ones(size(mori));
c(angle(mori,CSL(3,mori.CS)) < 5*degree) = 2;
c(angle(mori) < 5*degree) = 1;

right = 100*mean(c == 1);
class = zeros(size(open)); class(scored) = c; class(open) = 4;
end

function at = nearest(on,r)
% the index of every pixel, for a pixel that is not on that of the nearest one within r that is
at = reshape(1:numel(on),size(on)); [io,jo] = find(~on);
[i,j] = find(on & conv2(~on,ones(3),'same') > 0);   % the nearest one has a neighbour that is not on
[near,d] = pointSearch([i j],[io jo],1); in = d <= r;
at(sub2ind(size(on),io(in),jo(in))) = sub2ind(size(on),i(near(in)),j(near(in)));
end
