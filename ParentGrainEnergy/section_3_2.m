% MTEX script for the paper
%
%% Parent grain reconstruction by energy minimisation
%
% by Ralf Hielscher
%
% * to run the script at least MTEX 7.3 has to be installed
% * the unpacked files of the record https://doi.org/10.5281/zenodo.25694286 have to be in |data|
%
%% Section 3.2 - Simulated maps with a known parent
%
%% Figure 5 - the steps of the simulation
% The simulation is a Python program, |simulation| in the record.
% |simulationSteps.mat| holds its state after every step, for a map like IB: the
% label of the parent grain at every pixel, the orientations of the parent grains
% in steps 1 to 3 and those of the child pixels in steps 4 to 6, as quaternions
% times 10000, zero where nothing has transformed or nothing is indexed.

s = load('simulationSteps.mat');
cs = crystalSymmetry('m-3m','mineral','iron');

S = paperFigure; w = (S.width - 2*S.gap)/3; h = w*330/440; [f,T] = S.figure(2*h + 27);

for i = 1:6

  label = double(s.(sprintf('label%d',i)));
  if i <= 3
    q = double(s.(sprintf('parent%d',i))); q = q(label,:);
  else
    q = reshape(double(s.(sprintf('child%d',i)))/10000,[],4); q(~any(q,2),:) = NaN;
  end
  ori = reshape(orientation(quaternion(q(:,1),q(:,2),q(:,3),q(:,4)),cs),size(label));

  x = mod(i-1,3)*(w + S.gap); y = (i <= 3)*(h + 15) + .5;
  S.map(f,[x y w h],S.ipf(ori),S.outlines(label)); S.text(T,x,y+h+3,['(' 'a'+i-1 ')']);

end

S.save(f,'simulationSteps')

%% Figure 6 - four simulated maps
% The parents above and the child maps below, the central 420 x 420 pixels.

addpath data
seed = [111 102 119 108]; n = 420;

w = (S.width - 3*S.gap)/4; [f,T] = S.figure(2*w + S.gap + 12);

for i = 1:4

  m = readMap(sprintf('data/maps/map%d.h5',seed(i)));
  at = floor((size(m.label) - n)/2); row = at(1) + (1:n); col = at(2) + (1:n);

  % child orientations, NaN where not indexed
  child = orientation(m.ebsd.rotations,m.p2c.SS); child(~m.ebsd.isIndexed) = NaN; child = reshape(child,size(m.label));

  grains = S.outlines(m.label(row,col)); x = (i-1)*(w + S.gap);
  S.map(f,[x w+S.gap+.5 w w],S.ipf(m.reference(row,col)),grains);
  S.map(f,[x .5 w w],S.ipf(child(row,col)),grains);
  S.text(T,x,2*w+S.gap+3.5,['(' 'a'+i-1 ')']);

end

S.save(f,'simulationRange')
