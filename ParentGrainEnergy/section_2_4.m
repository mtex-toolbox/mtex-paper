% MTEX script for the paper
%
%% Parent grain reconstruction by energy minimisation
%
% by Ralf Hielscher
%
% * to run the script at least MTEX 7.3 has to be installed
%
%% Section 2.4 - Twinned parent grains
%
%% The variants of a parent and of its twins

csP = crystalSymmetry('m-3m',[3.6 3.6 3.6],'mineral','austenite');
csC = crystalSymmetry('m-3m',[2.87 2.87 2.87],'mineral','ferrite');
p2c = orientation.KurdjumovSachs(csP,csC);

% the parent and its Sigma3 twins on the four {111} planes
host = orientation.id(csP);
n = Miller({1,1,1},{-1,1,1},{1,-1,1},{1,1,-1},csP);
twin = host * orientation.byAxisAngle(n,60*degree,csP,csP);

vHost = variants(p2c,host);

%% Figure 4 - the packet a parent shares with a twin
% The {100} poles of the 24 variants of the parent (filled) and of the twin
% (open circles). The variants in both, coloured, are the packet on the twin
% plane.

S = paperFigure; r = 46; [f,T] = S.figure(2*r + 26);
name = {'(111)','(\bar{1}11)','(1\bar{1}1)','(11\bar{1})'};
h = normalize(symmetrise(Miller({1,0,0},csC)));

for m = 1:4

  vTwin = variants(p2c,twin(m));
  d = min(angle_outer(vHost,vTwin),[],2)./degree;
  shared = d < 1;
  fprintf('twin %d: variants %s are shared, the others are %.1f degree or more from a variant of the twin\n', ...
    m,mat2str(find(shared).'),min(d(~shared)))

  c = [(m-1)*S.width/4 + r + 2, r + 10]; t = linspace(0,2*pi,361);
  plot(T,c(1) + r*cos(t),c(2) + r*sin(t),'k','LineWidth',.8)
  poles(T,c,r,vHost(~shared) * h,3.4,S.host,[.35 .50 .62])
  poles(T,c,r,vHost(shared) * h,3.6,S.both,'none')
  poles(T,c,r,vTwin * h,5.6,'none',S.twin)
  S.text(T,c(1) + r + 2,c(2) - 2.5,'X');
  S.text(T,c(1),c(2) - r - 8.5,'Y','HorizontalAlignment','center');
  S.text(T,c(1),c(2) + r + 6,['twin on $' name{m} '$'],'HorizontalAlignment','center');

end

S.save(f,'twinPackets')

%%

function poles(ax,c,r,p,markerSize,face,edge)
% equal area projection around c, x to the right, y down
p = p(p.z < 1e-6); s = r ./ sqrt(1 - p.z);
plot(ax,c(1) + s.*p.x,c(2) - s.*p.y,'o','MarkerSize',markerSize,'MarkerFaceColor',face,'MarkerEdgeColor',edge,'LineWidth',.4)
end
