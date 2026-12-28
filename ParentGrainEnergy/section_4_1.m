% MTEX script for the paper
%
%% Parent grain reconstruction by energy minimisation
%
% by Ralf Hielscher
%
% * to run the script at least MTEX 7.3 has to be installed
% * the folder |tables| of |programs.zip| of the record https://doi.org/10.5281/zenodo.25694286 has to be in |data|
%
%% Section 4.1 - Reconstructing a child map
%
%% The scores of the 200 simulated maps
% The share of right pixels in per cent for the variant graph method V, the
% neighbour energy N, the region energy R and both with the pixel step, N+ and R+.

maps = readtable('data/tables/maps.csv','VariableNamingRule','preserve');
s = readtable('data/tables/scoresSimulated.csv','TextType','string');
s = s(s.relationship == "given" & s.reference == "hot map",:);

right = @(method) s.right(s.method == method);
assert(isequal(s.seed(s.method == "V"),maps.seed))

childGrains = maps.('child grains per parent');
twins = 100*maps.('area in twins');

difference = {right("N")-right("V"), right("R")-right("N"), right("R+")-right("N+")};
fprintf('N is ahead of V on %d of %d maps\n',nnz(difference{1} > 0),numel(twins))

%% Figure 7 - differences between the methods

S = paperFigure; [f,T] = S.figure(150);
x = {log(childGrains),twins,twins}; width = [.35 6 6]; left = [28 171 313];
name = {'N $-$ V (points)','R $-$ N (points)','R+ $-$ N+ (points)'};
ticks = [3 10 30 100 300 1000]; blue = [59 120 181]/255;

for i = 1:3

  ax = S.axes(f,[left(i) 26 108 110]); y = difference{i};
  at = linspace(min(x{i}),max(x{i}),80).'; [m,band] = localMean(x{i},y,at,width(i));
  fill(ax,[at; flipud(at)],[band(:,1); flipud(band(:,2))],blue,'FaceAlpha',.22,'EdgeColor','none')
  scatter(ax,x{i},y,6,blue,'filled','MarkerFaceAlpha',.5)
  plot(ax,at,m,'Color',blue,'LineWidth',1.2)
  yline(ax,0,'Color',[.3 .3 .3],'LineWidth',.5)

  set(ax,'YGrid','on','LineWidth',.5,'XTickLabelRotation',0)
  if i == 1
    set(ax,'XTick',log(ticks),'XTickLabel',ticks,'XLim',[.9 7.4],'YLim',[-9.5 35.5]), xlabel(ax,'child grains per parent','Interpreter','latex')
  else
    set(ax,'XTick',0:20:40,'YTick',-15:5:5,'XLim',[-2.6 55],'YLim',[-16.5 9.5]), xlabel(ax,'area in twins (\%)','Interpreter','latex')
  end
  ylabel(ax,name{i},'Interpreter','latex'), S.text(T,left(i)-26,141,['(' 'a'+i-1 ')']);

end

S.save(f,'simulationScores')

%%

function [m,band] = localMean(x,y,at,width)
% mean with normal weights of the given width, and its 95 % band over 1000 bootstrap samples of the maps
rng(1); n = numel(x); w = exp(-((at - x.')./width).^2/2);
mean = @(i) w(:,i) * y(i) ./ sum(w(:,i),2);
m = mean(1:n); b = cell2mat(arrayfun(@(k) mean(randi(n,n,1)),1:1000,'UniformOutput',false));
b = sort(b,2); band = b(:,[25 975]);
end
