function S = paperFigure
% the look of the figures, lengths in points at printed size
%
% Example
%   S = paperFigure; [f,T] = S.figure(100);
%   S.map(f,[0 0 100 80],S.ipf(ori),S.outlines(label)), S.text(T,0,85,'(a)')
%   S.save(f,'myFigure')

S = struct('width',423,'font',8,'line',.3,'gap',4,'host',[.76 .87 .95],'twin',[.02 .36 .35],'both',[.89 .60 .13], ...
  'neither',[.45 .45 .45],'right',[.90 .90 .89],'elsewhere',[.86 .42 .22],'none',[.08 .08 .08],'retained',[.62 .62 .62]);
S.figure = @newFigure; S.axes = @newAxes; S.map = @map; S.text = @label; S.legend = @legend; S.scaleBar = @scaleBar;
S.ipf = @ipf; S.outlines = @outlines; S.save = @save;

  function [f,T] = newFigure(height)
    % a figure as wide as the text and axes T over all of it for text
    f = figure('Visible',get(0,'DefaultFigureVisible'),'Color','w','Units','points','Position',[20 20 S.width height], ...
      'PaperUnits','points','PaperSize',[S.width height],'PaperPosition',[0 0 S.width height]);
    T = newAxes(f,[0 0 S.width height]); set(T,'XLim',[0 S.width],'YLim',[0 height],'Visible','off')
  end

  function ax = newAxes(f,pos)
    ax = axes(f,'Position',pos./f.PaperSize([1 2 1 2]),'NextPlot','add','FontSize',S.font,'TickLabelInterpreter','latex');
  end

  function ax = map(f,pos,color,grains,step)
    % the colours of the pixels, row by row downwards, and the inner boundaries of the grains, from outlines
    % or, with the step, those of an EBSD map that starts at 0
    ax = newAxes(f,pos); uistack(ax,'bottom'), image(ax,color)
    set(ax,'XLim',[.5 size(color,2)+.5],'YLim',[.5 size(color,1)+.5],'YDir','reverse','XTick',[],'YTick',[], ...
      'Box','on','Layer','top','LineWidth',.4)
    if nargin < 4, return, end
    gB = grains.boundary; gB = gB(all(gB.grainId > 0,2)); F = gB.F; V = [gB.allV.x(:) gB.allV.y(:)];
    if nargin > 4, V = 1 + V/step; end
    new = [true; F(2:end,1) ~= F(1:end-1,2)]; i = (1:size(F,1)).' + 2*cumsum(new) - 1; xy = nan(i(end)+1,2);
    xy(i,:) = V(F(:,2),:); xy(i(new)-1,:) = V(F(new,1),:);
    plot(ax,xy(:,1),xy(:,2),'k','LineWidth',S.line,'LineJoin','round')
  end

  function t = label(ax,x,y,str,varargin)
    t = text(ax,x,y,str,'Interpreter','latex','FontSize',S.font,'VerticalAlignment','baseline',varargin{:});
  end

  function legend(T,x,y,color,str)
    % colours with their names in a row, centred between x(1) and x(2) or from x on
    t = cellfun(@(c) label(T,0,y,c),str); w = arrayfun(@(t) t.Extent(3),t) + 10;
    if numel(x) > 1, x = (sum(x) - sum(w) - 16*(numel(w)-1))/2; end
    x = x + [0 cumsum(w(1:end-1) + 16)];
    for i = 1:numel(w)
      t(i).Position(1) = x(i) + 10; rectangle(T,'Position',[x(i) y-.5 7 7],'FaceColor',color(i,:),'EdgeColor',[.3 .3 .3],'LineWidth',.4);
    end
  end

  function scaleBar(T,x,y,len,str)
    rectangle(T,'Position',[x y len 1.2],'FaceColor','k','EdgeColor','none'); label(T,x+len/2,y+3.5,str,'HorizontalAlignment','center');
  end

  function save(f,name)
    d = fullfile(fileparts(mfilename('fullpath')),'figures'); if ~isfolder(d), mkdir(d), end
    print(f,fullfile(d,[name '.pdf']),'-dpdf','-vector')
  end
end

function color = ipf(ori)
% colours by the crystal direction along the map normal, white without an orientation
key = ipfColorKey(ori); key.inversePoleFigureDirection = zvector;
color = key.orientation2color(ori); color(isnan(ori),:) = 1; color = reshape(color,[size(ori) 3]);
end

function grains = outlines(label)
% the regions of a label image as grains with smooth boundaries, row i and column j at y = i and x = j
[y,x] = ndgrid(1:size(label,1),1:size(label,2)); cs = crystalSymmetry('1','mineral','label');
ebsd = EBSD(vector3d(x(:),y(:),0),rotation.id(numel(label),1),ones(numel(label),1),{cs},struct('grainId',double(label(:))+1));
[grains,ebsd] = calcGrains(ebsd,'grainId','removeQuadruplePoints',false);
grains.prop.label(grains.id2ind(ebsd.grainId),1) = label(:);
grains = smoothBoundary(grains);
end
