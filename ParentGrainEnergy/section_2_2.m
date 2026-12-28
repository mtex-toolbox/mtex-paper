% MTEX script for the paper
%
%% Parent grain reconstruction by energy minimisation
%
% by Ralf Hielscher
%
% * to run the script at least MTEX 7.3 has to be installed
%
%% Section 2.2 - Two energies for the parent microstructure
%
%% The cost functions with the default parameters

% neighbour energy: cost per unit boundary length of a misorientation omega between two parent orientations
tau = 5*degree;
costN = @(omega) 1 - exp(-(omega./tau).^2);

% region energy: cost per unit area of a misfit omega, scale k = 1
delta = 2*degree; C = 6.25; k = 1;
costR = @(omega) min(max(omega./(k*delta) - 1,0).^2, C);

fprintf('at 5 degree the costs are %.2f and %.2f\n',costN(5*degree),costR(5*degree))

%% Figure 3 - the cost of a misorientation and of a misfit

S = paperFigure; [f,T] = S.figure(120);

omega = linspace(0,12.5,500)*degree; ax = S.axes(f,[35 25 150 78]);
plot(ax,omega./degree,costN(omega),'k','LineWidth',1.2)
plot(ax,[0 12.5],[1 1],'k--',[5 5],[0 costN(tau)],'k--','LineWidth',.4)
set(ax,'XLim',[0 13],'YLim',[0 1.18],'XTick',5,'XTickLabel','$\tau$','YTick',[0 1])
S.text(T,190,22,'$\omega$'); S.text(T,35,109,'$1-\chi(\omega)$','HorizontalAlignment','center');

omega = linspace(0,9.4,500)*degree; ax = S.axes(f,[250 25 150 78]); top = (1+sqrt(C))*k*delta;
plot(ax,omega./degree,costR(omega),'k','LineWidth',1.2)
plot(ax,[0 top top]./[1 degree degree],[C C 0],'k--','LineWidth',.4)
set(ax,'XLim',[0 9.8],'YLim',[0 7.4],'XTick',[k*delta top]./degree,'XTickLabel',{'$k\delta$','$(1+\sqrt{C})\,k\delta$'}, ...
  'YTick',[0 C],'YTickLabel',{'$0$','$C$'})
S.text(T,405,22,'$\omega$'); S.text(T,250,109,'$f(\omega)$','HorizontalAlignment','center');

S.save(f,'loss')
