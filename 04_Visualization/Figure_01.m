function Figure_01(varargin)
%FIGURE_01 Prolongation and smoothing in cascadic multigrid inversion.
[~,outputDir] = cmg_paths(varargin{:});
[fig,page] = model_page(492,191);
set(fig,'DefaultTextFontName','Times New Roman','DefaultTextFontSize',11, ...
    'DefaultTextHorizontalAlignment','center','DefaultTextInterpreter','latex', ...
    'DefaultLineLineWidth',0.7);
page.ColorOrder = [0 0 0];

% All box coordinates are in points measured from the top left.
node(page,67,90,120,'Coarse grid solution', ...
    '$\left(\widehat{\mathcal{I}}^{(q-1)},\widehat{\xi}^{(q-1)},\widehat{\upsilon}^{(q-1)}\right)$');
node(page,240,45,162,'Magnetization', ...
    '$L^{-1}\left(P_{q-1}^{q}L(\widehat{\mathcal{I}}^{(q-1)})\right)$');
node(page,240,90,162,'Slack variable', ...
    '$\widehat{P}_{q-1}^{q}\widehat{\xi}^{(q-1)}$');
node(page,240,135,162,'Lagrange multiplier', ...
    '$\widehat{P}_{q-1}^{q}\widehat{\upsilon}^{(q-1)}$');
node(page,413,90,120,'Fine grid approximation', ...
    '$\left(\mathcal{I}^{(q,0)},\xi^{(q,0)},\upsilon^{(q,0)}\right)$');
node(page,413,165,120,'Fine grid solution', ...
    '$\left(\widehat{\mathcal{I}}^{(q)},\widehat{\xi}^{(q)},\widehat{\upsilon}^{(q)}\right)$');
text(page,67,55,'Inversion on $\mathcal{M}^{q-1}$');
text(page,240,12,'Triquadratic prolongation');
text(page,413,55,'Inversion on $\mathcal{M}^q$');
text(page,417,125,'Smoothing $\mathcal{R}_q$','HorizontalAlignment','left');

line(page,[127 143],[90 90]);
line(page,[143 143],[45 135]);
line(page,[337 337],[45 135]);
for y = [45 90 135]
    arrow(page,[143 y],[159 y]);
    line(page,[321 337],[y y]);
end
arrow(page,[337 90],[353 90]);
arrow(page,[413 109],[413 146]);
cmg_export(fig,outputDir,1);
end

function node(ax,x,y,w,label,formula)
rectangle(ax,'Position',[x-w/2 y-19 w 38],'LineWidth',0.7);
text(ax,x,y-9,label,'Interpreter','none');
text(ax,x,y+6,formula);
end

function arrow(ax,start,tip)
unit = (tip-start)/norm(tip-start);
base = tip-6*unit;
width = 2.4*[-unit(2) unit(1)];
head = [tip; base+width; base+unit; base-width];
line(ax,[start(1) base(1)+unit(1)],[start(2) base(2)+unit(2)]);
patch(ax,head(:,1),head(:,2),'k','EdgeColor','none');
end
