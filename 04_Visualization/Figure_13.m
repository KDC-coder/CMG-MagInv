function Figure_13(varargin)
% Field observations, predicted anomalies, residuals and regional WRMS.
[resultsDir,outputDir] = cmg_paths(varargin{:});
d = stats_read(resultsDir,'Field','Figure13.csv');
scores = stats_read(resultsDir,'Field','Figure13f.csv');
a = d(d.method=="conventional",:);
c = d(d.method=="cmg-triquadric",:);
assert(isequal(a.x_m,c.x_m) && isequal(a.y_m,c.y_m) && ...
    isequal(a.observed_nT,c.observed_nT),'Inconsistent field observations.');
assert(all(abs(d.observed_nT-d.predicted_nT-d.residual_nT)<1e-10) && ...
    all(d.effective_sigma_nT>0),'Check field residuals or observation errors.');
east = unique(a.x_m);
north = unique(a.y_m);
[Y,X] = ndgrid(north,east);
assert(isequal(size(X),[53 27]) && isequal(X(:),a.x_m) && isequal(Y(:),a.y_m), ...
    'Check the station order in Figure13.csv.');
values = [a.observed_nT a.predicted_nT c.predicted_nT a.residual_nT c.residual_nT];
names = {'Observed','Conventional','CMG','Conventional residual','CMG residual'};
[fig,page] = model_page(596,520);
scale = [-150 350; -25 25];
for p = 1:5
    x = 114+195*mod(p-1,3);
    y = 20+230*(p>3);
    label = sprintf('(%c)   %s','a'+p-1,names{p});
    text(page,x,y-11,label,'HorizontalAlignment','center','FontWeight','bold','FontSize',11);
    grid = reshape(values(:,p),53,27);
    model_map(fig,[x-45.9 y 91.8 180.2],east/1000,north/1000,grid,scale(1+(p>3),:), ...
        [548 552 556 560],[4390 4395 4400 4405 4410 4416], ...
        'Easting (km)','Northing (km)',false,9.3);
end
% The margin contains stations strictly less than 2 km from a survey edge.
distance = min([a.x_m-east(1) east(end)-a.x_m a.y_m-north(1) north(end)-a.y_m],[],2);
regions = [distance>=2000 distance<2000 true(height(a),1)];
area = ["interior","margin","all"];
method = ["conventional","cmg-triquadric"];
wrms = zeros(3,2);
for k = 1:2
    survey = d(d.method==method(k),:);
    weighted = survey.residual_nT./survey.effective_sigma_nT;
    for j = 1:3
        mask = regions(:,j);
        wrms(j,k) = sqrt(mean(weighted(mask).^2));
        ref = scores(scores.method==method(k) & scores.area==area(j),:);
        assert(height(ref)==1 && ref.stations==nnz(mask) && ...
            abs(wrms(j,k)-ref.wrms)<1e-10,'Regional WRMS differs from Figure13f.csv.');
    end
end
text(page,506,239,'(f)   Weighted misfit by location','HorizontalAlignment','center', ...
    'FontWeight','bold','FontSize',10.8);
ax = stats_axes(fig,[438 90 137 162],'');
% Keep each four-decimal value centred above its bar with room on both sides.
colors = {'#1171BE','#8516D1'};
b = gobjects(1,2);
for k = 1:2
    centres = [1 2] + 0.44*(k-1.5);
    b(k) = bar(ax,centres,wrms(1:2,k),0.32,'FaceColor',colors{k},'EdgeColor','none');
end
set(ax,'XLim',[0.5 2.5],'XTick',[1 2],'XTickLabel',{'Interior','Margin'}, ...
    'YLim',[0 1.1],'YTick',0:0.2:1,'Box','off','YGrid','on', ...
    'GridColor','#DEDEDE','GridAlpha',1,'FontSize',9.3);
ylabel(ax,'\Delta_{WRMS}','FontSize',11);
legend(ax,b,{'Conventional','CMG'},'Orientation','horizontal','Location','northoutside', ...
    'Box','off','FontSize',9,'IconColumnWidth',12);
ax.Position = [438 90 137 162];
for k = 1:2
    text(ax,b(k).XEndPoints,b(k).YEndPoints+0.01,compose('%.4f',wrms(1:2,k)), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8.5);
end
model_bar(fig,[40 478 233 8],parula(256),[-150 -50 0 100 200 300 350], ...
    'Total field anomaly (nT)',9.5);
model_bar(fig,[335 478 233 8],parula(256),[-25 -15 -7 0 7 15 25],'Residual (nT)',9.5);
cmg_export(fig,outputDir,13);
end
