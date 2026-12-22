function Figure_08(varargin)
% Finest grid model error and intersection over union (IoU).
[resultsDir,outputDir] = cmg_paths(varargin{:});
err = stats_read(resultsDir,'Synthetic','Figure8a.csv');
overlap = stats_read(resultsDir,'Synthetic','Figure8bc.csv');
methods = ["conventional","cmg-model","cmg-triquadric"];
assert(isequal(err.method,methods'),'Check method order in Figure8a.csv.');
x = overlap.threshold_Am;
scores = overlap{:,methods};
diffs = [overlap.C_minus_A_pp overlap.C_minus_B_pp];
assert(isequal(x,(1:20)'/20) && all(abs(scores(:,3)-scores(:,1:2)-diffs)<1e-10,'all'), ...
    'Check thresholds or IoU differences in Figure8bc.csv.');
fig = figure('Visible','off','Color','w','Units','points','Position',[60 60 470 300]);
ax = stats_axes(fig,[98 210 362 69],'');
set(ax,'XGrid','on','YGrid','off','YLim',[0.5 3.5],'YTick',[], ...
    'XLim',[0 114],'XTick',0:20:100);
text(ax,-0.25,1.07,'(a)  Relative model error on the finest grid (%)', ...
    'Units','normalized','FontWeight','bold','FontSize',10.6,'VerticalAlignment','bottom');
color = {'#1171BE','#DD5400','#8516D1'};
names = {'Conventional','Model transfer','CMG'};
letters = 'ABC';
for k = 1:3
    text(ax,-28.5,4-k,letters(k),'FontSize',9.8,'FontWeight','bold');
    text(ax,-24,4-k,names{k},'FontSize',9.6);
    values = [err.initial_error_pct(k) err.final_error_pct(k)];
    for i = 1:2
        y = 4-k+0.2*(3-2*i);
        face = 'w';
        if i==2, face = color{k}; end
        rectangle(ax,'Position',[0 y-0.1 values(i) 0.2],'FaceColor',face, ...
            'EdgeColor',color{k},'LineWidth',0.75);
        text(ax,values(i)+1.25,y,sprintf('%.2f',values(i)),'FontSize',8.8);
    end
end
initial = patch(ax,NaN,NaN,'w','EdgeColor','#171717');
final = patch(ax,NaN,NaN,'k','EdgeColor','#171717');
stats_legend(ax,[initial final],{'Initial','Final'},'southeast',8.3);
values = {scores,diffs};
titles = {'(b)  Spatial overlap','(c)  Differences in spatial overlap'};
units = {'IoU (%)','IoU difference (percentage points)'};
limits = [-2 90; -8 40];
ticks = {0:15:90,-5:5:40};
styles = {'--s',':o','-o'};
fill = {color{1},'w',color{3}};
markerSize = [3.1 4.9 1.9];
labels = {{'A','B','C'},{'C - A','C - B'}};
location = {'southwest','northwest'};
for p = 1:2
    ax = stats_axes(fig,[38+235*(p-1) 33 188 136],titles{p});
    set(ax,'XLim',[0 1.04],'YLim',limits(p,:),'YTick',ticks{p}, ...
        'XTick',0:0.2:1,'FontSize',9.1);
    xtickformat(ax,'%.1f');
    xlabel(ax,'Magnetization threshold (A/m)','FontSize',9.6);
    ylabel(ax,units{p},'FontSize',9.1);
    yline(ax,0,'Color','#777777','LineWidth',0.7);
    h = gobjects(1,size(values{p},2));
    for k = 1:numel(h)
        h(k) = plot(ax,x,values{p}(:,k),styles{k},'Color',color{k}, ...
            'LineWidth',1.15,'MarkerSize',markerSize(k),'MarkerFaceColor',fill{k});
    end
    stats_legend(ax,h,labels{p},location{p},8.5);
end
cmg_export(fig,outputDir,8);
end
