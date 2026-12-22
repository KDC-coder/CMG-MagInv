function Figure_07(varargin)
% Both runs use full CMG through M2 and the same initial magnetization on M3.
% Only the reset run recomputes the slack variable and zeros the multiplier on entry to M3.
[resultsDir,outputDir] = cmg_paths(varargin{:});
d = stats_read(resultsDir,'Synthetic','Figure7.csv');
methods = ["cmg-last-model","cmg-triquadric"];
curves = cell(1,2);
for k = 1:2
    c = d(d.method==methods(k) & d.level==3,:);
    assert(height(c)>10 && isequal(c.admm,(0:height(c)-1)') && ...
        all(diff(c.cumulative_cgnr)>=0),'Incomplete last transfer comparison.');
    curves{k} = c;
end
assert(abs(curves{1}.wrms(1)-curves{2}.wrms(1))<1e-12,'Initial misfits differ.');
fig = figure('Visible','off','Color','w','Units','points','Position',[60 60 468 182]);
positions = [26 31 121 128; 173 31 121 128; 327 31 131 128];
caption = {'(a)  Weighted misfit','(b)  Primal residual ratio','(c)  Cumulative CGNR steps'};
metric = {'wrms','primal','cumulative_cgnr'};
color = {'#DD5400','#8516D1'};
styles = {'--','-'};
steps = max(d.admm);
peak = max(d.cumulative_cgnr);
xmax = max(64,ceil(1.05*steps));
ymax = max(4800,ceil(1.12*peak));
xt = {0:2:10,[1 3 5 7 10],0:max(15,5*ceil(steps/20)):xmax};
yt = {0.94:0.02:1.02,0:20:100,0:max(1000,500*ceil(peak/2500)):ymax};
xlimits = [-0.25 10.25; 0.75 10.25; 0 xmax];
ylimits = [0.94 1.022; 0 100; 0 ymax];
location = {'southeast','northeast','northwest'};
for p = 1:3
    ax = stats_axes(fig,positions(p,:),'');
    text(ax,0,1.045,caption{p},'Units','normalized','FontWeight','bold', ...
        'FontSize',9.1,'VerticalAlignment','bottom');
    set(ax,'FontSize',8.1,'XLim',xlimits(p,:),'YLim',ylimits(p,:), ...
        'XTick',xt{p},'YTick',yt{p});
    xlabel(ax,'ADMM iteration','FontSize',8.6);
    if p==1
        ytickformat(ax,'%.2f');
        ref = yline(ax,1,'--','Color','#FF4C4C','LineWidth',0.85);
    end
    handles = gobjects(1,2);
    names = {'Reset','Full CMG'};
    for k = 1:2
        c = curves{k};
        keep = c.admm>=xlimits(p,1) & c.admm<=xlimits(p,2);
        x = c.admm(keep);
        y = c.(metric{p})(keep);
        handles(k) = plot(ax,x,y,styles{k},'Color',color{k},'LineWidth',1.15);
        if p<3
            plot(ax,x,y,'.','MarkerSize',5,'Color',color{k});
        else
            plot(ax,x(end),y(end),'o','MarkerSize',3.2,'Color',color{k},'MarkerFaceColor',color{k});
            text(ax,x(end)-1,y(end)+0.03*ymax,num2str(y(end)), ...
                'HorizontalAlignment','right','VerticalAlignment','bottom', ...
                'FontWeight','bold','Color',color{k},'FontSize',8.3);
        end
    end
    if p==1
        handles(3) = ref;
        names{3} = 'Reference = 1';
    end
    stats_legend(ax,handles,names,location{p},7.6);
end
cmg_export(fig,outputDir,7);
end
