function fig = stats_history(history,field)
% Compare conventional inversion on M3 with each grid of the CMG run.
method = ["conventional","cmg-triquadric","cmg-triquadric","cmg-triquadric"];
levels = [3 1 2 3];
curves = cell(1,4);
for k = 1:4
    c = history(history.method==method(k) & history.level==levels(k),:);
    assert(~isempty(c) && isequal(c.admm,(1:height(c))') && ...
        all(diff(c.cumulative_cgnr)>=0),'Incomplete iteration history.');
    curves{k} = c;
end
metric = {'wrms','primal','dual','cumulative_cgnr'};
caption = {'(a)  Weighted root mean square error','(b)  Primal residual ratio', ...
    '(c)  Dual residual ratio','(d)  Cumulative CGNR iterations'};
labels = {'Conventional {\it M}^3','CMG {\it M}^1','CMG {\it M}^2','CMG {\it M}^3'};
color = {'#1171BE','#DD5400','#EDB120','#8516D1'};
style = {'--',':','-.','-'};
peak = max(history.cumulative_cgnr);
steps = max(history.admm);
xstep = max(20,5*ceil(steps/40));
if field
    xmax = max(140,steps);
    ymax = max(13000,ceil(peak*1.05));
    interval = max(2500,500*ceil(peak/2500));
    limits = [0.7 14; 0.62 450; 0.0001 0.025; 0 ymax];
    ticks = {[1 2 5 10],[1 3 10 30 100 300],[0.0001 0.0003 0.001 0.003 0.01],0:interval:ymax};
else
    xmax = max(164,steps);
    ymax = max(8800,ceil(peak*1.05));
    interval = max(2000,500*ceil(peak/2500));
    limits = [0.85 7; 0.62 450; 0.3 185; 0 ymax];
    ticks = {[1 2 3 5 7],[1 3 10 30 100 300],[0.5 1 3 10 30 100],0:interval:ymax};
end
fig = figure('Visible','off','Color','w','Units','points','Position',[60 60 598 358]);
for p = 1:4
    position = [42+299*mod(p-1,2) 211-176*(p>2) 246 126];
    ax = stats_axes(fig,position,caption{p});
    if p<4
        set(ax,'YScale','log','YMinorGrid','off','YMinorTick','off');
    end
    set(ax,'XLim',[0 xmax],'XTick',0:xstep:xmax,'YLim',limits(p,:), ...
        'YTick',ticks{p},'YTickLabel',compose('%g',ticks{p}));
    xlabel(ax,'ADMM iteration');
    % WRMS = 1 is a guide to the data fit. Both ADMM residual ratios must be at most one.
    % The CGNR target and the relative residual of the normal equations must both be <= 1e-4.
    reference = p<4 && limits(p,2)>1;
    if reference
        ref = yline(ax,1,'--','Color','#FF4C4C','LineWidth',0.9);
    end
    names = cell(1,4+reference);
    names(1:4) = labels;
    handles = gobjects(1,4+reference);
    for k = 1:4
        x = curves{k}.admm;
        y = curves{k}.(metric{p});
        assert(all(y>=limits(p,1) & y<=limits(p,2)),'History exceeds the reference axis limits.');
        handles(k) = plot(ax,x,y,style{k},'Color',color{k},'LineWidth',1.35);
        plot(ax,x(end),y(end),'o','Color',color{k},'MarkerSize',3.7,'MarkerFaceColor',color{k});
    end
    if reference
        handles(end) = ref;
        names{end} = 'Threshold = 1';
        if p==1, names{end} = 'Reference = 1'; end
    end
    location = 'northeast';
    if p==4, location = 'northwest'; end
    stats_legend(ax,handles,names,location,8.8);
end
end
