function fig = stats_screening(trials,field)
% Plot all tested parameter pairs at their actual positions on the first grid.
rho = unique(trials.rho_V1);
lambda = unique(trials.lambda_V1);
assert(numel(rho)==3 && numel(lambda)==1+field,'Unexpected screening grid.');
assert(all(abs(trials.lambda.*trials.V1_m3-trials.lambda_V1)<1e-10) && ...
       all(abs(trials.rho.*trials.V1_m3-trials.rho_V1)<1e-10),'Inconsistent cell volume.');
metric = {'wrms_inversion','score','wrms_withheld'};
if field
    titles = {'(a)  Inversion data  \Delta_{WRMS}','(b)  Imbalance score', ...
              '(c)  Withheld data  \Delta_{WRMS}'};
    boxes = [30 34 161 129; 228 34 159 129; 427 34 161 129];
    limits = [0.92 1.19; 3.71 4.50; 5.27 8.1];
    ticks = {0.95:0.05:1.15,3.8:0.1:4.3,5.5:0.5:8};
    yfmt = {'%.2f','%.1f','%.1f'};
    padding = 0.2;
    % Separate the numeric labels where the two trial curves nearly coincide.
    dy = {[12 -12 -13; 11 11 11],[-19 -17 15; 12 14 -12],[-15 -13 -11; 11 17 11]};
else
    titles = {'(a)  Weighted root mean square error','(b)  Imbalance score'};
    boxes = [45 34 247 129; 342 34 246 129];
    limits = [0.99882 1.0005; 0.19 0.347];
    ticks = {0.999:0.0002:1.0004,0.2:0.02:0.32};
    yfmt = {'%.4f','%.2f'};
    padding = 0.16;
    dy = {[13 -11 12],[14 13 12]};
end
fig = figure('Visible','off','Color','w','Units','points','Position',[60 60 598 186]);
style = {'-o','--s'};
color = {'#1171BE','#DD5400'};
fill = {'#1171BE','w'};
xlimData = rho([1 end])' + [-1 1]*padding*(rho(end)-rho(1));
for p = 1:numel(titles)
    ax = stats_axes(fig,boxes(p,:),titles{p});
    set(ax,'XLim',xlimData,'XTick',rho,'XTickLabel',compose('%g',rho), ...
        'YLim',limits(p,:),'YTick',ticks{p},'YTickLabel',compose(yfmt{p},ticks{p}));
    xlabel(ax,'\rho{\it V}_1','FontSize',12);
    if p==1
        ref = yline(ax,1,'--','Color','#FF4C4C','LineWidth',0.9);
    end
    handles = gobjects(1,numel(lambda)+(p==1));
    labels = cell(size(handles));
    for k = 1:numel(lambda)
        s = sortrows(trials(trials.lambda_V1==lambda(k),:),'rho_V1');
        assert(isequal(s.rho_V1,rho),'Missing or repeated trial.');
        values = s.(metric{p});
        face = fill{k};
        if p==2 && k==2, face = 'none'; end
        handles(k) = plot(ax,rho,values,style{k},'Color',color{k}, ...
            'MarkerSize',5,'MarkerFaceColor',face,'LineWidth',1.45);
        labels{k} = ['\lambda{\it V}_1 = ' num2str(lambda(k),'%g')];
        dx = zeros(3,1);
        if field && p==2
            shifts = [-5 -10 5; 5 11 0];
            dx = shifts(k,:)';
        end
        % Offsets in points keep text placement independent of the axis scale.
        text(ax,rho+dx*diff(xlimData)/boxes(p,3), ...
            values+dy{p}(k,:)'*diff(limits(p,:))/boxes(p,4), ...
            compose(['%.' num2str(5-(p==2)) 'f'],values),'FontSize',9, ...
            'HorizontalAlignment','center','BackgroundColor','w','Margin',0.4);
    end
    if p==1
        handles(end) = ref;
        labels{end} = 'Reference = 1';
    end
    location = 'northeast';
    if ~field && p==2, location = 'northwest'; end
    stats_legend(ax,handles,labels,location,8.6);
end
end
