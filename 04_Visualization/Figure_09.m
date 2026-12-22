function Figure_09(varargin)
%FIGURE_09 Observed and preprocessed anomalies at Sakainokami.
% The nine blocks are withheld only during screening. Both inversions use all 1,431 stations.
[resultsDir,outputDir] = cmg_paths(varargin{:});
data = readmatrix(fullfile(resultsDir,'Field','Figure9.csv'),'NumHeaderLines',1);
x = data(1:53:end,1)/1000;
y = data(1:53,2)/1000;
[X,Y] = meshgrid(x,y);
assert(isequal(size(data),[1431 5]) && all(isfinite(data),'all') && ...
    max(abs([X(:) Y(:)]-data(:,1:2)/1000),[],'all')<1e-9 && ...
    max(abs(diff(x)-0.5))<1e-9 && max(abs(diff(y)-0.5))<1e-9, ...
    'Expected 27 by 53 stations at 500 m spacing.');
[fig,page] = model_page(342,340);
headings = {'(a)  Observed data','(b)  Preprocessed anomalies'};

% The 435 by 869 grid is for display only. Blocks use the station grid.
u = linspace(x(1),x(end),435);
v = linspace(y(1),y(end),869);
for k = 1:2
    left = 51+166*(k-1);
    text(page,left+55,14,headings{k},'FontSize',9.4,'FontWeight','bold', ...
        'HorizontalAlignment','center');
    raw = reshape(data(:,2+k),53,27);
    C = interp2(x,y,raw,u,v.','linear');
    ax = model_map(fig,[left 28 110 220],u,v,C,[-150 350], ...
        550:5:560,4395:5:4415,'Easting (km)','Northing (km)',false,8.7);
    xlim(ax,x([1 end]));
    ylim(ax,y([1 end]));
    if k==2
        ax.YTickLabel = [];
        ylabel(ax,'');
    end
end
blocks = reshape(data(:,5),53,27);
assert(isequal(unique(blocks),(0:9).'),'Expected all nine validation blocks.');
for b = 1:9
    [iy,ix] = find(blocks==b);
    assert(numel(ix)==16 && rangeWidth(ix)==4 && rangeWidth(iy)==4, ...
        'Validation block %d does not contain a 4 by 4 station grid.',b);
    rectangle(ax,'Position',[x(min(ix))-0.25 y(min(iy))-0.25 2 2], ...
        'LineStyle','--','LineWidth',0.65,'EdgeColor','k');
end
model_bar(fig,[51 297 276 7],parula(256),[-150 -100 0 100 200 300 350], ...
    'Total field anomaly (nT)',8.5);
cmg_export(fig,outputDir,9);
end

function width = rangeWidth(idx)
width = max(idx)-min(idx)+1;
end
