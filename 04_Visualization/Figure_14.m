function Figure_14(varargin)
%FIGURE_14 Magnetization profiles at a common easting on the finest grid.
[resultsDir,outputDir] = cmg_paths(varargin{:});
folder = fullfile(resultsDir,'Field');
data = load(fullfile(folder,'field.mat'),'fa3','fq3','f3x','f3y','f3z');
ref = readtable(fullfile(folder,'Figure14.csv'),'TextType','string');
methods = ["conventional" "cmg-triquadric"];
zones = ["south" "north"];
bounds = [4399000 4405000; 4406000 4411000];
headings = {'(a)   Southern zone','(b)   Northern zone'};
colours = [17 113 190;133 22 209]/255;
styles = {'--','-'};
markers = {'o','s'};
fills = {'w',colours(2,:)};
models = {data.fa3,data.fq3};

% Interpolate to 555 km easting before taking maxima. Both adjacent cells must be active.
east = 555000;
ix = find(data.f3x > east,1);
assert(~isempty(ix) && ix>1,'The grid must straddle 555 km easting.');
w = (east-data.f3x(ix-1))/(data.f3x(ix)-data.f3x(ix-1));
fig = model_page(434,282);
for k = 1:2
    ax = stats_axes(fig,[40+206*(k-1) 36 174 224],headings{k});
    set(ax,'YDir','reverse','XLim',[-0.05 3.05], ...
        'YLim',[-1.25 5.5],'XTick',0:3,'YTick',-1:5);
    xlabel(ax,'Magnetization (A/m)');
    if k==1, ylabel(ax,'Depth (km)'); end
    iy = data.f3y>=bounds(k,1) & data.f3y<=bounds(k,2);
    handles = gobjects(2,1);
    for j = 1:2
        M = models{j};
        section = (1-w)*squeeze(M(:,ix-1,iy)) + w*squeeze(M(:,ix,iy));
        maxima = max(section,[],2,'omitnan');
        keep = isfinite(maxima);
        z = data.f3z(keep)/1000;
        v = maxima(keep);
        % Use the deepest cell centre where magnetization reaches at least half the peak in this zone.
        half = find(v>=max(v)/2,1,'last');
        rows = ref(ref.zone==zones(k) & ref.method==methods(j),:);
        assert(height(rows)==numel(v) && all(rows.easting_m==east) && ...
            all(abs(rows.depth_km-z(:))<1e-10) && all(abs(rows.max_Am-v)<1e-10) && ...
            all(abs(rows.peak_Am-max(v))<1e-10) && ...
            all(abs(rows.half_depth_km-z(half))<1e-10), ...
            'The profile computed from field.mat differs from Figure14.csv.');
        line(ax,[v(half) ax.XLim(2)],z(half)*[1 1],'LineStyle',':', ...
            'Color',colours(j,:),'LineWidth',0.8);
        handles(j) = plot(ax,v,z,styles{j},'Color',colours(j,:),'LineWidth',1.4, ...
            'Marker',markers{j},'MarkerIndices',half,'MarkerFaceColor',fills{j}, ...
            'MarkerSize',5);
    end
    stats_legend(ax,handles,{'Conventional','CMG'},'southeast',9.2);
end
cmg_export(fig,outputDir,14);
end
