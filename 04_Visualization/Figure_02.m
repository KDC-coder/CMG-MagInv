function Figure_02(varargin)
%FIGURE_02 Four cubes, their projection and the synthetic magnetic anomalies.
[resultsDir,outputDir] = cmg_paths(varargin{:});
folder = fullfile(resultsDir,'Synthetic');
data = readmatrix(fullfile(folder,'Figure2.csv'),'NumHeaderLines',1);
bodies = readmatrix(fullfile(folder,'Figure2-bodies.txt'));
t = -500:25:500;
[east,north] = ndgrid(t,t);
assert(isequal(data(:,1:2),[north(:) east(:)]) && all(isfinite(data),'all'), ...
    'Expected 41 by 41 synthetic stations in north, east order.');
assert(isequal(size(bodies),[4 7]) && all(abs(bodies(:,7))==1), ...
    'Expected four cubes with magnetization of +1 or -1 A/m.');

[fig,page] = model_page(448,404);
headings = {'(a)  Synthetic model','(b)  Horizontal projection of the synthetic model', ...
    '(c)  Exact anomaly','(d)  Noisy anomaly'};
for k = 1:4
    text(page,118+218*mod(k-1,2),10+184*(k>2),headings{k}, ...
        'HorizontalAlignment','center','FontSize',8.1,'FontWeight','bold');
end
palette = jet(256);
cubes(page,bodies,palette);

% The plan view shows all cell boundaries on the coarsest grid.
ax = axes(fig,'Units','points','Position',[273.5 258 125 125], ...
    'XLim',[-510 510],'YLim',[-510 510],'XTick',[-500 0 500], ...
    'YTick',[-500 0 500],'FontSize',7.6,'Layer','top','NextPlot','add');
g = -510:30:510;
xx = [g;g];
yy = repmat([-510;510],1,numel(g));
line(ax,[xx yy],[yy xx],'Color',[201 206 209]/255,'LineWidth',0.3);
for k = 1:4
    b = bodies(k,:);
    rectangle(ax,'Position',[b(3) b(1) b(4)-b(3) b(2)-b(1)], ...
        'FaceColor',palette(1+255*(b(7)>0),:),'LineWidth',0.5);
end
xlabel(ax,'y (m)');
ylabel(ax,'x (m)');

% Station rows have east varying fastest, with north increasing upward.
for k = 1:2
    C = reshape(data(:,k+3),41,41).';
    model_map(fig,[55.5+218*(k-1) 205 125 125],t,t,C,[-90 90], ...
        [-500 0 500],[-500 0 500],'y (m)','x (m)',false,7.6);
end
model_bar(fig,[141 370 166 6],parula(256),-90:45:90,'Total field anomaly (nT)',7.8);
cmg_export(fig,outputDir,2);
end

function cubes(page,bodies,palette)
% Oblique projection of east, north and depth onto the page.
P = [0.188 0.047; 0.088 -0.067; 0 0.18];
origin = [115 64];
top = [-300 -300; 300 -300; 300 300; -300 300; -300 -300]*P(1:2,:)+origin;
line(page,top(:,1),top(:,2),'Color',[0.45 0.45 0.45]);
line(page,top(1,1)*[1 1],top(1,2)+[0 300]*P(3,2),'Color',[0.45 0.45 0.45]);
for z = 0:150:300
    y = top(1,2)+z*P(3,2);
    line(page,top(1,1)+[-3 0],[y y],'Color','k');
    text(page,top(1,1)-5,y,num2str(z),'HorizontalAlignment','right','FontSize',7.5);
end
text(page,7,98,'z (m)','Rotation',90,'HorizontalAlignment','center','FontSize',8);
% List the near faces last so that they cover the rear faces.
bodies = sortrows(bodies,[3 -1]);
faces = [1 2 6 5; 2 3 7 6; 1 2 3 4];
for k = 1:4
    b = bodies(k,:);
    q = [b([3 4 4 3]).' b([1 1 2 2]).'];
    v = [[q;q] repelem(b(5:6).',4)]*P+origin;
    shade = [0.94;0.85;1]*palette(1+255*(b(7)>0),:);
    patch(page,'Vertices',v,'Faces',faces,'FaceVertexCData',shade, ...
        'FaceColor','flat','EdgeColor','k','LineWidth',0.35);
end
for k = 1:2
    x = 48+70*(k-1);
    rectangle(page,'Position',[x 165 9 6],'FaceColor',palette(1+255*(k-1),:), ...
        'EdgeColor','none');
    text(page,x+13,168,sprintf('%+d A/m',2*k-3),'FontSize',8);
end
model_compass(page,[136 145],[26.2 6.55;21.48 -16.36],'yx');
end
