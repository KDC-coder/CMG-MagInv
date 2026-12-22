function Figure_06(varargin)
% Synthetic observations, forward predictions, noise and prediction errors.
[resultsDir,outputDir] = cmg_paths(varargin{:});
data = stats_read(resultsDir,'Synthetic','Figure6.csv');
a = data(data.method=="conventional",:);
c = data(data.method=="cmg-triquadric",:);
coords = (-500:25:500)';
[east,north] = ndgrid(coords,coords);
assert(isequal(a.x_m,c.x_m,north(:)) && isequal(a.y_m,c.y_m,east(:)) && ...
    isequal(a.observed_nT,c.observed_nT),'Check the synthetic station order.');
assert(all(abs(data.observed_nT-data.exact_nT-data.noise_nT)<1e-10) && ...
    all(abs(data.exact_nT-data.predicted_nT-data.prediction_error_nT)<1e-10), ...
    'Check the noise and prediction errors in Figure6.csv.');
values = [a.observed_nT a.predicted_nT c.predicted_nT ...
          a.noise_nT a.prediction_error_nT c.prediction_error_nT];
names = {'Observed','Conventional','CMG','Added noise', ...
    'Conventional prediction error','CMG prediction error'};
ranges = [90 90 90 1.9 0.7 0.7];
ticks = -500:250:500;
[fig,page] = model_page(596,480);
for p = 1:6
    x = 114+195*mod(p-1,3);
    y = 21+231*(p>3);
    label = sprintf('(%c)   %s','a'+p-1,names{p});
    text(page,x,y-11,label,'HorizontalAlignment','center','FontWeight','bold','FontSize',10.8);
    % North is x on the synthetic grid. The east coordinate varies fastest.
    grid = reshape(values(:,p),41,41)';
    ylab = '';
    if mod(p-1,3)==0, ylab = 'x (m)'; end
    model_map(fig,[x-77 y 154 154],coords,coords,grid,[-1 1]*ranges(p), ...
        ticks,ticks,'y (m)',ylab,false,9.2);
end
text(page,232,214,'Total field anomaly (nT)','HorizontalAlignment','right','FontSize',10);
model_bar(fig,[245 210 248 8],parula(256),-90:30:90,'',9.4);
model_bar(fig,[37 440 154 8],parula(256),[-1.9 -1 0 1 1.9],'Added noise (nT)',9.4);
model_bar(fig,[232 440 349 8],parula(256),[-0.7 -0.5 -0.25 0 0.25 0.5 0.7], ...
    'Prediction error (nT)',9.4);
cmg_export(fig,outputDir,6);
end
