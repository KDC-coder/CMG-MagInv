function Figure_05(varargin)
% Iteration histories for the four synthetic cubes.
[resultsDir,outputDir] = cmg_paths(varargin{:});
history = stats_read(resultsDir,'Synthetic','Figure5.csv');
fig = stats_history(history,false);
cmg_export(fig,outputDir,5);
end
