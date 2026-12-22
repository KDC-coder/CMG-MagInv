function Figure_03(varargin)
% Parameter screening for the four synthetic cubes.
[resultsDir,outputDir] = cmg_paths(varargin{:});
trials = stats_read(resultsDir,'Synthetic','Figure3.csv');
fig = stats_screening(trials,false);
cmg_export(fig,outputDir,3);
end
