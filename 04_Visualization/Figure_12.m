function Figure_12(varargin)
% Iteration histories for the Sakainokami survey.
[resultsDir,outputDir] = cmg_paths(varargin{:});
history = stats_read(resultsDir,'Field','Figure12.csv');
fig = stats_history(history,true);
cmg_export(fig,outputDir,12);
end
