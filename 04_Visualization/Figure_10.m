function Figure_10(varargin)
% Parameter screening for the Sakainokami survey.
[resultsDir,outputDir] = cmg_paths(varargin{:});
trials = stats_read(resultsDir,'Field','Figure10.csv');
fig = stats_screening(trials,true);
cmg_export(fig,outputDir,10);
end
