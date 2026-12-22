function Figure_11(varargin)
%FIGURE_11 Sakainokami models and their horizontal and vertical sections.
[resultsDir,outputDir] = cmg_paths(varargin{:});
models = load(fullfile(resultsDir,'Field','field.mat'));
fig = model_sections(models,[]);
cmg_export(fig,outputDir,11);
end
