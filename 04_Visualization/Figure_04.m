function Figure_04(varargin)
%FIGURE_04 Recovered magnetization and sections through the synthetic cubes.
[resultsDir,outputDir] = cmg_paths(varargin{:});
folder = fullfile(resultsDir,'Synthetic');
models = load(fullfile(folder,'synthetic.mat'));
bodies = readmatrix(fullfile(folder,'Figure2-bodies.txt'));
fig = model_sections(models,bodies);
cmg_export(fig,outputDir,4);
end
