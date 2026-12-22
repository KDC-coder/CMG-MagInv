function plot_all(varargin)
% Redraw the fourteen paper figures. Optional arguments: results and output folders.
[resultsDir,outputDir] = cmg_paths(varargin{:});
for number = 1:14
    feval(sprintf('Figure_%02d',number),resultsDir,outputDir);
end
end
