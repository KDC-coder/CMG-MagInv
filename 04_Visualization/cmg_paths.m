function [resultsDir,outputDir] = cmg_paths(resultsDir,outputDir)
% Locate reference data relative to this file, regardless of the current folder.
if nargin < 1 || isempty(resultsDir)
    resultsDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'03_Results');
end
if ~isfolder(resultsDir)
    error('CMG:Results','Missing results directory: %s',resultsDir);
end
if nargin < 2 || isempty(outputDir)
    outputDir = fullfile(resultsDir,'Plots');
end
if ~isfolder(outputDir)
    [ok,msg] = mkdir(outputDir);
    if ~ok, error('CMG:Output','%s',msg); end
end
end
