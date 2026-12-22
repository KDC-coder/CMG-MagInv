function data = stats_read(resultsDir, survey, file)
% Preserve column names such as cmg-model and reject failed runs.
data = readtable(fullfile(resultsDir,survey,file), ...
    'VariableNamingRule','preserve','TextType','string');
assert(~isempty(data),'Empty table in %s.',file);
if ismember('valid',data.Properties.VariableNames)
    assert(all(ismember(lower(string(data.valid)),["true","1"])), ...
        'Invalid numerical results in %s.',file);
end
end
