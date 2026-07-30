function reproduce_all()
%REPRODUCE_ALL Reproduce all computational thesis results.
%
%   The automated reproduction workflow is currently under development.
%   Individual calculations must be run using the model-specific startup
%   configuration and the corresponding scripts.

repoRoot = startup();

fprintf('\nMasters_thesis reproduction workflow\n');
fprintf('Repository root: %s\n\n', repoRoot);

fprintf('Automated reproduction is not yet enabled.\n');
fprintf('The MATLAB calculations are currently being validated.\n\n');

fprintf('To initialize a model, use one of the following commands:\n\n');
fprintf('  startup("protegrin")\n');
fprintf('  startup("magainin_ll37")\n');
fprintf('  startup("cytoplasmic")\n\n');

fprintf(['After selecting the model, run the corresponding script from ' ...
    'the appropriate chapter folder.\n']);

fprintf(['See docs/figure-map.md and docs/reproducibility.md for the ' ...
    'current file mapping and instructions.\n']);

end