function repoRoot = startup(modelName)
%STARTUP Initialize the thesis repository for one selected model.
%
% Examples:
%   startup("protegrin")
%   startup("magainin_ll37")
%   startup("cytoplasmic")
%
% Calling STARTUP without a model only creates the results directory.

if nargin < 1
    modelName = "";
end

modelName = lower(string(modelName));
repoRoot = fileparts(mfilename('fullpath'));

% All model-specific folders managed by this function
managedFolders = {
    fullfile(repoRoot, 'src', 'outer_membrane', 'protegrin')
    fullfile(repoRoot, 'src', 'outer_membrane', 'magainin_ll37')
    fullfile(repoRoot, 'src', 'cytoplasmic_membrane')
    fullfile(repoRoot, 'scripts', 'chapter2', 'protegrin')
    fullfile(repoRoot, 'scripts', 'chapter2', 'magainin_ll37')
    fullfile(repoRoot, 'scripts', 'chapter3')
    fullfile(repoRoot, 'scripts', 'chapter4')
};

% Remove previously selected model folders
for folderIndex = 1:numel(managedFolders)
    folderName = managedFolders{folderIndex};

    if any(strcmp(strsplit(path, pathsep), folderName))
        rmpath(folderName);
    end
end

% Add only the folders required for the selected model
switch modelName
    case "protegrin"
        foldersToAdd = {
            fullfile(repoRoot, 'src', 'outer_membrane', 'protegrin')
            fullfile(repoRoot, 'scripts', 'chapter2', 'protegrin')
        };

    case "magainin_ll37"
        foldersToAdd = {
            fullfile(repoRoot, 'src', 'outer_membrane', 'magainin_ll37')
            fullfile(repoRoot, 'scripts', 'chapter2', 'magainin_ll37')
            fullfile(repoRoot, 'scripts', 'chapter4')
        };

    case "cytoplasmic"
        foldersToAdd = {
            fullfile(repoRoot, 'src', 'cytoplasmic_membrane')
            fullfile(repoRoot, 'scripts', 'chapter3')
            fullfile(repoRoot, 'scripts', 'chapter4')
        };

    case ""
        foldersToAdd = {};

    otherwise
        error(['Unknown model "%s". Select "protegrin", ' ...
            '"magainin_ll37", or "cytoplasmic".'], modelName);
end

for folderIndex = 1:numel(foldersToAdd)
    if isfolder(foldersToAdd{folderIndex})
        addpath(foldersToAdd{folderIndex});
    end
end

generatedResultsDir = fullfile(repoRoot, 'results', 'generated');

if ~isfolder(generatedResultsDir)
    mkdir(generatedResultsDir);
end

fprintf('Masters_thesis repository initialized.\n');
fprintf('Repository root: %s\n', repoRoot);

if modelName == ""
    fprintf(['No model selected. Use startup("protegrin"), ' ...
        'startup("magainin_ll37"), or startup("cytoplasmic").\n']);
else
    fprintf('Active model: %s\n', modelName);
end

end