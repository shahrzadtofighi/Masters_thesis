function repoRoot = startup()
%STARTUP Configure MATLAB paths for the thesis repository.
%
%   repoRoot = STARTUP() adds the source-code and reproduction-script
%   folders to the MATLAB path. It also creates the directory used for
%   newly generated results.

repoRoot = fileparts(mfilename('fullpath'));

foldersToAdd = {
    fullfile(repoRoot, 'src')
    fullfile(repoRoot, 'scripts')
};

for folderIndex = 1:numel(foldersToAdd)
    if isfolder(foldersToAdd{folderIndex})
        addpath(genpath(foldersToAdd{folderIndex}));
    end
end

generatedResultsDir = fullfile(repoRoot, 'results', 'generated');

if ~isfolder(generatedResultsDir)
    mkdir(generatedResultsDir);
end

fprintf('Masters_thesis repository initialized.\n');
fprintf('Repository root: %s\n', repoRoot);

end