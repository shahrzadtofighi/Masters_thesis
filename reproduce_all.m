function reproduce_all()
%REPRODUCE_ALL Reproduce the computational thesis figures and tables.
%
%   This function initializes the repository and runs each validated
%   figure or table entry point. Missing entry points are reported as
%   pending while the repository is being assembled.

startup();

reproductionTargets = {
    'figure_2_1'
    'figure_2_2'
    'figure_2_3'
    'figure_2_4'
    'figure_2_5'
    'figure_2_6'
    'figure_3_2'
    'figure_3_3'
    'figure_3_4'
    'figure_3_5'
    'figure_3_6'
    'figure_4_1'
    'figure_4_2'
    'table_4_1'
    'table_4_2'
};

completedCount = 0;
pendingCount = 0;

fprintf('\nStarting thesis reproduction workflow...\n\n');

for targetIndex = 1:numel(reproductionTargets)
    targetName = reproductionTargets{targetIndex};

    if exist(targetName, 'file') == 2
        fprintf('[RUN]     %s\n', targetName);
        feval(targetName);
        completedCount = completedCount + 1;
    else
        fprintf('[PENDING] %s\n', targetName);
        pendingCount = pendingCount + 1;
    end
end

fprintf('\nReproduction summary:\n');
fprintf('  Completed: %d\n', completedCount);
fprintf('  Pending:   %d\n', pendingCount);

if pendingCount == 0
    fprintf('All thesis outputs were reproduced successfully.\n');
else
    fprintf('Pending targets will be enabled as their code is validated.\n');
end

end