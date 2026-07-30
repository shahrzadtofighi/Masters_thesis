%% Generate_Mg_Sweep_Na100mM.m
% Generates equilibrium interfacial-coverage data for:
%   (a) Magainin-II
%   (b) LL-37
%
% Fixed condition:
%   [Na+] = 100 mM
%
% Swept condition:
%   [Mg2+] = 0, 0.5, 1, and 5 mM
%
% Models:
%   1. No-brush model: Ftotal1
%   2. Brush model:    Ftotal2
%
% Output:
%   Mg_Sweep_Na100mM.xlsx
%
% No figure is produced by this script. A separate plotting script should
% read the saved Excel workbook.

clear;
clc;

%% =========================================================
%  GLOBAL SETTINGS
%% =========================================================

output_file = 'Mg_Sweep_Na100mM.xlsx';

na_fixed_mM = 100;
mg_values_mM = [0, 0.5, 1, 5];

% Numerical replacement for exactly zero Mg2+.
% This avoids log(0) or undefined chemical potentials.
mg_floor_mM = 1e-12;

target_Mag  = 0.10;
target_LL37 = 0.05;

amp_log_uM    = logspace(log10(1e-3), log10(5), 25);
amp_linear_uM = 5:0.5:20;
amp_uM = unique([amp_log_uM, amp_linear_uM], 'sorted');

options = optimoptions( ...
    'fmincon', ...
    'Display', 'off', ...
    'Algorithm', 'interior-point', ...
    'MaxFunctionEvaluations', 2e4, ...
    'MaxIterations', 2e3, ...
    'OptimalityTolerance', 1e-9, ...
    'StepTolerance', 1e-10, ...
    'ConstraintTolerance', 1e-9);

%% =========================================================
%  REMOVE PREVIOUS OUTPUT FILE
%% =========================================================

if isfile(output_file)
    delete(output_file);
end

%% =========================================================
%  MAGAININ-II
%% =========================================================

config_Mag = get_config_Magainin();

% Fixed bulk Na+ concentration.
% convMg converts mM to molecules/nm^3 and can also be used for Na+.
% Fixed bulk Na+ concentration
config_Mag.n1mol = na_fixed_mM / 1000;     % mM -> M
config_Mag.n1    = na_fixed_mM * config_Mag.convMg;

amp_internal_Mag = amp_uM * config_Mag.conv;

fprintf('Generating Magainin-II data...\n');

[Mag_NoBrush, Mag_Brush] = run_peptide_sweep( ...
    config_Mag, ...
    'Magainin-II', ...
    amp_uM, ...
    amp_internal_Mag, ...
    na_fixed_mM, ...
    mg_values_mM, ...
    mg_floor_mM, ...
    target_Mag, ...
    options);

%% =========================================================
%  LL-37
%% =========================================================

config_LL37 = get_config_LL37();

% Fixed bulk Na+ concentration
config_LL37.n1mol = na_fixed_mM / 1000;    % mM -> M
config_LL37.n1    = na_fixed_mM * config_LL37.convMg;

amp_internal_LL37 = amp_uM * config_LL37.conv;

fprintf('Generating LL-37 data...\n');

[LL37_NoBrush, LL37_Brush] = run_peptide_sweep( ...
    config_LL37, ...
    'LL-37', ...
    amp_uM, ...
    amp_internal_LL37, ...
    na_fixed_mM, ...
    mg_values_mM, ...
    mg_floor_mM, ...
    target_LL37, ...
    options);

%% =========================================================
%  PARAMETER SHEET
%% =========================================================

Parameter = {
    'Output file'
    'Fixed Na concentration'
    'Mg concentrations'
    'Numerical Mg floor'
    'AMP minimum'
    'AMP maximum'
    'Number of AMP concentrations'
    'Magainin-II threshold'
    'LL-37 threshold'
    'Magainin-II charge Q'
    'Magainin-II Omega'
    'Magainin-II H'
    'Magainin-II EpepB'
    'LL-37 charge Q'
    'LL-37 Omega'
    'LL-37 H'
    'LL-37 EpepB'
    'Optimization algorithm'
    'Maximum function evaluations'
    'Maximum iterations'
    'Optimality tolerance'
    'Step tolerance'
    'Constraint tolerance'
    };

Value = {
    output_file
    na_fixed_mM
    mat2str(mg_values_mM)
    mg_floor_mM
    min(amp_uM)
    max(amp_uM)
    numel(amp_uM)
    target_Mag
    target_LL37
    config_Mag.Q
    config_Mag.Omega
    config_Mag.H
    config_Mag.EpepB
    config_LL37.Q
    config_LL37.Omega
    config_LL37.H
    config_LL37.EpepB
    'interior-point'
    2e4
    2e3
    1e-9
    1e-10
    1e-9
    };

Unit = {
    ''
    'mM'
    'mM'
    'mM'
    'microM'
    'microM'
    ''
    ''
    ''
    ''
    ''
    ''
    'kBT'
    ''
    ''
    ''
    'kBT'
    ''
    ''
    ''
    ''
    ''
    ''
    };

Parameters = table(Parameter, Value, Unit);

%% =========================================================
%  WRITE RESULTS TO EXCEL
%% =========================================================

fprintf('Writing results to %s...\n', output_file);

writetable(Parameters, output_file, ...
    'Sheet', 'Parameters');

writetable(Mag_Brush, output_file, ...
    'Sheet', 'Magainin_Brush');

writetable(Mag_NoBrush, output_file, ...
    'Sheet', 'Magainin_NoBrush');

writetable(LL37_Brush, output_file, ...
    'Sheet', 'LL37_Brush');

writetable(LL37_NoBrush, output_file, ...
    'Sheet', 'LL37_NoBrush');

%% =========================================================
%  SUMMARY
%% =========================================================

fprintf('\nData generation completed.\n');
fprintf('Fixed [Na+] = %.1f mM\n', na_fixed_mM);
fprintf('[Mg2+] values = %s mM\n', mat2str(mg_values_mM));
fprintf('AMP range = %.4g to %.1f microM\n', ...
    min(amp_uM), max(amp_uM));
fprintf('Workbook saved as:\n  %s\n\n', output_file);

fprintf('Non-converged optimization points:\n');
fprintf('  Magainin-II, brush:    %d\n', ...
    sum(Mag_Brush.ExitFlag <= 0));
fprintf('  Magainin-II, no brush: %d\n', ...
    sum(Mag_NoBrush.ExitFlag <= 0));
fprintf('  LL-37, brush:          %d\n', ...
    sum(LL37_Brush.ExitFlag <= 0));
fprintf('  LL-37, no brush:       %d\n', ...
    sum(LL37_NoBrush.ExitFlag <= 0));

%% =========================================================
%  LOCAL FUNCTION: COMPLETE SWEEP FOR ONE PEPTIDE
%% =========================================================

function [NoBrushTable, BrushTable] = run_peptide_sweep( ...
    config, peptide_name, amp_uM, amp_internal, ...
    na_fixed_mM, mg_values_mM, mg_floor_mM, ...
    target_coverage, options)

    n_amp = numel(amp_uM);
    n_mg  = numel(mg_values_mM);
    n_rows = n_amp * n_mg;

    %% Allocate no-brush output arrays

    nb_peptide      = strings(n_rows, 1);
    nb_amp          = zeros(n_rows, 1);
    nb_mg_label     = zeros(n_rows, 1);
    nb_mg_numerical = zeros(n_rows, 1);
    nb_na           = zeros(n_rows, 1);

    nb_x1           = zeros(n_rows, 1);
    nb_x2           = zeros(n_rows, 1);
    nb_xp           = zeros(n_rows, 1);
    nb_coverage     = zeros(n_rows, 1);

    nb_fval         = zeros(n_rows, 1);
    nb_exitflag     = zeros(n_rows, 1);
    nb_iterations   = zeros(n_rows, 1);
    nb_func_count   = zeros(n_rows, 1);

    nb_x1_lb        = false(n_rows, 1);
    nb_x1_ub        = false(n_rows, 1);
    nb_x2_lb        = false(n_rows, 1);
    nb_x2_ub        = false(n_rows, 1);
    nb_xp_lb        = false(n_rows, 1);
    nb_xp_ub        = false(n_rows, 1);

    %% Allocate brush output arrays

    b_peptide      = strings(n_rows, 1);
    b_amp          = zeros(n_rows, 1);
    b_mg_label     = zeros(n_rows, 1);
    b_mg_numerical = zeros(n_rows, 1);
    b_na           = zeros(n_rows, 1);

    b_x1           = zeros(n_rows, 1);
    b_x2           = zeros(n_rows, 1);
    b_xp           = zeros(n_rows, 1);
    b_xpB          = zeros(n_rows, 1);
    b_coverage     = zeros(n_rows, 1);

    b_fval         = zeros(n_rows, 1);
    b_exitflag     = zeros(n_rows, 1);
    b_iterations   = zeros(n_rows, 1);
    b_func_count   = zeros(n_rows, 1);

    b_x1_lb        = false(n_rows, 1);
    b_x1_ub        = false(n_rows, 1);
    b_x2_lb        = false(n_rows, 1);
    b_x2_ub        = false(n_rows, 1);
    b_xp_lb        = false(n_rows, 1);
    b_xp_ub        = false(n_rows, 1);
    b_xpB_lb       = false(n_rows, 1);
    b_xpB_ub       = false(n_rows, 1);

    %% Variable bounds

    lb_nb = [0, 0, 0];
    ub_nb = [1, 1/2, 1/config.Q];

    lb_b = [0, 0, 0, 0];
    ub_b = [1, 1/2, 1/config.Q, 0.5];

    bound_tolerance = 1e-7;

    row_nb = 0;
    row_b  = 0;

    %% Sweep Mg concentration

    for mg_idx = 1:n_mg

        mg_label_mM = mg_values_mM(mg_idx);

        if mg_label_mM == 0
            mg_numerical_mM = mg_floor_mM;
        else
            mg_numerical_mM = mg_label_mM;
        end

        config.n2 = mg_numerical_mM * config.convMg;

        fprintf('  %s: [Mg2+] = %.4g mM\n', ...
            peptide_name, mg_label_mM);

        %% -----------------------------------------------
        %  NO-BRUSH MODEL
        %% -----------------------------------------------

        x0_nb = [
            0.2, ...
            0.1, ...
            min(0.01, 0.1/config.Q)
            ];

        x0_nb = enforce_initial_bounds(x0_nb, lb_nb, ub_nb);

        for amp_idx = 1:n_amp

            p_con = amp_internal(amp_idx);

            objective_nb = @(x) Ftotal1( ...
                config, ...
                p_con, ...
                config.n2, ...
                x(1), ...
                x(2), ...
                x(3), ...
                config.Omega, ...
                config.Q, ...
                config.H);

            [xsol, fval, exitflag, output] = fmincon( ...
                objective_nb, ...
                x0_nb, ...
                [], [], [], [], ...
                lb_nb, ...
                ub_nb, ...
                [], ...
                options);

            row_nb = row_nb + 1;

            nb_peptide(row_nb)      = peptide_name;
            nb_amp(row_nb)          = amp_uM(amp_idx);
            nb_mg_label(row_nb)     = mg_label_mM;
            nb_mg_numerical(row_nb) = mg_numerical_mM;
            nb_na(row_nb) = na_fixed_mM;

            nb_x1(row_nb)       = xsol(1);
            nb_x2(row_nb)       = xsol(2);
            nb_xp(row_nb)       = xsol(3);
            nb_coverage(row_nb) = config.Q * xsol(3);

            nb_fval(row_nb)       = fval;
            nb_exitflag(row_nb)   = exitflag;
            nb_iterations(row_nb) = output.iterations;
            nb_func_count(row_nb) = output.funcCount;

            nb_x1_lb(row_nb) = abs(xsol(1) - lb_nb(1)) <= bound_tolerance;
            nb_x1_ub(row_nb) = abs(xsol(1) - ub_nb(1)) <= bound_tolerance;

            nb_x2_lb(row_nb) = abs(xsol(2) - lb_nb(2)) <= bound_tolerance;
            nb_x2_ub(row_nb) = abs(xsol(2) - ub_nb(2)) <= bound_tolerance;

            nb_xp_lb(row_nb) = abs(xsol(3) - lb_nb(3)) <= bound_tolerance;
            nb_xp_ub(row_nb) = abs(xsol(3) - ub_nb(3)) <= bound_tolerance;

            % Warm start for next AMP concentration.
            if exitflag > 0 && all(isfinite(xsol))
                x0_nb = enforce_initial_bounds(xsol, lb_nb, ub_nb);
            end
        end

        %% -----------------------------------------------
        %  BRUSH MODEL
        %% -----------------------------------------------

        x0_b = [
            0.2, ...
            0.1, ...
            min(0.01, 0.1/config.Q), ...
            1e-6
            ];

        x0_b = enforce_initial_bounds(x0_b, lb_b, ub_b);

        for amp_idx = 1:n_amp

            p_con = amp_internal(amp_idx);

            objective_b = @(x) Ftotal2( ...
                config, ...
                p_con, ...
                config.n2, ...
                x(1), ...
                x(2), ...
                x(3), ...
                x(4), ...
                config.Omega, ...
                config.Q, ...
                config.EpepB, ...
                config.H);

            [xsol, fval, exitflag, output] = fmincon( ...
                objective_b, ...
                x0_b, ...
                [], [], [], [], ...
                lb_b, ...
                ub_b, ...
                [], ...
                options);

            row_b = row_b + 1;

            b_peptide(row_b)      = peptide_name;
            b_amp(row_b)          = amp_uM(amp_idx);
            b_mg_label(row_b)     = mg_label_mM;
            b_mg_numerical(row_b) = mg_numerical_mM;
            b_na(row_b) = na_fixed_mM;

            b_x1(row_b)       = xsol(1);
            b_x2(row_b)       = xsol(2);
            b_xp(row_b)       = xsol(3);
            b_xpB(row_b)      = xsol(4);
            b_coverage(row_b) = config.Q * xsol(3);

            b_fval(row_b)       = fval;
            b_exitflag(row_b)   = exitflag;
            b_iterations(row_b) = output.iterations;
            b_func_count(row_b) = output.funcCount;

            b_x1_lb(row_b) = abs(xsol(1) - lb_b(1)) <= bound_tolerance;
            b_x1_ub(row_b) = abs(xsol(1) - ub_b(1)) <= bound_tolerance;

            b_x2_lb(row_b) = abs(xsol(2) - lb_b(2)) <= bound_tolerance;
            b_x2_ub(row_b) = abs(xsol(2) - ub_b(2)) <= bound_tolerance;

            b_xp_lb(row_b) = abs(xsol(3) - lb_b(3)) <= bound_tolerance;
            b_xp_ub(row_b) = abs(xsol(3) - ub_b(3)) <= bound_tolerance;

            b_xpB_lb(row_b) = abs(xsol(4) - lb_b(4)) <= bound_tolerance;
            b_xpB_ub(row_b) = abs(xsol(4) - ub_b(4)) <= bound_tolerance;

            % Warm start for next AMP concentration.
            if exitflag > 0 && all(isfinite(xsol))
                x0_b = enforce_initial_bounds(xsol, lb_b, ub_b);
            end
        end
    end

    %% Create no-brush table

    NoBrushTable = table( ...
        nb_peptide, ...
        nb_amp, ...
        nb_na, ...
        nb_mg_label, ...
        nb_mg_numerical, ...
        nb_x1, ...
        nb_x2, ...
        nb_xp, ...
        nb_coverage, ...
        repmat(target_coverage, n_rows, 1), ...
        nb_fval, ...
        nb_exitflag, ...
        nb_iterations, ...
        nb_func_count, ...
        nb_x1_lb, ...
        nb_x1_ub, ...
        nb_x2_lb, ...
        nb_x2_ub, ...
        nb_xp_lb, ...
        nb_xp_ub, ...
        'VariableNames', { ...
        'Peptide', ...
        'AMP_uM', ...
        'Na_mM', ...
        'Mg_mM', ...
        'MgNumerical_mM', ...
        'x1', ...
        'x2', ...
        'xp', ...
        'QNp_N0', ...
        'Threshold_QNp_N0', ...
        'ObjectiveValue', ...
        'ExitFlag', ...
        'Iterations', ...
        'FunctionCount', ...
        'x1_AtLowerBound', ...
        'x1_AtUpperBound', ...
        'x2_AtLowerBound', ...
        'x2_AtUpperBound', ...
        'xp_AtLowerBound', ...
        'xp_AtUpperBound' ...
        });

    %% Create brush table

    BrushTable = table( ...
        b_peptide, ...
        b_amp, ...
        b_na, ...
        b_mg_label, ...
        b_mg_numerical, ...
        b_x1, ...
        b_x2, ...
        b_xp, ...
        b_xpB, ...
        b_coverage, ...
        repmat(target_coverage, n_rows, 1), ...
        b_fval, ...
        b_exitflag, ...
        b_iterations, ...
        b_func_count, ...
        b_x1_lb, ...
        b_x1_ub, ...
        b_x2_lb, ...
        b_x2_ub, ...
        b_xp_lb, ...
        b_xp_ub, ...
        b_xpB_lb, ...
        b_xpB_ub, ...
        'VariableNames', { ...
        'Peptide', ...
        'AMP_uM', ...
        'Na_mM', ...
        'Mg_mM', ...
        'MgNumerical_mM', ...
        'x1', ...
        'x2', ...
        'xp', ...
        'xpB', ...
        'QNp_N0', ...
        'Threshold_QNp_N0', ...
        'ObjectiveValue', ...
        'ExitFlag', ...
        'Iterations', ...
        'FunctionCount', ...
        'x1_AtLowerBound', ...
        'x1_AtUpperBound', ...
        'x2_AtLowerBound', ...
        'x2_AtUpperBound', ...
        'xp_AtLowerBound', ...
        'xp_AtUpperBound', ...
        'xpB_AtLowerBound', ...
        'xpB_AtUpperBound' ...
        });
end

%% =========================================================
%  LOCAL FUNCTION: KEEP INITIAL POINT INSIDE BOUNDS
%% =========================================================

function x0 = enforce_initial_bounds(x0, lb, ub)

    margin = 1e-10;

    x0 = max(x0, lb + margin);
    x0 = min(x0, ub - margin);
end