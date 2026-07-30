%% Generate_MIC0_vs_Mg_ExtendedLL37.m
% Calculates MIC0 as a function of Mg2+ concentration for:
%   (a) Magainin-II
%   (b) LL-37
%
% Fixed environmental condition:
%   [Na+] = 100 mM
%
% Swept environmental condition:
%   [Mg2+] = 0 to 5 mM
%
% Models:
%   No brush: Ftotal1
%   Brush:    Ftotal2
%
% Thresholds:
%   Magainin-II: QNp/N0 = 0.10
%   LL-37:       QNp/N0 = 0.05
%
% Peptide-specific AMP search ranges are used. The LL-37 search
% extends to much lower AMP concentrations so that low-Mg MIC0
% values can be resolved.
%
% Output:
%   MIC0_vs_Mg_Na100mM_ExtendedLL37.xlsx
%
% No figure is produced.

clear;
clc;

%% =========================================================
%  GLOBAL SETTINGS
%% =========================================================

output_file = ...
    'MIC0_vs_Mg_Na100mM_ThresholdWarmStart.xlsx';

na_fixed_mM = 100;

% Mg2+ concentrations used for the MIC0 curve.
mg_values_mM = 0:0.25:5;

% Numerical replacement for exactly zero Mg2+.
mg_floor_mM = 1e-12;

% Threshold interfacial coverages.
target_Mag  = 0.10;
target_LL37 = 0.05;

% Number of points used to refine a coarse threshold bracket.
n_refinement_points = 15;

% Numerical tolerance used when checking a threshold crossing.
threshold_tolerance = 1e-10;

%% =========================================================
%  PEPTIDE-SPECIFIC COARSE AMP SEARCH GRIDS
%% =========================================================

% Magainin-II AMP search grid, in microM.
amp_coarse_Mag_uM = unique([ ...
    logspace(log10(1e-5), log10(3), 40), ...
    3.5:0.5:15, ...
    16:2:100 ...
    ], 'sorted');

% LL-37 AMP search grid, in microM.
% This extends much lower than the original 1e-4 microM limit.
amp_coarse_LL37_uM = unique([ ...
    logspace(log10(1e-10), log10(1e-3), 55), ...
    logspace(log10(1e-3), log10(3), 40), ...
    3.5:0.5:15, ...
    16:2:100 ...
    ], 'sorted');

%% =========================================================
%  OPTIMIZATION SETTINGS
%% =========================================================

options = optimoptions( ...
    'fmincon', ...
    'Display', 'off', ...
    'Algorithm', 'interior-point', ...
    'MaxIterations', 2000, ...
    'MaxFunctionEvaluations', 10000, ...
    'OptimalityTolerance', 1e-9, ...
    'StepTolerance', 1e-11, ...
    'ConstraintTolerance', 1e-9);

%% =========================================================
%  REMOVE OLD OUTPUT FILE
%% =========================================================

if isfile(output_file)
    delete(output_file);
end

%% =========================================================
%  LOAD AND PREPARE CONFIGURATIONS
%% =========================================================

config_Mag = get_config_Magainin();

config_Mag.n1mol = na_fixed_mM / 1000;
config_Mag.n1    = na_fixed_mM * config_Mag.convMg;

config_LL37 = get_config_LL37();

config_LL37.n1mol = na_fixed_mM / 1000;
config_LL37.n1    = na_fixed_mM * config_LL37.convMg;

%% =========================================================
%  RUN MAGAININ-II
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Generating MIC0 vs Mg2+ data for Magainin-II\n');
fprintf('============================================================\n');

[Mag_Summary, Mag_Raw_NoBrush, Mag_Raw_Brush] = ...
    run_mic0_vs_mg( ...
        config_Mag, ...
        'Magainin-II', ...
        target_Mag, ...
        na_fixed_mM, ...
        mg_values_mM, ...
        mg_floor_mM, ...
        amp_coarse_Mag_uM, ...
        n_refinement_points, ...
        threshold_tolerance, ...
        options);

%% =========================================================
%  RUN LL-37
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Generating MIC0 vs Mg2+ data for LL-37\n');
fprintf('============================================================\n');

[LL37_Summary, LL37_Raw_NoBrush, LL37_Raw_Brush] = ...
    run_mic0_vs_mg( ...
        config_LL37, ...
        'LL-37', ...
        target_LL37, ...
        na_fixed_mM, ...
        mg_values_mM, ...
        mg_floor_mM, ...
        amp_coarse_LL37_uM, ...
        n_refinement_points, ...
        threshold_tolerance, ...
        options);

%% =========================================================
%  PARAMETERS SHEET
%% =========================================================

Parameter = {
    'Output file'
    'Fixed Na concentration'
    'Mg minimum'
    'Mg maximum'
    'Mg spacing'
    'Number of Mg concentrations'
    'Numerical Mg floor'
    'Magainin coarse AMP minimum'
    'Magainin coarse AMP maximum'
    'Magainin coarse AMP concentrations'
    'LL-37 coarse AMP minimum'
    'LL-37 coarse AMP maximum'
    'LL-37 coarse AMP concentrations'
    'Number of refinement concentrations'
    'Magainin-II threshold'
    'LL-37 threshold'
    'Magainin-II Q'
    'Magainin-II Omega'
    'Magainin-II H'
    'Magainin-II EpepB'
    'Magainin-II cell density'
    'LL-37 Q'
    'LL-37 Omega'
    'LL-37 H'
    'LL-37 EpepB'
    'LL-37 cell density'
    'Optimization algorithm'
    'Maximum iterations'
    'Maximum function evaluations'
    'Optimality tolerance'
    'Step tolerance'
    'Constraint tolerance'
    };

Value = {
    output_file
    na_fixed_mM
    min(mg_values_mM)
    max(mg_values_mM)
    mg_values_mM(2) - mg_values_mM(1)
    numel(mg_values_mM)
    mg_floor_mM
    min(amp_coarse_Mag_uM)
    max(amp_coarse_Mag_uM)
    numel(amp_coarse_Mag_uM)
    min(amp_coarse_LL37_uM)
    max(amp_coarse_LL37_uM)
    numel(amp_coarse_LL37_uM)
    n_refinement_points
    target_Mag
    target_LL37
    config_Mag.Q
    config_Mag.Omega
    config_Mag.H
    config_Mag.EpepB
    config_Mag.Ct / config_Mag.convCt
    config_LL37.Q
    config_LL37.Omega
    config_LL37.H
    config_LL37.EpepB
    config_LL37.Ct / config_LL37.convCt
    'interior-point'
    2000
    10000
    1e-9
    1e-11
    1e-9
    };

Unit = {
    ''
    'mM'
    'mM'
    'mM'
    'mM'
    ''
    'mM'
    'microM'
    'microM'
    ''
    'microM'
    'microM'
    ''
    ''
    ''
    ''
    ''
    ''
    'kBT'
    'kBT'
    'cells/mL'
    ''
    ''
    'kBT'
    'kBT'
    'cells/mL'
    ''
    ''
    ''
    ''
    ''
    ''
    };

Parameters = table( ...
    Parameter, ...
    Value, ...
    Unit);

%% =========================================================
%  WRITE EXCEL WORKBOOK
%% =========================================================

fprintf('\nWriting results to %s...\n', output_file);

writetable( ...
    Parameters, ...
    output_file, ...
    'Sheet', 'Parameters');

writetable( ...
    Mag_Summary, ...
    output_file, ...
    'Sheet', 'Magainin_Summary');

writetable( ...
    Mag_Raw_NoBrush, ...
    output_file, ...
    'Sheet', 'Magainin_Raw_NoBrush');

writetable( ...
    Mag_Raw_Brush, ...
    output_file, ...
    'Sheet', 'Magainin_Raw_Brush');

writetable( ...
    LL37_Summary, ...
    output_file, ...
    'Sheet', 'LL37_Summary');

writetable( ...
    LL37_Raw_NoBrush, ...
    output_file, ...
    'Sheet', 'LL37_Raw_NoBrush');

writetable( ...
    LL37_Raw_Brush, ...
    output_file, ...
    'Sheet', 'LL37_Raw_Brush');

%% =========================================================
%  FINAL SUMMARY
%% =========================================================

fprintf('\n============================================================\n');
fprintf('MIC0 vs Mg2+ data generation completed\n');
fprintf('============================================================\n');

fprintf('Fixed [Na+] = %.1f mM\n', na_fixed_mM);

fprintf('[Mg2+] range = %.2f to %.2f mM\n', ...
    min(mg_values_mM), ...
    max(mg_values_mM));

fprintf('\nSuccessful Magainin-II calculations:\n');

fprintf('  No brush: %d/%d\n', ...
    sum(Mag_Summary.Status_NoBrush == "OK"), ...
    height(Mag_Summary));

fprintf('  Brush:    %d/%d\n', ...
    sum(Mag_Summary.Status_Brush == "OK"), ...
    height(Mag_Summary));

fprintf('\nSuccessful LL-37 calculations:\n');

fprintf('  No brush: %d/%d\n', ...
    sum(LL37_Summary.Status_NoBrush == "OK"), ...
    height(LL37_Summary));

fprintf('  Brush:    %d/%d\n', ...
    sum(LL37_Summary.Status_Brush == "OK"), ...
    height(LL37_Summary));

fprintf('\nWorkbook saved as:\n');
fprintf('  %s\n', output_file);

%% =========================================================
%  LOCAL FUNCTION: RUN ONE PEPTIDE
%% =========================================================

function [SummaryTable, RawNoBrush, RawBrush] = run_mic0_vs_mg( ...
    config, peptide_name, target, na_fixed_mM, ...
    mg_values_mM, mg_floor_mM, amp_coarse_uM, ...
    n_refinement_points, threshold_tolerance, options)

    n_mg = numel(mg_values_mM);

    MIC0_NoBrush = NaN(n_mg, 1);
    MIC0_Brush   = NaN(n_mg, 1);

    Status_NoBrush = strings(n_mg, 1);
    Status_Brush   = strings(n_mg, 1);

    Points_NoBrush = zeros(n_mg, 1);
    Points_Brush   = zeros(n_mg, 1);

    BracketLow_NoBrush  = NaN(n_mg, 1);
    BracketHigh_NoBrush = NaN(n_mg, 1);

    BracketLow_Brush  = NaN(n_mg, 1);
    BracketHigh_Brush = NaN(n_mg, 1);

    MinCoverage_NoBrush = NaN(n_mg, 1);
    MaxCoverage_NoBrush = NaN(n_mg, 1);

    MinCoverage_Brush = NaN(n_mg, 1);
    MaxCoverage_Brush = NaN(n_mg, 1);

    RawNoBrush = table();
    RawBrush   = table();

    %% Bounds

    lb_no_brush = [0, 0, 0];
    ub_no_brush = [1, 1/2, 1/config.Q];

    lb_brush = [0, 0, 0, 0];
    ub_brush = [1, 1/2, 1/config.Q, 0.5];

    %% Q-aware initial peptide occupancy

    x0_xp = min(target^2 / config.Q, 0.1 / config.Q);

    default_x0_no_brush = enforce_initial_bounds( ...
        [0.2, 0.1, x0_xp], ...
        lb_no_brush, ...
        ub_no_brush);

    default_x0_brush = enforce_initial_bounds( ...
        [0.2, 0.1, x0_xp, 1e-6], ...
        lb_brush, ...
        ub_brush);

    %% Cross-Mg warm starts

    cross_mg_x0_no_brush = default_x0_no_brush;
    cross_mg_x0_brush    = default_x0_brush;

    %% Mg loop

    for mg_idx = 1:n_mg

        mg_label_mM = mg_values_mM(mg_idx);

        if mg_label_mM == 0
            mg_numerical_mM = mg_floor_mM;
        else
            mg_numerical_mM = mg_label_mM;
        end

        config.n2 = mg_numerical_mM * config.convMg;

        fprintf('\n%s: Mg2+ = %.2f mM\n', ...
            peptide_name, ...
            mg_label_mM);

        %% No-brush model

        [result_nb, raw_nb, next_x0_nb] = find_mic0_for_model( ...
            config, ...
            peptide_name, ...
            'NoBrush', ...
            target, ...
            na_fixed_mM, ...
            mg_label_mM, ...
            mg_numerical_mM, ...
            amp_coarse_uM, ...
            n_refinement_points, ...
            threshold_tolerance, ...
            cross_mg_x0_no_brush, ...
            default_x0_no_brush, ...
            lb_no_brush, ...
            ub_no_brush, ...
            options);

        MIC0_NoBrush(mg_idx) = result_nb.MIC0_uM;
        Status_NoBrush(mg_idx) = result_nb.Status;
        Points_NoBrush(mg_idx) = result_nb.PointsUsed;

        BracketLow_NoBrush(mg_idx) = ...
            result_nb.BracketLow_uM;

        BracketHigh_NoBrush(mg_idx) = ...
            result_nb.BracketHigh_uM;

        MinCoverage_NoBrush(mg_idx) = ...
            result_nb.MinCoverage;

        MaxCoverage_NoBrush(mg_idx) = ...
            result_nb.MaxCoverage;

        RawNoBrush = [RawNoBrush; raw_nb]; %#ok<AGROW>

        if all(isfinite(next_x0_nb))
            cross_mg_x0_no_brush = next_x0_nb;
        else
            cross_mg_x0_no_brush = default_x0_no_brush;
        end

        %% Brush model

        [result_b, raw_b, next_x0_b] = find_mic0_for_model( ...
            config, ...
            peptide_name, ...
            'Brush', ...
            target, ...
            na_fixed_mM, ...
            mg_label_mM, ...
            mg_numerical_mM, ...
            amp_coarse_uM, ...
            n_refinement_points, ...
            threshold_tolerance, ...
            cross_mg_x0_brush, ...
            default_x0_brush, ...
            lb_brush, ...
            ub_brush, ...
            options);

        MIC0_Brush(mg_idx) = result_b.MIC0_uM;
        Status_Brush(mg_idx) = result_b.Status;
        Points_Brush(mg_idx) = result_b.PointsUsed;

        BracketLow_Brush(mg_idx) = ...
            result_b.BracketLow_uM;

        BracketHigh_Brush(mg_idx) = ...
            result_b.BracketHigh_uM;

        MinCoverage_Brush(mg_idx) = ...
            result_b.MinCoverage;

        MaxCoverage_Brush(mg_idx) = ...
            result_b.MaxCoverage;

        RawBrush = [RawBrush; raw_b]; %#ok<AGROW>

        if all(isfinite(next_x0_b))
            cross_mg_x0_brush = next_x0_b;
        else
            cross_mg_x0_brush = default_x0_brush;
        end

        %% Progress output

        fprintf('  No brush: %s\n', ...
            format_result_string(result_nb));

        fprintf('  Brush:    %s\n', ...
            format_result_string(result_b));
    end

    %% Summary table

    Peptide = repmat(string(peptide_name), n_mg, 1);
    Mg_mM = mg_values_mM(:);
    Na_mM = repmat(na_fixed_mM, n_mg, 1);
    Threshold_QNp_N0 = repmat(target, n_mg, 1);

    SummaryTable = table( ...
        Peptide, ...
        Mg_mM, ...
        Na_mM, ...
        Threshold_QNp_N0, ...
        MIC0_NoBrush, ...
        Status_NoBrush, ...
        Points_NoBrush, ...
        BracketLow_NoBrush, ...
        BracketHigh_NoBrush, ...
        MinCoverage_NoBrush, ...
        MaxCoverage_NoBrush, ...
        MIC0_Brush, ...
        Status_Brush, ...
        Points_Brush, ...
        BracketLow_Brush, ...
        BracketHigh_Brush, ...
        MinCoverage_Brush, ...
        MaxCoverage_Brush, ...
        'VariableNames', { ...
        'Peptide', ...
        'Mg_mM', ...
        'Na_mM', ...
        'Threshold_QNp_N0', ...
        'MIC0_NoBrush_uM', ...
        'Status_NoBrush', ...
        'Points_NoBrush', ...
        'BracketLow_NoBrush_uM', ...
        'BracketHigh_NoBrush_uM', ...
        'MinCoverage_NoBrush', ...
        'MaxCoverage_NoBrush', ...
        'MIC0_Brush_uM', ...
        'Status_Brush', ...
        'Points_Brush', ...
        'BracketLow_Brush_uM', ...
        'BracketHigh_Brush_uM', ...
        'MinCoverage_Brush', ...
        'MaxCoverage_Brush' ...
        });
end

%% =========================================================
%  LOCAL FUNCTION: FIND MIC0 FOR ONE MODEL
%% =========================================================

function [result, RawTable, next_cross_mg_x0] = find_mic0_for_model( ...
    config, peptide_name, model_name, target, ...
    na_fixed_mM, mg_label_mM, mg_numerical_mM, ...
    amp_coarse_uM, n_refinement_points, ...
    threshold_tolerance, initial_x0, default_x0, ...
    lb, ub, options)

    RawTable = table();

    result.MIC0_uM = NaN;
    result.Status = "UNINITIALIZED";
    result.PointsUsed = 0;
    result.BracketLow_uM = NaN;
    result.BracketHigh_uM = NaN;
    result.MinCoverage = NaN;
    result.MaxCoverage = NaN;

    current_x0 = enforce_initial_bounds( ...
        initial_x0, ...
        lb, ...
        ub);

    next_cross_mg_x0 = default_x0;

    coarse_amp = [];
    coarse_qnp = [];
    coarse_xsol = {};

    %first_valid_solution_saved = false;
    crossing_found = false;

    %% Coarse AMP search

    for amp_idx = 1:numel(amp_coarse_uM)

        amp_uM = amp_coarse_uM(amp_idx);

        [point, success] = solve_equilibrium_point( ...
            config, ...
            peptide_name, ...
            model_name, ...
            amp_uM, ...
            na_fixed_mM, ...
            mg_label_mM, ...
            mg_numerical_mM, ...
            target, ...
            current_x0, ...
            default_x0, ...
            lb, ...
            ub, ...
            options, ...
            'Coarse');

        RawTable = [RawTable; point.TableRow]; %#ok<AGROW>

        if ~success
            continue;
        end

        current_x0 = point.xsol;

        coarse_amp(end+1, 1) = amp_uM; %#ok<AGROW>
        coarse_qnp(end+1, 1) = point.QNp_N0; %#ok<AGROW>
        coarse_xsol{end+1, 1} = point.xsol; %#ok<AGROW>

        %if ~first_valid_solution_saved

         %   next_cross_mg_x0 = point.xsol;
          %  first_valid_solution_saved = true;
        %end

        if numel(coarse_qnp) == 1

            if coarse_qnp(1) >= target - threshold_tolerance

                result.Status = "BELOW_SEARCH_RANGE";
                result.PointsUsed = height(RawTable);
                result.MinCoverage = coarse_qnp(1);
                result.MaxCoverage = coarse_qnp(1);
                return;
            end

        else

            q_previous = coarse_qnp(end-1);
            q_current  = coarse_qnp(end);

            if q_previous < target && ...
                    q_current >= target - threshold_tolerance

                crossing_found = true;

                amp_low  = coarse_amp(end-1);
                amp_high = coarse_amp(end);

                x_low = coarse_xsol{end-1};

                break;
            end
        end
    end

    %% Handle failure to find a coarse bracket

    if isempty(coarse_qnp)

        result.Status = "OPTIMIZATION_FAILED";
        result.PointsUsed = height(RawTable);
        return;
    end

    result.MinCoverage = min(coarse_qnp);
    result.MaxCoverage = max(coarse_qnp);

    if ~crossing_found

        if max(coarse_qnp) < target
            result.Status = "ABOVE_SEARCH_RANGE";
        else
            result.Status = "NO_VALID_BRACKET";
        end

        result.PointsUsed = height(RawTable);
        return;
    end

    result.BracketLow_uM = amp_low;
    result.BracketHigh_uM = amp_high;

    %% Refine the threshold interval

    if amp_high / amp_low > 2

        refined_amp_uM = logspace( ...
            log10(amp_low), ...
            log10(amp_high), ...
            n_refinement_points);

    else

        refined_amp_uM = linspace( ...
            amp_low, ...
            amp_high, ...
            n_refinement_points);
    end

    refined_amp_uM = unique( ...
        refined_amp_uM, ...
        'sorted');

    refined_qnp = NaN(size(refined_amp_uM));
    refined_xsol = cell(size(refined_amp_uM));

    current_x0 = enforce_initial_bounds( ...
        x_low, ...
        lb, ...
        ub);

    for ref_idx = 1:numel(refined_amp_uM)

        amp_uM = refined_amp_uM(ref_idx);

        [point, success] = solve_equilibrium_point( ...
            config, ...
            peptide_name, ...
            model_name, ...
            amp_uM, ...
            na_fixed_mM, ...
            mg_label_mM, ...
            mg_numerical_mM, ...
            target, ...
            current_x0, ...
            default_x0, ...
            lb, ...
            ub, ...
            options, ...
            'Refined');

        RawTable = [RawTable; point.TableRow]; %#ok<AGROW>

        if success

    refined_qnp(ref_idx) = point.QNp_N0;
    refined_xsol{ref_idx} = point.xsol;
    current_x0 = point.xsol;
end
    end

    valid_refined = isfinite(refined_qnp);
    refined_xsol_valid = refined_xsol(valid_refined);

    refined_amp_valid = ...
        refined_amp_uM(valid_refined);

    refined_qnp_valid = ...
        refined_qnp(valid_refined);

    result.PointsUsed = height(RawTable);

    if isempty(refined_qnp_valid)

        result.Status = "REFINEMENT_FAILED";
        return;
    end

    result.MinCoverage = min([ ...
        result.MinCoverage; ...
        refined_qnp_valid(:)]);

    result.MaxCoverage = max([ ...
        result.MaxCoverage; ...
        refined_qnp_valid(:)]);

    %% Locate the nearest valid threshold bracket

    below_indices = find( ...
        refined_qnp_valid < target);

    above_indices = find( ...
        refined_qnp_valid >= target);

    if isempty(below_indices) || isempty(above_indices)

        result.Status = "REFINEMENT_NOT_BRACKETED";
        return;
    end

    lower_idx = below_indices(end);

    upper_candidates = above_indices( ...
        above_indices > lower_idx);

    if isempty(upper_candidates)

        result.Status = "REFINEMENT_NOT_BRACKETED";
        return;
    end

    upper_idx = upper_candidates(1);
    if abs(refined_qnp_valid(lower_idx) - target) <= ...
        abs(refined_qnp_valid(upper_idx) - target)

    next_cross_mg_x0 = refined_xsol_valid{lower_idx};

else

    next_cross_mg_x0 = refined_xsol_valid{upper_idx};
end

    amp1 = refined_amp_valid(lower_idx);
    amp2 = refined_amp_valid(upper_idx);

    q1 = refined_qnp_valid(lower_idx);
    q2 = refined_qnp_valid(upper_idx);

    if q2 <= q1 || abs(q2 - q1) < eps

        result.Status = "INTERPOLATION_FAILED";
        return;
    end

    %% Local linear interpolation

    mic0 = amp1 + ...
        (target - q1) * ...
        (amp2 - amp1) / ...
        (q2 - q1);

    if ~isfinite(mic0) || mic0 <= 0

        result.Status = "INTERPOLATION_FAILED";
        return;
    end

    result.MIC0_uM = mic0;
    result.Status = "OK";
    result.BracketLow_uM = amp1;
    result.BracketHigh_uM = amp2;
end

%% =========================================================
%  LOCAL FUNCTION: SOLVE ONE EQUILIBRIUM POINT
%% =========================================================

function [point, success] = solve_equilibrium_point( ...
    config, peptide_name, model_name, amp_uM, ...
    na_fixed_mM, mg_label_mM, mg_numerical_mM, ...
    target, initial_x0, default_x0, lb, ub, ...
    options, search_stage)

    amp_internal = amp_uM * config.conv;

    is_brush = strcmp(model_name, 'Brush');

    success = false;

    xsol = NaN(size(initial_x0));
    fval = NaN;
    exitflag = NaN;
    iterations = NaN;
    function_count = NaN;
    used_fallback = false;

    initial_x0 = enforce_initial_bounds( ...
        initial_x0, ...
        lb, ...
        ub);

    default_x0 = enforce_initial_bounds( ...
        default_x0, ...
        lb, ...
        ub);

    if is_brush

        objective = @(x) Ftotal2( ...
            config, ...
            amp_internal, ...
            config.n2, ...
            x(1), ...
            x(2), ...
            x(3), ...
            x(4), ...
            config.Omega, ...
            config.Q, ...
            config.EpepB, ...
            config.H);

    else

        objective = @(x) Ftotal1( ...
            config, ...
            amp_internal, ...
            config.n2, ...
            x(1), ...
            x(2), ...
            x(3), ...
            config.Omega, ...
            config.Q, ...
            config.H);
    end

    %% Warm-start optimization attempt

    try

        [xsol, fval, exitflag, output] = fmincon( ...
            objective, ...
            initial_x0, ...
            [], [], [], [], ...
            lb, ...
            ub, ...
            [], ...
            options);

        iterations = output.iterations;
        function_count = output.funcCount;

    catch

        exitflag = -999;
    end

    %% Fallback optimization attempt

    if exitflag <= 0 || ...
            any(~isfinite(xsol)) || ...
            ~isfinite(fval)

        used_fallback = true;

        try

            [xsol, fval, exitflag, output] = fmincon( ...
                objective, ...
                default_x0, ...
                [], [], [], [], ...
                lb, ...
                ub, ...
                [], ...
                options);

            iterations = output.iterations;
            function_count = output.funcCount;

        catch

            exitflag = -999;
            xsol = NaN(size(default_x0));
            fval = NaN;
        end
    end

    %% Validate the solution

    if exitflag > 0 && ...
            all(isfinite(xsol)) && ...
            isfinite(fval)

        success = true;
        QNp_N0 = config.Q * xsol(3);

    else

        QNp_N0 = NaN;
    end

    %% Extract equilibrium variables

    x1 = NaN;
    x2 = NaN;
    xp = NaN;
    xpB = NaN;

    if success

        x1 = xsol(1);
        x2 = xsol(2);
        xp = xsol(3);

        if is_brush
            xpB = xsol(4);
        end
    end

    %% Save point information

    point.xsol = xsol;
    point.QNp_N0 = QNp_N0;

    Peptide = string(peptide_name);
    Model = string(model_name);
    SearchStage = string(search_stage);

    Na_mM = na_fixed_mM;
    Mg_mM = mg_label_mM;
    MgNumerical_mM = mg_numerical_mM;
    AMP_uM = amp_uM;
    Threshold_QNp_N0 = target;

    ObjectiveValue = fval;
    ExitFlag = exitflag;
    Iterations = iterations;
    FunctionCount = function_count;
    UsedFallback = used_fallback;
    ValidSolution = success;

    point.TableRow = table( ...
        Peptide, ...
        Model, ...
        SearchStage, ...
        Na_mM, ...
        Mg_mM, ...
        MgNumerical_mM, ...
        AMP_uM, ...
        x1, ...
        x2, ...
        xp, ...
        xpB, ...
        QNp_N0, ...
        Threshold_QNp_N0, ...
        ObjectiveValue, ...
        ExitFlag, ...
        Iterations, ...
        FunctionCount, ...
        UsedFallback, ...
        ValidSolution);
end

%% =========================================================
%  LOCAL FUNCTION: KEEP INITIAL POINT INSIDE BOUNDS
%% =========================================================

function x0 = enforce_initial_bounds(x0, lb, ub)

    margin = 1e-10;

    x0 = max(x0, lb + margin);
    x0 = min(x0, ub - margin);
end

%% =========================================================
%  LOCAL FUNCTION: FORMAT PROGRESS OUTPUT
%% =========================================================

function text_output = format_result_string(result)

    if result.Status == "OK"

        text_output = sprintf( ...
            ['MIC0 = %.6g microM, bracket = ' ...
             '[%.6g, %.6g] microM, points = %d'], ...
            result.MIC0_uM, ...
            result.BracketLow_uM, ...
            result.BracketHigh_uM, ...
            result.PointsUsed);

    else

        text_output = sprintf( ...
            '%s, points = %d, coverage range = [%.6g, %.6g]', ...
            result.Status, ...
            result.PointsUsed, ...
            result.MinCoverage, ...
            result.MaxCoverage);
    end
end