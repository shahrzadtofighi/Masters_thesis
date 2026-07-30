%% Generate_MIC0_vs_Na.m
% Calculates MIC0 as a function of monovalent Na+ concentration for:
%   (a) Magainin-II
%   (b) LL-37
%
% Fixed condition:
%   [Mg2+] = 1 mM
%
% Swept condition:
%   [Na+] = 0 to 300 mM
%
% Models:
%   No brush: Ftotal1
%   Brush:    Ftotal2
%
% Output:
%   MIC0_vs_Na_Mg1mM.xlsx
%
% No figure is produced.

clear;
clc;

%% =========================================================
%  GLOBAL SETTINGS
%% =========================================================

output_file = 'MIC0_vs_Na_Mg1mM.xlsx';

mg_fixed_mM = 1;

% 31 points. Change to 0:5:300 if finer resolution is needed.
na_values_mM = 0:10:300;

% Numerical replacement for exactly zero Na+
na_floor_mM = 1e-12;

target_Mag  = 0.10;
target_LL37 = 0.05;

n_refinement_points = 15;
threshold_tolerance = 1e-10;

%% =========================================================
%  PEPTIDE-SPECIFIC COARSE AMP GRIDS
%% =========================================================

% Magainin-II
amp_coarse_Mag_uM = unique([ ...
    logspace(log10(1e-5), log10(3), 40), ...
    3.5:0.5:15, ...
    16:2:100 ...
    ], 'sorted');

% LL-37 requires a lower AMP search limit.
amp_coarse_LL37_uM = unique([ ...
    logspace(log10(1e-9), log10(3), 55), ...
    3.5:0.5:15, ...
    16:2:100 ...
    ], 'sorted');

%% =========================================================
%  OPTIMIZATION OPTIONS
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
%  REMOVE OLD WORKBOOK
%% =========================================================

if isfile(output_file)
    delete(output_file);
end

%% =========================================================
%  CONFIGURATIONS
%% =========================================================

config_Mag = get_config_Magainin();

config_Mag.n2 = mg_fixed_mM * config_Mag.convMg;

config_LL37 = get_config_LL37();

config_LL37.n2 = mg_fixed_mM * config_LL37.convMg;

%% =========================================================
%  MAGAININ-II
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Generating MIC0 vs Na+ data for Magainin-II\n');
fprintf('============================================================\n');

[Mag_Summary, Mag_Raw_NoBrush, Mag_Raw_Brush] = ...
    run_mic0_vs_na( ...
        config_Mag, ...
        'Magainin-II', ...
        target_Mag, ...
        mg_fixed_mM, ...
        na_values_mM, ...
        na_floor_mM, ...
        amp_coarse_Mag_uM, ...
        n_refinement_points, ...
        threshold_tolerance, ...
        options);

%% =========================================================
%  LL-37
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Generating MIC0 vs Na+ data for LL-37\n');
fprintf('============================================================\n');

[LL37_Summary, LL37_Raw_NoBrush, LL37_Raw_Brush] = ...
    run_mic0_vs_na( ...
        config_LL37, ...
        'LL-37', ...
        target_LL37, ...
        mg_fixed_mM, ...
        na_values_mM, ...
        na_floor_mM, ...
        amp_coarse_LL37_uM, ...
        n_refinement_points, ...
        threshold_tolerance, ...
        options);

%% =========================================================
%  PARAMETERS SHEET
%% =========================================================

Parameter = {
    'Output file'
    'Fixed Mg concentration'
    'Na minimum'
    'Na maximum'
    'Na spacing'
    'Number of Na concentrations'
    'Numerical Na floor'
    'Magainin coarse AMP minimum'
    'Magainin coarse AMP maximum'
    'Magainin coarse AMP points'
    'LL-37 coarse AMP minimum'
    'LL-37 coarse AMP maximum'
    'LL-37 coarse AMP points'
    'Number of refinement points'
    'Magainin-II threshold'
    'LL-37 threshold'
    'Magainin-II Q'
    'Magainin-II Omega'
    'Magainin-II H'
    'Magainin-II EpepB'
    'LL-37 Q'
    'LL-37 Omega'
    'LL-37 H'
    'LL-37 EpepB'
    'Optimization algorithm'
    'Maximum iterations'
    'Maximum function evaluations'
    'Optimality tolerance'
    'Step tolerance'
    'Constraint tolerance'
    };

Value = {
    output_file
    mg_fixed_mM
    min(na_values_mM)
    max(na_values_mM)
    na_values_mM(2) - na_values_mM(1)
    numel(na_values_mM)
    na_floor_mM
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
    config_LL37.Q
    config_LL37.Omega
    config_LL37.H
    config_LL37.EpepB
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
    ''
    ''
    'kBT'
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
%  WRITE WORKBOOK
%% =========================================================

fprintf('\nWriting results to %s...\n', output_file);

writetable(Parameters, output_file, ...
    'Sheet', 'Parameters');

writetable(Mag_Summary, output_file, ...
    'Sheet', 'Magainin_Summary');

writetable(Mag_Raw_NoBrush, output_file, ...
    'Sheet', 'Magainin_Raw_NoBrush');

writetable(Mag_Raw_Brush, output_file, ...
    'Sheet', 'Magainin_Raw_Brush');

writetable(LL37_Summary, output_file, ...
    'Sheet', 'LL37_Summary');

writetable(LL37_Raw_NoBrush, output_file, ...
    'Sheet', 'LL37_Raw_NoBrush');

writetable(LL37_Raw_Brush, output_file, ...
    'Sheet', 'LL37_Raw_Brush');

%% =========================================================
%  FINAL SUMMARY
%% =========================================================

fprintf('\n============================================================\n');
fprintf('MIC0 vs Na+ data generation completed\n');
fprintf('============================================================\n');

fprintf('Fixed [Mg2+] = %.2f mM\n', mg_fixed_mM);
fprintf('[Na+] range = %.1f to %.1f mM\n', ...
    min(na_values_mM), max(na_values_mM));

fprintf('\nSuccessful Magainin-II calculations:\n');
fprintf('  No brush: %d/%d\n', ...
    sum(Mag_Summary.Status_NoBrush == "OK"), height(Mag_Summary));
fprintf('  Brush:    %d/%d\n', ...
    sum(Mag_Summary.Status_Brush == "OK"), height(Mag_Summary));

fprintf('\nSuccessful LL-37 calculations:\n');
fprintf('  No brush: %d/%d\n', ...
    sum(LL37_Summary.Status_NoBrush == "OK"), height(LL37_Summary));
fprintf('  Brush:    %d/%d\n', ...
    sum(LL37_Summary.Status_Brush == "OK"), height(LL37_Summary));

fprintf('\nWorkbook saved as:\n  %s\n', output_file);

%% =========================================================
%  LOCAL FUNCTION: RUN ONE PEPTIDE
%% =========================================================

function [SummaryTable, RawNoBrush, RawBrush] = run_mic0_vs_na( ...
    config, peptide_name, target, mg_fixed_mM, ...
    na_values_mM, na_floor_mM, amp_coarse_uM, ...
    n_refinement_points, threshold_tolerance, options)

    n_na = numel(na_values_mM);

    MIC0_NoBrush = NaN(n_na, 1);
    MIC0_Brush   = NaN(n_na, 1);

    Status_NoBrush = strings(n_na, 1);
    Status_Brush   = strings(n_na, 1);

    Points_NoBrush = zeros(n_na, 1);
    Points_Brush   = zeros(n_na, 1);

    BracketLow_NoBrush  = NaN(n_na, 1);
    BracketHigh_NoBrush = NaN(n_na, 1);

    BracketLow_Brush  = NaN(n_na, 1);
    BracketHigh_Brush = NaN(n_na, 1);

    MinCoverage_NoBrush = NaN(n_na, 1);
    MaxCoverage_NoBrush = NaN(n_na, 1);

    MinCoverage_Brush = NaN(n_na, 1);
    MaxCoverage_Brush = NaN(n_na, 1);

    RawNoBrush = table();
    RawBrush   = table();

    %% Bounds

    lb_nb = [0, 0, 0];
    ub_nb = [1, 1/2, 1/config.Q];

    lb_b = [0, 0, 0, 0];
    ub_b = [1, 1/2, 1/config.Q, 0.5];

    %% Q-aware initial peptide occupancy

    x0_xp = min(target^2 / config.Q, 0.1 / config.Q);

    default_x0_nb = enforce_initial_bounds( ...
        [0.2, 0.1, x0_xp], lb_nb, ub_nb);

    default_x0_b = enforce_initial_bounds( ...
        [0.2, 0.1, x0_xp, 1e-6], lb_b, ub_b);

    %% Cross-Na warm starts

    cross_na_x0_nb = default_x0_nb;
    cross_na_x0_b  = default_x0_b;

    %% Na loop

    for na_idx = 1:n_na

        na_label_mM = na_values_mM(na_idx);

        if na_label_mM == 0
            na_numerical_mM = na_floor_mM;
        else
            na_numerical_mM = na_label_mM;
        end

        % Keep both sodium representations consistent.
        config.n1mol = na_numerical_mM / 1000;
        config.n1    = na_numerical_mM * config.convMg;

        fprintf('\n%s: Na+ = %.1f mM\n', ...
            peptide_name, na_label_mM);

        %% No-brush model

        [result_nb, raw_nb, next_x0_nb] = find_mic0_for_model( ...
            config, ...
            peptide_name, ...
            'NoBrush', ...
            target, ...
            mg_fixed_mM, ...
            na_label_mM, ...
            na_numerical_mM, ...
            amp_coarse_uM, ...
            n_refinement_points, ...
            threshold_tolerance, ...
            cross_na_x0_nb, ...
            default_x0_nb, ...
            lb_nb, ...
            ub_nb, ...
            options);

        MIC0_NoBrush(na_idx) = result_nb.MIC0_uM;
        Status_NoBrush(na_idx) = result_nb.Status;
        Points_NoBrush(na_idx) = result_nb.PointsUsed;
        BracketLow_NoBrush(na_idx) = result_nb.BracketLow_uM;
        BracketHigh_NoBrush(na_idx) = result_nb.BracketHigh_uM;
        MinCoverage_NoBrush(na_idx) = result_nb.MinCoverage;
        MaxCoverage_NoBrush(na_idx) = result_nb.MaxCoverage;

        RawNoBrush = [RawNoBrush; raw_nb]; %#ok<AGROW>

        if all(isfinite(next_x0_nb))
            cross_na_x0_nb = next_x0_nb;
        else
            cross_na_x0_nb = default_x0_nb;
        end

        %% Brush model

        [result_b, raw_b, next_x0_b] = find_mic0_for_model( ...
            config, ...
            peptide_name, ...
            'Brush', ...
            target, ...
            mg_fixed_mM, ...
            na_label_mM, ...
            na_numerical_mM, ...
            amp_coarse_uM, ...
            n_refinement_points, ...
            threshold_tolerance, ...
            cross_na_x0_b, ...
            default_x0_b, ...
            lb_b, ...
            ub_b, ...
            options);

        MIC0_Brush(na_idx) = result_b.MIC0_uM;
        Status_Brush(na_idx) = result_b.Status;
        Points_Brush(na_idx) = result_b.PointsUsed;
        BracketLow_Brush(na_idx) = result_b.BracketLow_uM;
        BracketHigh_Brush(na_idx) = result_b.BracketHigh_uM;
        MinCoverage_Brush(na_idx) = result_b.MinCoverage;
        MaxCoverage_Brush(na_idx) = result_b.MaxCoverage;

        RawBrush = [RawBrush; raw_b]; %#ok<AGROW>

        if all(isfinite(next_x0_b))
            cross_na_x0_b = next_x0_b;
        else
            cross_na_x0_b = default_x0_b;
        end

        fprintf('  No brush: %s\n', format_result_string(result_nb));
        fprintf('  Brush:    %s\n', format_result_string(result_b));
    end

    %% Summary table

    Peptide = repmat(string(peptide_name), n_na, 1);
    Mg_mM = repmat(mg_fixed_mM, n_na, 1);
    Threshold_QNp_N0 = repmat(target, n_na, 1);

    SummaryTable = table( ...
        Peptide, ...
        na_values_mM(:), ...
        Mg_mM, ...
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
        'Na_mM', ...
        'Mg_mM', ...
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

function [result, RawTable, next_cross_na_x0] = find_mic0_for_model( ...
    config, peptide_name, model_name, target, ...
    mg_fixed_mM, na_label_mM, na_numerical_mM, ...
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

    current_x0 = enforce_initial_bounds(initial_x0, lb, ub);
    next_cross_na_x0 = default_x0;

    coarse_amp = [];
    coarse_qnp = [];
    coarse_xsol = {};

    first_valid_saved = false;
    crossing_found = false;

    %% Coarse AMP search

    for amp_idx = 1:numel(amp_coarse_uM)

        amp_uM = amp_coarse_uM(amp_idx);

        [point, success] = solve_equilibrium_point( ...
            config, peptide_name, model_name, amp_uM, ...
            mg_fixed_mM, na_label_mM, na_numerical_mM, ...
            target, current_x0, default_x0, ...
            lb, ub, options, 'Coarse');

        RawTable = [RawTable; point.TableRow]; %#ok<AGROW>

        if ~success
            continue;
        end

        current_x0 = point.xsol;

        coarse_amp(end+1, 1) = amp_uM; %#ok<AGROW>
        coarse_qnp(end+1, 1) = point.QNp_N0; %#ok<AGROW>
        coarse_xsol{end+1, 1} = point.xsol; %#ok<AGROW>

        if ~first_valid_saved
            next_cross_na_x0 = point.xsol;
            first_valid_saved = true;
        end

        if numel(coarse_qnp) == 1

            if coarse_qnp(1) >= target - threshold_tolerance
                result.Status = "BELOW_SEARCH_RANGE";
                result.PointsUsed = height(RawTable);
                result.MinCoverage = coarse_qnp(1);
                result.MaxCoverage = coarse_qnp(1);
                return;
            end

        else

            if coarse_qnp(end-1) < target && ...
                    coarse_qnp(end) >= target - threshold_tolerance

                crossing_found = true;

                amp_low  = coarse_amp(end-1);
                amp_high = coarse_amp(end);
                x_low = coarse_xsol{end-1};

                break;
            end
        end
    end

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

    result.BracketLow_uM  = amp_low;
    result.BracketHigh_uM = amp_high;

    %% Refine crossing interval

    if amp_high / amp_low > 2

        refined_amp_uM = logspace( ...
            log10(amp_low), log10(amp_high), ...
            n_refinement_points);

    else

        refined_amp_uM = linspace( ...
            amp_low, amp_high, ...
            n_refinement_points);
    end

    refined_amp_uM = unique(refined_amp_uM, 'sorted');
    refined_qnp = NaN(size(refined_amp_uM));

    current_x0 = enforce_initial_bounds(x_low, lb, ub);

    for ref_idx = 1:numel(refined_amp_uM)

        amp_uM = refined_amp_uM(ref_idx);

        [point, success] = solve_equilibrium_point( ...
            config, peptide_name, model_name, amp_uM, ...
            mg_fixed_mM, na_label_mM, na_numerical_mM, ...
            target, current_x0, default_x0, ...
            lb, ub, options, 'Refined');

        RawTable = [RawTable; point.TableRow]; %#ok<AGROW>

        if success
            refined_qnp(ref_idx) = point.QNp_N0;
            current_x0 = point.xsol;
        end
    end

    valid = isfinite(refined_qnp);

    amp_valid = refined_amp_uM(valid);
    qnp_valid = refined_qnp(valid);

    result.PointsUsed = height(RawTable);

    if isempty(qnp_valid)
        result.Status = "REFINEMENT_FAILED";
        return;
    end

    result.MinCoverage = min([result.MinCoverage; qnp_valid(:)]);
    result.MaxCoverage = max([result.MaxCoverage; qnp_valid(:)]);

    lower_indices = find(qnp_valid < target);
    upper_indices = find(qnp_valid >= target);

    if isempty(lower_indices) || isempty(upper_indices)
        result.Status = "REFINEMENT_NOT_BRACKETED";
        return;
    end

    lower_idx = lower_indices(end);

    upper_candidates = upper_indices(upper_indices > lower_idx);

    if isempty(upper_candidates)
        result.Status = "REFINEMENT_NOT_BRACKETED";
        return;
    end

    upper_idx = upper_candidates(1);

    amp1 = amp_valid(lower_idx);
    amp2 = amp_valid(upper_idx);

    q1 = qnp_valid(lower_idx);
    q2 = qnp_valid(upper_idx);

    if q2 <= q1 || abs(q2 - q1) < eps
        result.Status = "INTERPOLATION_FAILED";
        return;
    end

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
    mg_fixed_mM, na_label_mM, na_numerical_mM, ...
    target, initial_x0, default_x0, ...
    lb, ub, options, search_stage)

    amp_internal = amp_uM * config.conv;

    is_brush = strcmp(model_name, 'Brush');

    success = false;

    xsol = NaN(size(initial_x0));
    fval = NaN;
    exitflag = NaN;
    iterations = NaN;
    function_count = NaN;
    used_fallback = false;

    initial_x0 = enforce_initial_bounds(initial_x0, lb, ub);
    default_x0 = enforce_initial_bounds(default_x0, lb, ub);

    if is_brush

        objective = @(x) Ftotal2( ...
            config, amp_internal, config.n2, ...
            x(1), x(2), x(3), x(4), ...
            config.Omega, config.Q, ...
            config.EpepB, config.H);

    else

        objective = @(x) Ftotal1( ...
            config, amp_internal, config.n2, ...
            x(1), x(2), x(3), ...
            config.Omega, config.Q, config.H);
    end

    %% Warm-start attempt

    try

        [xsol, fval, exitflag, output] = fmincon( ...
            objective, initial_x0, ...
            [], [], [], [], ...
            lb, ub, [], options);

        iterations = output.iterations;
        function_count = output.funcCount;

    catch

        exitflag = -999;
    end

    %% Safe fallback

    if exitflag <= 0 || ...
            any(~isfinite(xsol)) || ...
            ~isfinite(fval)

        used_fallback = true;

        try

            [xsol, fval, exitflag, output] = fmincon( ...
                objective, default_x0, ...
                [], [], [], [], ...
                lb, ub, [], options);

            iterations = output.iterations;
            function_count = output.funcCount;

        catch

            exitflag = -999;
            xsol = NaN(size(default_x0));
            fval = NaN;
        end
    end

    if exitflag > 0 && all(isfinite(xsol)) && isfinite(fval)

        success = true;
        QNp_N0 = config.Q * xsol(3);

    else

        QNp_N0 = NaN;
    end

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

    point.xsol = xsol;
    point.QNp_N0 = QNp_N0;

    Peptide = string(peptide_name);
    Model = string(model_name);
    SearchStage = string(search_stage);

    Mg_mM = mg_fixed_mM;
    Na_mM = na_label_mM;
    NaNumerical_mM = na_numerical_mM;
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
        Mg_mM, ...
        Na_mM, ...
        NaNumerical_mM, ...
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