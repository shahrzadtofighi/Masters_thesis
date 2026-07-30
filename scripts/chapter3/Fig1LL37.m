%% Generate_Binding_Curve_LL37_RobustDiagnostic.m
% Performs a robust LL-37 binding calculation over the concentration
% region containing the suspected numerical branch transitions.
%
% Fixed reference conditions:
%   Cell density = 1e5 cells/mL
%   [Na+]        = 100 mM
%   [Mg2+]       = 1 mM
%
% Workflow:
%   1. Trace a forward continuation branch.
%   2. Trace a reverse continuation branch.
%   3. At every concentration, perform independent multistart
%      optimization using:
%         - forward-branch solution
%         - reverse-branch solution
%         - balanced start
%         - surface-dominated start
%         - inserted-dominated start
%         - dilute start
%   4. Retain the valid solution with the lowest checked objective.
%
% This is a focused diagnostic run from 2.8 to 6.5 microM.
%
% Output:
%   Binding_Curve_LL37_Refined_Na100mM_Mg1mM.xlsx
%
% Sheets:
%   Parameters
%   LL37_Binding
%   Forward_Branch
%   Reverse_Branch

clear;
clc;

%% =========================================================
%  GLOBAL SETTINGS
%% =========================================================

output_file = ...
    'Binding_Curve_LL37_Refined_Na100mM_Mg1mM.xlsx';

cell_density_cells_per_mL = 1e5;
na_fixed_mM = 100;
mg_fixed_mM = 1;

% Numerical distance from alpha = 0 and alpha = 1.
alpha_eps = 1e-4;

% Positive lower bound for peptide densities.
sigma_eps = 1e-14;

% Prevent exact contact with the peptide-availability boundary.
availability_safety_factor = 0.999;

% Objective differences below this value are reported as numerical ties.
objective_tie_tolerance = 1e-7;

%% =========================================================
%  FOCUSED LL-37 CONCENTRATION GRID
%% =========================================================
%range_low = logspace(-7, -3, 40);
%range_mid = logspace(-3, 0, 50);
%range_high = linspace(1.0, 10.0, 91);
%range_transition = 3.20:0.01:3.45;

range_low        = logspace(-2, 0, 6);   % 0.01 -> 1 microM, coarse anchor (6 pts)
range_ramp       = 1.2:0.2:3.0;          % approach to the jump           (10 pts)
range_transition = 3.02:0.02:3.60;       % dense through the jump          (30 pts)
range_high       = 3.8:0.2:6.5;          % settled high branch            (14 pts)

peptide_conc_uM = unique( ...
    [range_low, range_ramp, range_high, range_transition], ...
    'sorted');

fprintf('\n============================================================\n');
fprintf('Robust LL-37 branch diagnostic\n');
fprintf('============================================================\n');

fprintf('Number of concentrations: %d\n', ...
    numel(peptide_conc_uM));

fprintf('AMP range: %.3f to %.3f microM\n', ...
    min(peptide_conc_uM), ...
    max(peptide_conc_uM));

%% =========================================================
%  OPTIMIZATION SETTINGS
%% =========================================================

max_iterations = 2000;
max_function_evaluations = 20000;

options = optimoptions( ...
    'fmincon', ...
    'Display', 'off', ...
    'Algorithm', 'sqp', ...
    'MaxIterations', max_iterations, ...
    'MaxFunctionEvaluations', max_function_evaluations, ...
    'OptimalityTolerance', 1e-10, ...
    'StepTolerance', 1e-12, ...
    'ConstraintTolerance', 1e-10);

%% =========================================================
%  REMOVE OLD OUTPUT FILE
%% =========================================================

if isfile(output_file)
    delete(output_file);
end

%% =========================================================
%  LOAD AND PREPARE LL-37 CONFIGURATION
%% =========================================================

config = get_config_LL37_nm();

config = prepare_configuration( ...
    config, ...
    cell_density_cells_per_mL, ...
    na_fixed_mM, ...
    mg_fixed_mM);

fprintf('\nCell density = %.1e cells/mL\n', ...
    cell_density_cells_per_mL);

fprintf('[Na+]  = %.1f mM\n', ...
    na_fixed_mM);

fprintf('[Mg2+] = %.1f mM\n', ...
    mg_fixed_mM);

fprintf('P/L*   = %.6g\n\n', ...
    config.P_L_star);

%% =========================================================
%  TRACE FORWARD CONTINUATION BRANCH
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Tracing forward continuation branch\n');
fprintf('============================================================\n');

Forward_Branch = run_continuation_sweep( ...
    config, ...
    peptide_conc_uM, ...
    availability_safety_factor, ...
    alpha_eps, ...
    sigma_eps, ...
    options, ...
    "Forward");

%% =========================================================
%  TRACE REVERSE CONTINUATION BRANCH
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Tracing reverse continuation branch\n');
fprintf('============================================================\n');

Reverse_Branch_descending = run_continuation_sweep( ...
    config, ...
    fliplr(peptide_conc_uM), ...
    availability_safety_factor, ...
    alpha_eps, ...
    sigma_eps, ...
    options, ...
    "Reverse");

% Return reverse results to ascending concentration order.
Reverse_Branch = flipud(Reverse_Branch_descending);

%% =========================================================
%  ROBUST MULTISTART SELECTION AT EVERY CONCENTRATION
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Running robust multistart optimization\n');
fprintf('============================================================\n');

LL37_Binding = run_robust_multistart( ...
    config, ...
    peptide_conc_uM, ...
    Forward_Branch, ...
    Reverse_Branch, ...
    availability_safety_factor, ...
    alpha_eps, ...
    sigma_eps, ...
    objective_tie_tolerance, ...
    options);

%% =========================================================
%  POST-RUN JUMP DIAGNOSTICS  (added for investigation)
%  Uses only existing columns + config + alpha_eps (all in scope here)
%% =========================================================
sigma_max = config.sigma_max;
tol_rel   = 1e-4;                 % relative closeness that counts as "on the bound"
d = LL37_Binding;

SumSigma       = d.sigma_I + d.sigma_S;
TotalConstrGap = d.DynamicSigmaLimit - SumSigma;      % ~0 => total-density / availability bound active
sigmaS_maxGap  = sigma_max - d.sigma_S;               % ~0 => sigma_S pinned at sigma_max
sigmaI_maxGap  = sigma_max - d.sigma_I;
alphaS_hiGap   = (1 - alpha_eps) - d.alpha_1_S;       % ~0 => alpha_1_S pinned near 1
alphaI_hiGap   = (1 - alpha_eps) - d.alpha_1_I;

ActiveConstraint = strings(height(d),1);
for k = 1:height(d)
    flags = strings(0,1);
    if isfinite(TotalConstrGap(k)) && TotalConstrGap(k) <= tol_rel*max(d.DynamicSigmaLimit(k),eps)
        flags(end+1) = "sum=limit";   %#ok<AGROW>
    end
    if isfinite(sigmaS_maxGap(k)) && sigmaS_maxGap(k) <= tol_rel*sigma_max
        flags(end+1) = "sigmaS=max"; %#ok<AGROW>
    end
    if isfinite(sigmaI_maxGap(k)) && sigmaI_maxGap(k) <= tol_rel*sigma_max
        flags(end+1) = "sigmaI=max"; %#ok<AGROW>
    end
    if isfinite(alphaS_hiGap(k)) && alphaS_hiGap(k) <= 10*alpha_eps
        flags(end+1) = "alphaS~1";   %#ok<AGROW>
    end
    if isfinite(alphaI_hiGap(k)) && alphaI_hiGap(k) <= 10*alpha_eps
        flags(end+1) = "alphaI~1";   %#ok<AGROW>
    end
    if isempty(flags), ActiveConstraint(k) = "interior";
    else,             ActiveConstraint(k) = strjoin(flags, "+");
    end
end

LL37_Binding.SumSigma         = SumSigma;
LL37_Binding.TotalConstrGap   = TotalConstrGap;
LL37_Binding.ActiveConstraint = ActiveConstraint;

%% Focused report straddling the observed jump (3.0 - 3.6 microM)
mask = LL37_Binding.AMP_uM >= 3.0 & LL37_Binding.AMP_uM <= 3.6;
fprintf('\n--- Transition-region diagnostic (3.0 - 3.6 microM) ---\n');
disp(LL37_Binding(mask, { ...
    'AMP_uM','P_L_S','P_L_I','P_L_Total', ...
    'alpha_1_S','alpha_1_I','ActiveConstraint', ...
    'SelectedStartName','ForwardObjective','ReverseObjective', ...
    'ObjectiveDifference','BranchComparison'}));

%% =========================================================
%  PARAMETERS TABLE
%% =========================================================

Parameter = {
    'Output file'
    'Run type'
    'Peptide'
    'Cell density'
    'Fixed Na concentration'
    'Fixed Mg concentration'
    'Minimum AMP concentration'
    'Maximum AMP concentration'
    'Number of AMP concentrations'
    'AMP spacing'
    'Availability safety factor'
    'Sigma numerical cutoff'
    'Alpha numerical cutoff'
    'Objective tie tolerance'
    'Optimization algorithm'
    'Maximum iterations'
    'Maximum function evaluations'
    'Optimality tolerance'
    'Step tolerance'
    'Constraint tolerance'
    'LL-37 charge'
    'LL-37 residue number'
    'LL-37 peptide area'
    'LL-37 insertion energy'
    'LL-37 rupture threshold'
    'Lipid headgroup area'
    'Anionic lipid fraction'
    'Cell membrane area'
    'Equivalent peptide size'
    'Radius of gyration'
    'Peptide volume'
    };

Value = {
    output_file
    'Focused robust multistart diagnostic'
    'LL-37'
    cell_density_cells_per_mL
    na_fixed_mM
    mg_fixed_mM
    min(peptide_conc_uM)
    max(peptide_conc_uM)
    numel(peptide_conc_uM)
    0.05
    availability_safety_factor
    sigma_eps
    alpha_eps
    objective_tie_tolerance
    'sqp'
    max_iterations
    max_function_evaluations
    1e-10
    1e-12
    1e-10
    config.Q
    config.N
    config.Ap
    config.epsilon_I
    config.P_L_star
    config.a_l
    config.alpha
    config.A_cell
    config.R_eq
    config.R_g
    config.vp
    };

Unit = {
    ''
    ''
    ''
    'cells/mL'
    'mM'
    'mM'
    'microM'
    'microM'
    ''
    'microM'
    ''
    ''
    ''
    ''
    ''
    ''
    ''
    ''
    ''
    ''
    ''
    ''
    'nm^2'
    'kBT'
    ''
    'nm^2'
    ''
    'nm^2/cell'
    'nm'
    'nm'
    'nm^3'
    };

Parameters = table(Parameter, Value, Unit);

%% =========================================================
%  WRITE RESULTS
%% =========================================================

writetable( ...
    Parameters, ...
    output_file, ...
    'Sheet', 'Parameters');

% Keep this sheet name unchanged for the plotting script.
writetable( ...
    LL37_Binding, ...
    output_file, ...
    'Sheet', 'LL37_Binding');

writetable( ...
    Forward_Branch, ...
    output_file, ...
    'Sheet', 'Forward_Branch');

writetable( ...
    Reverse_Branch, ...
    output_file, ...
    'Sheet', 'Reverse_Branch');

%% =========================================================
%  FINAL SUMMARY
%% =========================================================

n_success = sum(LL37_Binding.Status == "OK");
n_failed = sum(LL37_Binding.Status ~= "OK");

fprintf('\n============================================================\n');
fprintf('Robust LL-37 diagnostic completed\n');
fprintf('============================================================\n');

fprintf('Successful points: %d/%d\n', ...
    n_success, ...
    height(LL37_Binding));

fprintf('Failed points:     %d/%d\n', ...
    n_failed, ...
    height(LL37_Binding));

if n_failed > 0

    failed_rows = LL37_Binding.Status ~= "OK";

    fprintf('\nFailed concentrations:\n');

    fprintf('  %.6e microM\n', ...
        LL37_Binding.AMP_uM(failed_rows));
end

fprintf('\nSelected-start counts:\n');

start_names = unique(LL37_Binding.SelectedStartName);

for name_idx = 1:numel(start_names)

    this_name = start_names(name_idx);

    fprintf('  %-20s %d\n', ...
        char(this_name), ...
        sum(LL37_Binding.SelectedStartName == this_name));
end

fprintf('\nWorkbook saved as:\n');
fprintf('  %s\n', output_file);

%% =========================================================
%  LOCAL FUNCTION: PREPARE CONFIGURATION
%% =========================================================

function config = prepare_configuration( ...
    config, ...
    cell_density_cells_per_mL, ...
    na_fixed_mM, ...
    mg_fixed_mM)

    config.N_cell = ...
        cell_density_cells_per_mL ...
        * config.conv_cells_per_mL_to_Ncell;

    na_fixed_M = na_fixed_mM / 1000;

    config.n1 = ...
        na_fixed_M ...
        * config.conv_M_to_molecules_per_nm3;

    config.n2 = ...
        mg_fixed_mM ...
        * config.conv_mM_to_molecules_per_nm3;

    config.kappa = ...
        kp(config.lB, config.n1, config.n2);

    [~, R_eq] = F_random_coil(config);

    config.R_eq = R_eq;
    config.R_g = R_eq / sqrt(6);

    config.vp = ...
        (4 * pi / 3) * config.R_g^3;
end

%% =========================================================
%  LOCAL FUNCTION: CONTINUATION SWEEP
%% =========================================================

function BindingTable = run_continuation_sweep( ...
    config, ...
    peptide_conc_uM, ...
    availability_safety_factor, ...
    alpha_eps, ...
    sigma_eps, ...
    options, ...
    sweep_name)

    n_amp = numel(peptide_conc_uM);

    sigma_I = NaN(n_amp, 1);
    sigma_S = NaN(n_amp, 1);

    alpha_1_I = NaN(n_amp, 1);
    alpha_1_S = NaN(n_amp, 1);

    P_L_I = NaN(n_amp, 1);
    P_L_S = NaN(n_amp, 1);
    P_L_Total = NaN(n_amp, 1);

    AvailableSigma = NaN(n_amp, 1);
    Available_P_L = NaN(n_amp, 1);
    DynamicSigmaLimit = NaN(n_amp, 1);

    ObjectiveValue = NaN(n_amp, 1);
    FinalObjectiveCheck = NaN(n_amp, 1);

    ExitFlag = NaN(n_amp, 1);
    Iterations = NaN(n_amp, 1);
    FunctionCount = NaN(n_amp, 1);
    SelectedStart = NaN(n_amp, 1);

    Status = strings(n_amp, 1);

    lower_bounds = [ ...
        sigma_eps, ...
        sigma_eps, ...
        alpha_eps, ...
        alpha_eps];

    upper_bounds = [ ...
        config.sigma_max, ...
        config.sigma_max, ...
        1 - alpha_eps, ...
        1 - alpha_eps];

    A_constraint = [1, 1, 0, 0];

    last_successful_guess = NaN(1, 4);
    has_successful_solution = false;

    for amp_idx = 1:n_amp

        amp_uM = peptide_conc_uM(amp_idx);

        amp_internal = ...
            amp_uM ...
            * config.conv_uM_to_molecules_per_nm3;

        available_sigma = ...
            amp_internal ...
            * config.V ...
            / (config.N_cell * config.A_cell);

        dynamic_sigma_limit = min( ...
            config.sigma_max, ...
            availability_safety_factor * available_sigma);

        AvailableSigma(amp_idx) = available_sigma;
        Available_P_L(amp_idx) = available_sigma * config.a_l;
        DynamicSigmaLimit(amp_idx) = dynamic_sigma_limit;

        if ~isfinite(dynamic_sigma_limit) || ...
                dynamic_sigma_limit <= 2 * sigma_eps

            Status(amp_idx) = "INSUFFICIENT_AVAILABILITY";
            continue;
        end

        objective_function = @(vars) F_total( ...
            vars(1), ...
            vars(2), ...
            vars(3), ...
            vars(4), ...
            amp_internal, ...
            config);

        density_floor = max( ...
            sigma_eps, ...
            1e-8 * dynamic_sigma_limit);

        if has_successful_solution

            starting_points = make_feasible_start( ...
                last_successful_guess, ...
                dynamic_sigma_limit, ...
                config.alpha, ...
                alpha_eps, ...
                density_floor);

            start_labels = "Continuation";

        else

            [starting_points, start_labels] = ...
                build_standard_starts( ...
                config, ...
                dynamic_sigma_limit, ...
                alpha_eps, ...
                density_floor);
        end

        result = optimize_from_starts( ...
            objective_function, ...
            starting_points, ...
            start_labels, ...
            A_constraint, ...
            dynamic_sigma_limit, ...
            lower_bounds, ...
            upper_bounds, ...
            options);

        if result.valid

            last_successful_guess = result.solution;
            has_successful_solution = true;

            sigma_I(amp_idx) = result.solution(1);
            sigma_S(amp_idx) = result.solution(2);

            alpha_1_I(amp_idx) = result.solution(3);
            alpha_1_S(amp_idx) = result.solution(4);

            P_L_I(amp_idx) = sigma_I(amp_idx) * config.a_l;
            P_L_S(amp_idx) = sigma_S(amp_idx) * config.a_l;

            P_L_Total(amp_idx) = ...
                P_L_I(amp_idx) + P_L_S(amp_idx);

            ObjectiveValue(amp_idx) = result.objective;
            FinalObjectiveCheck(amp_idx) = result.objective_check;

            ExitFlag(amp_idx) = result.exitflag;
            Iterations(amp_idx) = result.iterations;
            FunctionCount(amp_idx) = result.function_count;

            if amp_idx == 1
                SelectedStart(amp_idx) = result.start_index;
            else
                SelectedStart(amp_idx) = 0;
            end

            Status(amp_idx) = "OK";

        else

            Status(amp_idx) = "OPTIMIZATION_FAILED";
        end

        fprintf([ ...
            '%s: [AMP] = %.6f microM, ' ...
            'P/L_Total = %.6e, status = %s\n'], ...
            sweep_name, ...
            amp_uM, ...
            P_L_Total(amp_idx), ...
            Status(amp_idx));
    end

    Peptide = repmat("LL-37", n_amp, 1);
    AMP_uM = peptide_conc_uM(:);

    RuptureThreshold_P_L = ...
        repmat(config.P_L_star, n_amp, 1);

    BindingTable = table( ...
        Peptide, ...
        AMP_uM, ...
        sigma_I, ...
        sigma_S, ...
        alpha_1_I, ...
        alpha_1_S, ...
        P_L_I, ...
        P_L_S, ...
        P_L_Total, ...
        RuptureThreshold_P_L, ...
        AvailableSigma, ...
        Available_P_L, ...
        DynamicSigmaLimit, ...
        ObjectiveValue, ...
        FinalObjectiveCheck, ...
        ExitFlag, ...
        Iterations, ...
        FunctionCount, ...
        SelectedStart, ...
        Status);
end

%% =========================================================
%  LOCAL FUNCTION: ROBUST MULTISTART
%% =========================================================

function BindingTable = run_robust_multistart( ...
    config, ...
    peptide_conc_uM, ...
    ForwardTable, ...
    ReverseTable, ...
    availability_safety_factor, ...
    alpha_eps, ...
    sigma_eps, ...
    objective_tie_tolerance, ...
    options)

    n_amp = numel(peptide_conc_uM);

    if height(ForwardTable) ~= n_amp || ...
            height(ReverseTable) ~= n_amp

        error('Branch tables do not match the concentration grid.');
    end

    sigma_I = NaN(n_amp, 1);
    sigma_S = NaN(n_amp, 1);

    alpha_1_I = NaN(n_amp, 1);
    alpha_1_S = NaN(n_amp, 1);

    P_L_I = NaN(n_amp, 1);
    P_L_S = NaN(n_amp, 1);
    P_L_Total = NaN(n_amp, 1);

    AvailableSigma = NaN(n_amp, 1);
    Available_P_L = NaN(n_amp, 1);
    DynamicSigmaLimit = NaN(n_amp, 1);

    ObjectiveValue = NaN(n_amp, 1);
    FinalObjectiveCheck = NaN(n_amp, 1);

    ExitFlag = NaN(n_amp, 1);
    Iterations = NaN(n_amp, 1);
    FunctionCount = NaN(n_amp, 1);

    SelectedStart = NaN(n_amp, 1);
    SelectedStartName = strings(n_amp, 1);

    ForwardObjective = ForwardTable.FinalObjectiveCheck;
    ReverseObjective = ReverseTable.FinalObjectiveCheck;

    ObjectiveDifference = ...
        ForwardObjective - ReverseObjective;

    BranchComparison = strings(n_amp, 1);
    Status = strings(n_amp, 1);

    lower_bounds = [ ...
        sigma_eps, ...
        sigma_eps, ...
        alpha_eps, ...
        alpha_eps];

    upper_bounds = [ ...
        config.sigma_max, ...
        config.sigma_max, ...
        1 - alpha_eps, ...
        1 - alpha_eps];

    A_constraint = [1, 1, 0, 0];

    for amp_idx = 1:n_amp

        amp_uM = peptide_conc_uM(amp_idx);

        amp_internal = ...
            amp_uM ...
            * config.conv_uM_to_molecules_per_nm3;

        available_sigma = ...
            amp_internal ...
            * config.V ...
            / (config.N_cell * config.A_cell);

        dynamic_sigma_limit = min( ...
            config.sigma_max, ...
            availability_safety_factor * available_sigma);

        AvailableSigma(amp_idx) = available_sigma;
        Available_P_L(amp_idx) = available_sigma * config.a_l;
        DynamicSigmaLimit(amp_idx) = dynamic_sigma_limit;

        if ~isfinite(dynamic_sigma_limit) || ...
                dynamic_sigma_limit <= 2 * sigma_eps

            Status(amp_idx) = "INSUFFICIENT_AVAILABILITY";
            SelectedStartName(amp_idx) = "None";
            continue;
        end

        objective_function = @(vars) F_total( ...
            vars(1), ...
            vars(2), ...
            vars(3), ...
            vars(4), ...
            amp_internal, ...
            config);

        density_floor = max( ...
            sigma_eps, ...
            1e-8 * dynamic_sigma_limit);

        [standard_starts, standard_labels] = ...
            build_standard_starts( ...
            config, ...
            dynamic_sigma_limit, ...
            alpha_eps, ...
            density_floor);

        starting_points = standard_starts;
        start_labels = standard_labels;

        if ForwardTable.Status(amp_idx) == "OK"

            forward_start = [ ...
                ForwardTable.sigma_I(amp_idx), ...
                ForwardTable.sigma_S(amp_idx), ...
                ForwardTable.alpha_1_I(amp_idx), ...
                ForwardTable.alpha_1_S(amp_idx)];

            forward_start = make_feasible_start( ...
                forward_start, ...
                dynamic_sigma_limit, ...
                config.alpha, ...
                alpha_eps, ...
                density_floor);

            starting_points = [
                forward_start
                starting_points
                ];

            start_labels = [
                "Forward branch"
                start_labels
                ];
        end

        if ReverseTable.Status(amp_idx) == "OK"

            reverse_start = [ ...
                ReverseTable.sigma_I(amp_idx), ...
                ReverseTable.sigma_S(amp_idx), ...
                ReverseTable.alpha_1_I(amp_idx), ...
                ReverseTable.alpha_1_S(amp_idx)];

            reverse_start = make_feasible_start( ...
                reverse_start, ...
                dynamic_sigma_limit, ...
                config.alpha, ...
                alpha_eps, ...
                density_floor);

            starting_points = [
                reverse_start
                starting_points
                ];

            start_labels = [
                "Reverse branch"
                start_labels
                ];
        end

        result = optimize_from_starts( ...
            objective_function, ...
            starting_points, ...
            start_labels, ...
            A_constraint, ...
            dynamic_sigma_limit, ...
            lower_bounds, ...
            upper_bounds, ...
            options);

        if result.valid

            sigma_I(amp_idx) = result.solution(1);
            sigma_S(amp_idx) = result.solution(2);

            alpha_1_I(amp_idx) = result.solution(3);
            alpha_1_S(amp_idx) = result.solution(4);

            P_L_I(amp_idx) = sigma_I(amp_idx) * config.a_l;
            P_L_S(amp_idx) = sigma_S(amp_idx) * config.a_l;

            P_L_Total(amp_idx) = ...
                P_L_I(amp_idx) + P_L_S(amp_idx);

            ObjectiveValue(amp_idx) = result.objective;
            FinalObjectiveCheck(amp_idx) = result.objective_check;

            ExitFlag(amp_idx) = result.exitflag;
            Iterations(amp_idx) = result.iterations;
            FunctionCount(amp_idx) = result.function_count;

            SelectedStart(amp_idx) = result.start_index;
            SelectedStartName(amp_idx) = result.start_label;

            Status(amp_idx) = "OK";

        else

            SelectedStartName(amp_idx) = "None";
            Status(amp_idx) = "OPTIMIZATION_FAILED";
        end

        if isfinite(ForwardObjective(amp_idx)) && ...
                isfinite(ReverseObjective(amp_idx))

            if abs(ObjectiveDifference(amp_idx)) <= ...
                    objective_tie_tolerance

                BranchComparison(amp_idx) = "Equivalent";

            elseif ObjectiveDifference(amp_idx) < 0

                BranchComparison(amp_idx) = "Forward lower";

            else

                BranchComparison(amp_idx) = "Reverse lower";
            end

        elseif isfinite(ForwardObjective(amp_idx))

            BranchComparison(amp_idx) = "Forward only";

        elseif isfinite(ReverseObjective(amp_idx))

            BranchComparison(amp_idx) = "Reverse only";

        else

            BranchComparison(amp_idx) = "Neither";
        end

        fprintf([ ...
            'Robust: [AMP] = %.6f microM, ' ...
            'P/L_Total = %.6e, start = %s, status = %s\n'], ...
            amp_uM, ...
            P_L_Total(amp_idx), ...
            SelectedStartName(amp_idx), ...
            Status(amp_idx));
    end

    Peptide = repmat("LL-37", n_amp, 1);
    AMP_uM = peptide_conc_uM(:);

    RuptureThreshold_P_L = ...
        repmat(config.P_L_star, n_amp, 1);

    BindingTable = table( ...
        Peptide, ...
        AMP_uM, ...
        sigma_I, ...
        sigma_S, ...
        alpha_1_I, ...
        alpha_1_S, ...
        P_L_I, ...
        P_L_S, ...
        P_L_Total, ...
        RuptureThreshold_P_L, ...
        AvailableSigma, ...
        Available_P_L, ...
        DynamicSigmaLimit, ...
        ObjectiveValue, ...
        FinalObjectiveCheck, ...
        ExitFlag, ...
        Iterations, ...
        FunctionCount, ...
        SelectedStart, ...
        SelectedStartName, ...
        ForwardObjective, ...
        ReverseObjective, ...
        ObjectiveDifference, ...
        BranchComparison, ...
        Status);
end

%% =========================================================
%  LOCAL FUNCTION: BUILD STANDARD STARTS
%% =========================================================

function [starting_points, start_labels] = ...
    build_standard_starts( ...
    config, ...
    dynamic_sigma_limit, ...
    alpha_eps, ...
    density_floor)

    start_balanced = make_feasible_start( ...
        [ ...
        0.10 * dynamic_sigma_limit, ...
        0.10 * dynamic_sigma_limit, ...
        config.alpha, ...
        config.alpha], ...
        dynamic_sigma_limit, ...
        config.alpha, ...
        alpha_eps, ...
        density_floor);

    start_surface = make_feasible_start( ...
        [ ...
        0.02 * dynamic_sigma_limit, ...
        0.75 * dynamic_sigma_limit, ...
        config.alpha, ...
        min(config.alpha + 0.10, 1 - alpha_eps)], ...
        dynamic_sigma_limit, ...
        config.alpha, ...
        alpha_eps, ...
        density_floor);

    start_inserted = make_feasible_start( ...
        [ ...
        0.75 * dynamic_sigma_limit, ...
        0.02 * dynamic_sigma_limit, ...
        min(config.alpha + 0.10, 1 - alpha_eps), ...
        config.alpha], ...
        dynamic_sigma_limit, ...
        config.alpha, ...
        alpha_eps, ...
        density_floor);

    start_dilute = make_feasible_start( ...
        [ ...
        0.01 * dynamic_sigma_limit, ...
        0.01 * dynamic_sigma_limit, ...
        config.alpha, ...
        config.alpha], ...
        dynamic_sigma_limit, ...
        config.alpha, ...
        alpha_eps, ...
        density_floor);

    starting_points = [
        start_balanced
        start_surface
        start_inserted
        start_dilute
        ];

    start_labels = [
        "Balanced"
        "Surface dominated"
        "Inserted dominated"
        "Dilute"
        ];
end

%% =========================================================
%  LOCAL FUNCTION: OPTIMIZE FROM STARTS
%% =========================================================

function result = optimize_from_starts( ...
    objective_function, ...
    starting_points, ...
    start_labels, ...
    A_constraint, ...
    dynamic_sigma_limit, ...
    lower_bounds, ...
    upper_bounds, ...
    options)

    result.valid = false;
    result.solution = NaN(1, 4);
    result.objective = Inf;
    result.objective_check = Inf;
    result.exitflag = NaN;
    result.iterations = NaN;
    result.function_count = NaN;
    result.start_index = NaN;
    result.start_label = "None";

    for start_idx = 1:size(starting_points, 1)

        initial_guess = starting_points(start_idx, :);

        try

            initial_objective = ...
                objective_function(initial_guess);

        catch

            initial_objective = NaN;
        end

        if ~isfinite(initial_objective)
            continue;
        end

        try

            [candidate_solution, ...
                candidate_objective, ...
                candidate_exitflag, ...
                candidate_output] = ...
                fmincon( ...
                objective_function, ...
                initial_guess, ...
                A_constraint, ...
                dynamic_sigma_limit, ...
                [], ...
                [], ...
                lower_bounds, ...
                upper_bounds, ...
                [], ...
                options);

            candidate_objective_check = ...
                objective_function(candidate_solution);

        catch

            candidate_solution = NaN(1, 4);
            candidate_objective = NaN;
            candidate_objective_check = NaN;
            candidate_exitflag = -999;

            candidate_output.iterations = NaN;
            candidate_output.funcCount = NaN;
        end

        candidate_valid = ...
            candidate_exitflag > 0 && ...
            all(isfinite(candidate_solution)) && ...
            isfinite(candidate_objective) && ...
            isfinite(candidate_objective_check) && ...
            all(candidate_solution >= ...
                lower_bounds - 1e-10) && ...
            all(candidate_solution <= ...
                upper_bounds + 1e-10) && ...
            sum(candidate_solution(1:2)) <= ...
                dynamic_sigma_limit + 1e-10;

        if candidate_valid && ...
                candidate_objective_check < ...
                result.objective_check

            result.valid = true;
            result.solution = candidate_solution;
            result.objective = candidate_objective;

            result.objective_check = ...
                candidate_objective_check;

            result.exitflag = candidate_exitflag;

            result.iterations = ...
                candidate_output.iterations;

            result.function_count = ...
                candidate_output.funcCount;

            result.start_index = start_idx;
            result.start_label = start_labels(start_idx);
        end
    end
end

%% =========================================================
%  LOCAL FUNCTION: MAKE START FEASIBLE
%% =========================================================

function feasible_start = make_feasible_start( ...
    proposed_start, ...
    dynamic_sigma_limit, ...
    default_alpha, ...
    alpha_eps, ...
    density_floor)

    feasible_start = proposed_start;

    if any(~isfinite(feasible_start(1:2)))

        feasible_start(1:2) = ...
            [0.05, 0.05] * dynamic_sigma_limit;
    end

    feasible_start(1:2) = ...
        max(feasible_start(1:2), density_floor);

    density_sum = sum(feasible_start(1:2));

    maximum_starting_density = ...
        0.90 * dynamic_sigma_limit;

    if density_sum >= maximum_starting_density

        feasible_start(1:2) = ...
            feasible_start(1:2) ...
            * maximum_starting_density ...
            / density_sum;
    end

    feasible_start(1:2) = ...
        max(feasible_start(1:2), density_floor);

    density_sum = sum(feasible_start(1:2));

    if density_sum >= dynamic_sigma_limit

        feasible_start(1:2) = ...
            [0.25, 0.25] * dynamic_sigma_limit;
    end

    if any(~isfinite(feasible_start(3:4)))

        feasible_start(3:4) = ...
            [default_alpha, default_alpha];
    end

    feasible_start(3:4) = ...
        max(feasible_start(3:4), alpha_eps);

    feasible_start(3:4) = ...
        min(feasible_start(3:4), ...
        1 - alpha_eps);
end