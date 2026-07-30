%% Generate_Binding_Curves_Cytoplasmic.m
% Generates binding-isotherm data for the cytoplasmic membrane model:
%
%   (a) Melittin
%   (b) LL-37
%
% Fixed reference conditions:
%   Bacterial cell density = 1e5 cells/mL
%   [Na+]  = 100 mM
%   [Mg2+] = 1 mM
%
% Quantities calculated:
%   P/L_I     : inserted peptide contribution
%   P/L_S     : surface-bound peptide contribution
%   P/L_Total : total peptide-to-lipid ratio
%
% Peptide-specific rupture thresholds:
%   Melittin: config.P_L_star = 0.02
%   LL-37:    config.P_L_star = 0.003
%
% The peptide-availability constraint is enforced at every AMP
% concentration:
%
%   sigma_I + sigma_S <= min(sigma_max, available_sigma)
%
% Several feasible initial guesses are tested at each AMP concentration.
% The successfully converged solution with the lowest free energy is retained.
%
% No figure is produced.
%
% Output:
%   Binding_Curves_Cytoplasmic_Na100mM_Mg1mM.xlsx
%
% Sheets:
%   Parameters
%   Melittin_Binding
%   LL37_Binding

clear;
clc;

%% =========================================================
%  GLOBAL SETTINGS
%% =========================================================

output_file = ...
    'Binding_Curves_Cytoplasmic_Na100mM_Mg1mM.xlsx';

% Fixed environmental conditions.
cell_density_cells_per_mL = 1e5;
na_fixed_mM = 100;
mg_fixed_mM = 1;

% Peptide concentration range in microM.
%
% The logarithmic range provides dense resolution at low AMP
% concentrations while extending to the high-concentration regime.
%peptide_conc_uM = logspace(-6, 2, 150);

peptide_conc_uM = logspace(-5, 1, 100);

% Small factor preventing the optimizer from reaching the exact
% peptide-availability boundary, where logarithmic free-energy
% terms may become singular.
availability_safety_factor = 0.999;

%% =========================================================
%  OPTIMIZATION SETTINGS
%% =========================================================

options = optimoptions( ...
    'fmincon', ...
    'Display', 'off', ...
    'Algorithm', 'sqp', ...
    'MaxIterations', 2000, ...
    'MaxFunctionEvaluations', 20000, ...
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
%  LOAD PEPTIDE CONFIGURATIONS
%% =========================================================

config_Melittin = get_config_melittin_nm();
config_LL37 = get_config_LL37_nm();

%% =========================================================
%  PREPARE MELITTIN CONFIGURATION
%% =========================================================

config_Melittin = prepare_configuration( ...
    config_Melittin, ...
    cell_density_cells_per_mL, ...
    na_fixed_mM, ...
    mg_fixed_mM);

%% =========================================================
%  PREPARE LL-37 CONFIGURATION
%% =========================================================

config_LL37 = prepare_configuration( ...
    config_LL37, ...
    cell_density_cells_per_mL, ...
    na_fixed_mM, ...
    mg_fixed_mM);

%% =========================================================
%  RUN MELITTIN
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Generating cytoplasmic-membrane binding data for Melittin\n');
fprintf('============================================================\n');

Melittin_Binding = run_binding_curve( ...
    config_Melittin, ...
    'Melittin', ...
    peptide_conc_uM, ...
    availability_safety_factor, ...
    options);

%% =========================================================
%  RUN LL-37
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Generating cytoplasmic-membrane binding data for LL-37\n');
fprintf('============================================================\n');

LL37_Binding = run_binding_curve( ...
    config_LL37, ...
    'LL-37', ...
    peptide_conc_uM, ...
    availability_safety_factor, ...
    options);

%% =========================================================
%  PARAMETERS TABLE
%% =========================================================

Parameter = {
    'Output file'
    'Cell density'
    'Fixed Na concentration'
    'Fixed Mg concentration'
    'Minimum AMP concentration'
    'Maximum AMP concentration'
    'Number of AMP concentrations'
    'AMP grid type'
    'Availability safety factor'
    'Optimization algorithm'
    'Maximum iterations'
    'Maximum function evaluations'
    'Optimality tolerance'
    'Step tolerance'
    'Constraint tolerance'
    'Melittin Q'
    'Melittin N'
    'Melittin peptide area'
    'Melittin insertion energy'
    'Melittin rupture threshold'
    'Melittin lipid headgroup area'
    'Melittin anionic lipid fraction'
    'Melittin cell area'
    'Melittin R_eq'
    'Melittin R_g'
    'Melittin peptide volume'
    'LL-37 Q'
    'LL-37 N'
    'LL-37 peptide area'
    'LL-37 insertion energy'
    'LL-37 rupture threshold'
    'LL-37 lipid headgroup area'
    'LL-37 anionic lipid fraction'
    'LL-37 cell area'
    'LL-37 R_eq'
    'LL-37 R_g'
    'LL-37 peptide volume'
    };

Value = {
    output_file
    cell_density_cells_per_mL
    na_fixed_mM
    mg_fixed_mM
    min(peptide_conc_uM)
    max(peptide_conc_uM)
    numel(peptide_conc_uM)
    'logarithmic'
    availability_safety_factor
    'sqp'
    2000
    20000
    1e-10
    1e-12
    1e-10
    config_Melittin.Q
    config_Melittin.N
    config_Melittin.Ap
    config_Melittin.epsilon_I
    config_Melittin.P_L_star
    config_Melittin.a_l
    config_Melittin.alpha
    config_Melittin.A_cell
    config_Melittin.R_eq
    config_Melittin.R_g
    config_Melittin.vp
    config_LL37.Q
    config_LL37.N
    config_LL37.Ap
    config_LL37.epsilon_I
    config_LL37.P_L_star
    config_LL37.a_l
    config_LL37.alpha
    config_LL37.A_cell
    config_LL37.R_eq
    config_LL37.R_g
    config_LL37.vp
    };

Unit = {
    ''
    'cells/mL'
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
%  WRITE EXCEL WORKBOOK
%% =========================================================

fprintf('\nWriting results to %s...\n', output_file);

writetable( ...
    Parameters, ...
    output_file, ...
    'Sheet', 'Parameters');

writetable( ...
    Melittin_Binding, ...
    output_file, ...
    'Sheet', 'Melittin_Binding');

writetable( ...
    LL37_Binding, ...
    output_file, ...
    'Sheet', 'LL37_Binding');

%% =========================================================
%  FINAL SUMMARY
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Cytoplasmic-membrane binding calculation completed\n');
fprintf('============================================================\n');

fprintf('Fixed cell density = %.1e cells/mL\n', ...
    cell_density_cells_per_mL);

fprintf('Fixed [Na+]  = %.1f mM\n', ...
    na_fixed_mM);

fprintf('Fixed [Mg2+] = %.1f mM\n', ...
    mg_fixed_mM);

fprintf('\nSuccessful Melittin points: %d/%d\n', ...
    sum(Melittin_Binding.Status == "OK"), ...
    height(Melittin_Binding));

fprintf('Successful LL-37 points:    %d/%d\n', ...
    sum(LL37_Binding.Status == "OK"), ...
    height(LL37_Binding));

fprintf('\nWorkbook saved as:\n');
fprintf('  %s\n', output_file);

%% =========================================================
%  LOCAL FUNCTION: PREPARE ONE CONFIGURATION
%% =========================================================

function config = prepare_configuration( ...
    config, cell_density_cells_per_mL, ...
    na_fixed_mM, mg_fixed_mM)

    %% Convert cell density to total cells in the 1 L system

    config.N_cell = ...
        cell_density_cells_per_mL ...
        * config.conv_cells_per_mL_to_Ncell;

    %% Convert salt concentrations to molecules/nm^3

    na_fixed_M = na_fixed_mM / 1000;

    config.n1 = ...
        na_fixed_M ...
        * config.conv_M_to_molecules_per_nm3;

    config.n2 = ...
        mg_fixed_mM ...
        * config.conv_mM_to_molecules_per_nm3;

    %% Calculate inverse Debye length

    config.kappa = ...
        kp(config.lB, config.n1, config.n2);

    %% Calculate random-coil dimensions and peptide volume

    [~, R_eq] = F_random_coil(config);

    R_g = R_eq / sqrt(6);

    config.R_eq = R_eq;
    config.R_g = R_g;

    config.vp = ...
        (4 * pi / 3) * R_g^3;
end

%% =========================================================
%  LOCAL FUNCTION: RUN BINDING CURVE FOR ONE PEPTIDE
%% =========================================================

function BindingTable = run_binding_curve( ...
    config, peptide_name, peptide_conc_uM, ...
    availability_safety_factor, options)

    n_amp = numel(peptide_conc_uM);

    %% Preallocate outputs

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
    ExitFlag = NaN(n_amp, 1);
    Iterations = NaN(n_amp, 1);
    FunctionCount = NaN(n_amp, 1);
    SelectedStart = NaN(n_amp, 1);

    Status = strings(n_amp, 1);

    %% Optimization bounds

alpha_eps = 1e-4;

lower_bounds = [ ...
    0, ...
    0, ...
    alpha_eps, ...
    alpha_eps];

upper_bounds = [ ...
    config.sigma_max, ...
    config.sigma_max, ...
    1 - alpha_eps, ...
    1 - alpha_eps];

    A_constraint = [1, 1, 0, 0];

    %% Initial continuation state

    current_guess = [ ...
        0, ...
        0, ...
        config.alpha, ...
        config.alpha];

    %% AMP loop

    for amp_idx = 1:n_amp

        amp_uM = peptide_conc_uM(amp_idx);

        amp_internal = ...
            amp_uM ...
            * config.conv_uM_to_molecules_per_nm3;

        %% Available peptide density

        available_sigma = ...
            amp_internal ...
            * config.V ...
            / (config.N_cell * config.A_cell);

        dynamic_sigma_limit = min( ...
            config.sigma_max, ...
            availability_safety_factor * available_sigma);

        AvailableSigma(amp_idx) = available_sigma;

        Available_P_L(amp_idx) = ...
            available_sigma * config.a_l;

        DynamicSigmaLimit(amp_idx) = ...
            dynamic_sigma_limit;

        %% Handle invalid availability

        if ~isfinite(dynamic_sigma_limit) || ...
                dynamic_sigma_limit <= 0

            Status(amp_idx) = "INVALID_AVAILABILITY";

            fprintf(['  %s: [AMP] = %.4e microM, ' ...
                'invalid peptide availability\n'], ...
                peptide_name, ...
                amp_uM);

            continue;
        end

        %% Objective function

        objective_function = @(vars) F_total( ...
            vars(1), ...
            vars(2), ...
            vars(3), ...
            vars(4), ...
            amp_internal, ...
            config);

        %% Construct feasible starting points

current_guess = make_feasible_start( ...
    current_guess, ...
    dynamic_sigma_limit, ...
    config.alpha, ...
    alpha_eps);

        start_1 = current_guess;

        % Low-density balanced start.
start_2 = make_feasible_start( ...
    [ ...
    0.05 * dynamic_sigma_limit, ...
    0.05 * dynamic_sigma_limit, ...
    config.alpha, ...
    config.alpha], ...
    dynamic_sigma_limit, ...
    config.alpha, ...
    alpha_eps);

        % Surface-biased start.
        %start_3 = make_feasible_start( ...
        %    [ ...
        %    0.05 * dynamic_sigma_limit, ...
        %    0.80 * dynamic_sigma_limit, ...
        %    config.alpha, ...
        %    min(1, config.alpha + 0.2)], ...
        %    dynamic_sigma_limit, ...
        %    config.alpha);

        % Insertion-biased start.
        %start_4 = make_feasible_start( ...
        %    [ ...
        %    0.80 * dynamic_sigma_limit, ...
        %    0.05 * dynamic_sigma_limit, ...
        %    min(1, config.alpha + 0.2), ...
        %    config.alpha], ...
        %    dynamic_sigma_limit, ...
        %    config.alpha);

        starting_points = [
            start_1
            start_2
            %start_3
            %start_4
            ];

        %% Run all starting points and retain lowest free energy

        best_solution = NaN(1, 4);
        best_objective = Inf;
        best_exitflag = NaN;
        best_iterations = NaN;
        best_function_count = NaN;
        best_start_index = NaN;

        for start_idx = 1:size(starting_points, 1)

            initial_guess = starting_points(start_idx, :);

            try

                [candidate_solution, candidate_objective, ...
                    candidate_exitflag, candidate_output] = ...
                    fmincon( ...
                    objective_function, ...
                    initial_guess, ...
                    A_constraint, ...
                    dynamic_sigma_limit, ...
                    [], [], ...
                    lower_bounds, ...
                    upper_bounds, ...
                    [], ...
                    options);

            catch

                candidate_solution = NaN(1, 4);
                candidate_objective = NaN;
                candidate_exitflag = -999;

                candidate_output.iterations = NaN;
                candidate_output.funcCount = NaN;
            end

            candidate_valid = ...
                candidate_exitflag > 0 && ...
                all(isfinite(candidate_solution)) && ...
                isfinite(candidate_objective) && ...
                all(candidate_solution >= lower_bounds - 1e-10) && ...
                all(candidate_solution <= upper_bounds + 1e-10) && ...
                sum(candidate_solution(1:2)) <= ...
                    dynamic_sigma_limit + 1e-10;

            if candidate_valid && ...
                    candidate_objective < best_objective

                best_solution = candidate_solution;
                best_objective = candidate_objective;
                best_exitflag = candidate_exitflag;

                best_iterations = ...
                    candidate_output.iterations;

                best_function_count = ...
                    candidate_output.funcCount;

                best_start_index = start_idx;
            end
        end

        %% Save result

        if all(isfinite(best_solution))

            current_guess = best_solution;

            sigma_I(amp_idx) = best_solution(1);
            sigma_S(amp_idx) = best_solution(2);

            alpha_1_I(amp_idx) = best_solution(3);
            alpha_1_S(amp_idx) = best_solution(4);

            P_L_I(amp_idx) = ...
                sigma_I(amp_idx) * config.a_l;

            P_L_S(amp_idx) = ...
                sigma_S(amp_idx) * config.a_l;

            P_L_Total(amp_idx) = ...
                P_L_I(amp_idx) + P_L_S(amp_idx);

            ObjectiveValue(amp_idx) = best_objective;
            ExitFlag(amp_idx) = best_exitflag;
            Iterations(amp_idx) = best_iterations;
            FunctionCount(amp_idx) = best_function_count;
            SelectedStart(amp_idx) = best_start_index;

            Status(amp_idx) = "OK";

        else

            current_guess = [ ...
                0, ...
                0, ...
                config.alpha, ...
                config.alpha];

            Status(amp_idx) = "OPTIMIZATION_FAILED";
        end

        fprintf([ ...
            '  %s: [AMP] = %.4e microM, ' ...
            'P/L_I = %.6e, P/L_S = %.6e, ' ...
            'P/L_Total = %.6e, available P/L = %.6e, ' ...
            'status = %s\n'], ...
            peptide_name, ...
            amp_uM, ...
            P_L_I(amp_idx), ...
            P_L_S(amp_idx), ...
            P_L_Total(amp_idx), ...
            Available_P_L(amp_idx), ...
            Status(amp_idx));
    end

    %% Build output table

    Peptide = repmat(string(peptide_name), n_amp, 1);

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
        ExitFlag, ...
        Iterations, ...
        FunctionCount, ...
        SelectedStart, ...
        Status);
end

%% =========================================================
%  LOCAL FUNCTION: MAKE STARTING POINT FEASIBLE
%% =========================================================

function feasible_start = make_feasible_start( ...
    proposed_start, dynamic_sigma_limit, ...
    default_alpha, alpha_eps)

    feasible_start = proposed_start;

    %% Restrict peptide densities to nonnegative values

    feasible_start(1:2) = ...
        max(feasible_start(1:2), 0);

    %% Enforce total peptide-density constraint

    density_sum = sum(feasible_start(1:2));

    if density_sum > dynamic_sigma_limit && density_sum > 0

        rescaling_factor = ...
            0.95 * dynamic_sigma_limit / density_sum;

        feasible_start(1:2) = ...
            feasible_start(1:2) * rescaling_factor;
    end

    %% Keep lipid fractions away from singular boundaries

    feasible_start(3:4) = ...
        max(feasible_start(3:4), alpha_eps);

    feasible_start(3:4) = ...
        min(feasible_start(3:4), 1 - alpha_eps);

    %% Replace invalid lipid fractions

    if any(~isfinite(feasible_start(3:4)))

        feasible_start(3:4) = ...
            [default_alpha, default_alpha];
    end
end