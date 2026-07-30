%% Protegrin_mode_dependent_EpepB_data.m
% Data generation for mode-dependent peptide-brush attraction sensitivity.
%
% Panel A: QNp/N0 vs [AMP], sweep EpepB_pri, fixed EpepB_ter
% Panel B: QNp/N0 vs [AMP], sweep EpepB_ter, fixed EpepB_pri
% Panel C: phi_p   vs [AMP], sweep EpepB_ter, fixed EpepB_pri
%
% No figure section here. This script only saves Excel data.

clear; clc;

%% Build the Protegrin configuration

config.NA = 6.023e23;              % Avogadro's number
config.V = 1e24;                   % Volume of 1 L in nm^3
config.conv = config.NA * 1e-30;   % uM -> molecules/nm^3
config.convMg = config.NA * 1e-27; % mM -> molecules/nm^3
config.convCt = 1e-21;             % cells/mL -> cells/nm^3
config.Ct = 1e5 * config.convCt;

config.lB = 0.7;                   % Bjerrum length in nm
config.aLPS = 1.66;                % LPS cross-sectional area in nm^2
config.a = 0.644;                  % lattice site length in nm
config.KA = 240 / 4.114;           % area stretch modulus in kBT/nm^2

config.n1mol = 0.1;                % background salt concentration in M
config.n1 = config.n1mol * config.NA * 1e-24;

config.del1 = 0.3;
config.del2 = 0.25;
config.delp = 0.4;

config.r1 = 0.34;
config.r2 = 0.43;
config.v1 = (4/3) * pi * config.r1^3;
config.v2 = (4/3) * pi * config.r2^3;

config.Ab = 1.2e7;
config.c = 0.8;
config.b = 0.5;

config.h1 = 3;
config.h2 = 2.5;

config.Npp = 18;
config.dp = 0.35;
config.alpha = 3/5;

config.db = 0.85;
config.Nb = @(nr) 4 * nr + 12;
config.S = 4;
config.nr = 15;

%% Peptide parameters

Q = 6;
%Omega = 3;
Omega = 4;
%H = -13;                           % hydrophobic energy in kBT
H = -12;
config.c_bilayer = 0.5;

%% Fixed divalent ion concentration

mg_current = 1;                    % mM
n2 = mg_current * config.convMg;

%% AMP concentration range

p_con_log = logspace(log10(0.0001 * config.conv), log10(5.0 * config.conv), 35);
p_con_linear = (6.0 * config.conv) : (0.5 * config.conv) : (20.0 * config.conv);
p_con_range = [p_con_log, p_con_linear];

new_p_con_range = p_con_range / config.conv;  % uM

num_p = length(p_con_range);

%% Mode-dependent epsilon sweeps

% Panel A: primary sensitivity
EpepB_pri_range_A = [0, -0.05, -0.1, -0.5];
EpepB_ter_fixed_A = -1;

% Panels B and C: ternary sensitivity
EpepB_pri_fixed_BC = -0.1;
EpepB_ter_range_BC = [0, -0.5, -1.0];

%% Optimization options

options = optimoptions('fmincon', ...
    'Algorithm', 'sqp', ...
    'Display', 'off', ...
    'MaxIterations', 5000, ...
    'MaxFunctionEvaluations', 50000, ...
    'OptimalityTolerance', 1e-12, ...
    'StepTolerance', 1e-12, ...
    'ConstraintTolerance', 1e-10, ...
    'HessianApproximation', 'bfgs', ...
    'ScaleProblem', 'obj-and-constr');

%% Bounds and numerical settings

eps_x = 1e-15;

% For log-space brush peptide variable:
% yB = log10(xpB), so xpB = 10^yB
yB_min = -15;
yB_max = 0;

%% First compute no-brush solution once

solutions_no_brush = zeros(num_p, 3);
x0_no_brush = [0.2, 0.1, 0.01];

for p_idx = 1:num_p

    p_con = p_con_range(p_idx);

    lb_no_brush = [0, 0, 0];
    ub_no_brush = [1, 1/2, 1/Q];

    F1 = @(x) Ftotal1(config, p_con, n2, ...
        x(1), x(2), x(3), Omega, Q, H);

    [sol_nb, ~, flag_nb] = fmincon( ...
        F1, ...
        x0_no_brush, ...
        [], [], [], [], ...
        lb_no_brush, ...
        ub_no_brush, ...
        [], ...
        options);

    if flag_nb <= 0 || any(~isfinite(sol_nb))
        sol_nb = x0_no_brush;
    end

    solutions_no_brush(p_idx, :) = sol_nb;
    x0_no_brush = sol_nb;
end

%% Run Panel A sweep: vary primary epsilon, fixed ternary epsilon

fprintf('\n=== Running Panel A: primary epsilon sweep ===\n');

PanelA = run_brush_sweep( ...
    config, p_con_range, new_p_con_range, n2, ...
    solutions_no_brush, ...
    Omega, Q, H, ...
    EpepB_pri_range_A, ...
    EpepB_ter_fixed_A * ones(size(EpepB_pri_range_A)), ...
    options, eps_x, yB_min, yB_max);

%% Run Panels B/C sweep: vary ternary epsilon, fixed primary epsilon

fprintf('\n=== Running Panels B/C: ternary epsilon sweep ===\n');

PanelBC = run_brush_sweep( ...
    config, p_con_range, new_p_con_range, n2, ...
    solutions_no_brush, ...
    Omega, Q, H, ...
    EpepB_pri_fixed_BC * ones(size(EpepB_ter_range_BC)), ...
    EpepB_ter_range_BC, ...
    options, eps_x, yB_min, yB_max);

%% Diagnostics

fprintf('\n=== Panel A diagnostic: primary epsilon sweep ===\n');
print_sweep_diagnostics(PanelA, 'EpepB_pri_kBT');

fprintf('\n=== Panel B/C diagnostic: ternary epsilon sweep ===\n');
print_sweep_diagnostics(PanelBC, 'EpepB_ter_kBT');

%% Save data to Excel

output_xlsx = 'Protegrin_mode_dependent_EpepB_sensitivity_dataOmega4H12.xlsx';

if exist(output_xlsx, 'file')
    delete(output_xlsx);
end

%% No-brush results

NoBrushTable = table( ...
    new_p_con_range(:), ...
    solutions_no_brush(:, 1), ...
    solutions_no_brush(:, 2), ...
    solutions_no_brush(:, 3), ...
    Q * solutions_no_brush(:, 3), ...
    Omega * solutions_no_brush(:, 3), ...
    'VariableNames', { ...
        'AMP_uM', ...
        'x1_noBrush', ...
        'x2_noBrush', ...
        'Np_over_N0_noBrush', ...
        'Q_Np_over_N0_noBrush', ...
        'Omega_Np_over_N0_noBrush'});

writetable(NoBrushTable, output_xlsx, 'Sheet', 'NoBrush');

%% Panel A Excel table
% QNp/N0 vs [AMP], sweep EpepB_pri, EpepB_ter fixed

PanelA_Table = make_long_table(PanelA);
writetable(PanelA_Table, output_xlsx, 'Sheet', 'PanelA_primary_sweep');

%% Panel B Excel table
% QNp/N0 vs [AMP], sweep EpepB_ter, EpepB_pri fixed

PanelB_Table = make_long_table(PanelBC);
writetable(PanelB_Table, output_xlsx, 'Sheet', 'PanelB_ternary_sweep');

%% Panel C Excel table
% Same data as Panel B, but this sheet emphasizes phi_p for log-y plotting

PanelC_Table = table( ...
    PanelBC.AMP_uM(:), ...
    PanelBC.EpepB_pri_kBT(:), ...
    PanelBC.EpepB_ter_kBT(:), ...
    PanelBC.phi_p(:), ...
    PanelBC.xpB_brush(:), ...
    PanelBC.Np_over_N0_brush(:), ...
    PanelBC.Q_Np_over_N0_brush(:), ...
    PanelBC.exitflag(:), ...
    'VariableNames', { ...
        'AMP_uM', ...
        'EpepB_pri_kBT', ...
        'EpepB_ter_kBT', ...
        'phi_p', ...
        'xpB_brush', ...
        'Np_over_N0_brush', ...
        'Q_Np_over_N0_brush', ...
        'exitflag'});

writetable(PanelC_Table, output_xlsx, 'Sheet', 'PanelC_phi_p_log');

%% Parameter table

ParameterTable = table( ...
    Q, ...
    Omega, ...
    H, ...
    mg_current, ...
    config.nr, ...
    config.Nb(config.nr), ...
    EpepB_ter_fixed_A, ...
    EpepB_pri_fixed_BC, ...
    'VariableNames', { ...
        'Q', ...
        'Omega', ...
        'H_kBT', ...
        'Mg_mM', ...
        'nr', ...
        'Nb', ...
        'PanelA_fixed_EpepB_ter_kBT', ...
        'PanelBC_fixed_EpepB_pri_kBT'});

writetable(ParameterTable, output_xlsx, 'Sheet', 'Parameters');

fprintf('\nSaved data to %s\n', output_xlsx);

%% ------------------------------------------------------------------------
%% Local helper functions
%% ------------------------------------------------------------------------

function Results = run_brush_sweep( ...
    config, p_con_range, new_p_con_range, n2, ...
    solutions_no_brush, ...
    Omega, Q, H, ...
    EpepB_pri_range, EpepB_ter_range, ...
    options, eps_x, yB_min, yB_max)

    num_p = length(p_con_range);
    num_E = length(EpepB_pri_range);

    if length(EpepB_ter_range) ~= num_E
        error('EpepB_pri_range and EpepB_ter_range must have the same length.');
    end

    solutions_brush = zeros(num_p, 4, num_E);  % [x1, x2, xp, xpB]
    phi_p_results = zeros(num_p, num_E);
    xp_results = zeros(num_p, num_E);
    xpB_results = zeros(num_p, num_E);
    exitflag_results = zeros(num_p, num_E);

    % Store warm starts in real variables [x1, x2, xp, xpB]
    x0_brush_current = repmat([0.2, 0.1, 0.01, 1e-12], num_E, 1);

    for p_idx = 1:num_p

        p_con = p_con_range(p_idx);
        sol_nb = solutions_no_brush(p_idx, :);

        for E_idx = 1:num_E

            EpepB_pri = EpepB_pri_range(E_idx);
            EpepB_ter = EpepB_ter_range(E_idx);

            % Variables for fmincon:
            % y = [x1, x2, xp, yB], where xpB = 10^yB
            lb_brush_y = [eps_x, eps_x, eps_x, yB_min];
            ub_brush_y = [1 - eps_x, 1/2 - eps_x, 1/Q - eps_x, yB_max];

            F2_y = @(y) Ftotal2(config, p_con, n2, ...
                y(1), y(2), y(3), 10.^y(4), ...
                Omega, Q, EpepB_pri, EpepB_ter, H);

%% Candidate initial guesses in log-space for xpB

x0_warm_real = x0_brush_current(E_idx, :);

x0_warm_y = [ ...
    x0_warm_real(1), ...
    x0_warm_real(2), ...
    x0_warm_real(3), ...
    log10(max(x0_warm_real(4), 10^yB_min)) ...
];

x0_warm_y = max(x0_warm_y, lb_brush_y);
x0_warm_y = min(x0_warm_y, ub_brush_y);

% Runtime improvement:
% Use full multistart only at the first AMP concentration.
% For later concentrations, use the previous solution as the warm start.
use_full_multistart = (p_idx == 1);

if use_full_multistart

    yB_guesses = -14.5:0.25:-3;
    candidates = cell(1, length(yB_guesses) + 2);

    candidates{1} = x0_warm_y;

    x0_from_nb_y = [sol_nb(1), sol_nb(2), sol_nb(3), -12];
    x0_from_nb_y = max(x0_from_nb_y, lb_brush_y);
    x0_from_nb_y = min(x0_from_nb_y, ub_brush_y);
    candidates{2} = x0_from_nb_y;

    for g = 1:length(yB_guesses)
        x0_try_y = [sol_nb(1), sol_nb(2), sol_nb(3), yB_guesses(g)];
        x0_try_y = max(x0_try_y, lb_brush_y);
        x0_try_y = min(x0_try_y, ub_brush_y);
        candidates{g + 2} = x0_try_y;
    end

else

    % Fast path: use only warm start from previous AMP concentration.
    candidates = {x0_warm_y};

end

best_sol_y = [];
best_fval = Inf;
best_flag = NaN;

%% First solve using the current candidate set
% If p_idx == 1, this candidate set is full multistart.
% Otherwise, this candidate set is usually only the warm start.

for c = 1:numel(candidates)

    x0_try_y = candidates{c};

    f0 = F2_y(x0_try_y);
    if ~isfinite(f0)
        fprintf(['Skipping undefined initial point: p = %.4g uM, ', ...
                 'Epri = %.2f, Eter = %.2f, candidate %d\n'], ...
            p_con / config.conv, EpepB_pri, EpepB_ter, c);
        continue;
    end

    [y_try, f_try, flag_try] = fmincon( ...
        F2_y, ...
        x0_try_y, ...
        [], [], [], [], ...
        lb_brush_y, ...
        ub_brush_y, ...
        [], ...
        options);

    if flag_try > 0 && isfinite(f_try) && all(isfinite(y_try)) && f_try < best_fval
        best_sol_y = y_try;
        best_fval = f_try;
        best_flag = flag_try;
    end
end

%% If warm start failed, escalate to full multistart before refinement/fallback

if (isempty(best_sol_y) || best_flag <= 0) && ~use_full_multistart

    fprintf(['Warm start failed at p = %.4g uM, Epri = %.2f, Eter = %.2f. ', ...
             'Trying full multistart.\n'], ...
        p_con / config.conv, EpepB_pri, EpepB_ter);

    yB_guesses = -14.5:0.25:-3;
    candidates = cell(1, length(yB_guesses) + 2);

    candidates{1} = x0_warm_y;

    x0_from_nb_y = [sol_nb(1), sol_nb(2), sol_nb(3), -12];
    x0_from_nb_y = max(x0_from_nb_y, lb_brush_y);
    x0_from_nb_y = min(x0_from_nb_y, ub_brush_y);
    candidates{2} = x0_from_nb_y;

    for g = 1:length(yB_guesses)
        x0_try_y = [sol_nb(1), sol_nb(2), sol_nb(3), yB_guesses(g)];
        x0_try_y = max(x0_try_y, lb_brush_y);
        x0_try_y = min(x0_try_y, ub_brush_y);
        candidates{g + 2} = x0_try_y;
    end

    best_sol_y = [];
    best_fval = Inf;
    best_flag = NaN;

    for c = 1:numel(candidates)

        x0_try_y = candidates{c};

        f0 = F2_y(x0_try_y);
        if ~isfinite(f0)
            continue;
        end

        [y_try, f_try, flag_try] = fmincon( ...
            F2_y, ...
            x0_try_y, ...
            [], [], [], [], ...
            lb_brush_y, ...
            ub_brush_y, ...
            [], ...
            options);

        if flag_try > 0 && isfinite(f_try) && all(isfinite(y_try)) && f_try < best_fval
            best_sol_y = y_try;
            best_fval = f_try;
            best_flag = flag_try;
        end
    end
end

%% Refine the best solution using tighter local starts

if ~isempty(best_sol_y)

    local_yB_guesses = best_sol_y(4) + (-0.20:0.05:0.20);
    local_yB_guesses = local_yB_guesses(local_yB_guesses > yB_min & local_yB_guesses < yB_max);

    for r = 1:length(local_yB_guesses)

        x0_refine_y = best_sol_y;
        x0_refine_y(4) = local_yB_guesses(r);

        f0_refine = F2_y(x0_refine_y);
        if ~isfinite(f0_refine)
            continue;
        end

        [y_refine, f_refine, flag_refine] = fmincon( ...
            F2_y, ...
            x0_refine_y, ...
            [], [], [], [], ...
            lb_brush_y, ...
            ub_brush_y, ...
            [], ...
            options);

        if flag_refine > 0 && isfinite(f_refine) && all(isfinite(y_refine)) && f_refine < best_fval
            best_sol_y = y_refine;
            best_fval = f_refine;
            best_flag = flag_refine;
        end
    end
end

%% Fallback if every candidate failed

if isempty(best_sol_y)

    warning(['All brush candidates failed at p = %.4g uM, ', ...
             'Epri = %.2f, Eter = %.2f. Using safe fallback.'], ...
        p_con / config.conv, EpepB_pri, EpepB_ter);

    x0_fallback_y = [ ...
        max(sol_nb(1), eps_x), ...
        max(sol_nb(2), eps_x), ...
        max(sol_nb(3), eps_x), ...
        yB_min + 0.5 ...
    ];

    x0_fallback_y = max(x0_fallback_y, lb_brush_y);
    x0_fallback_y = min(x0_fallback_y, ub_brush_y);

    f0_fallback = F2_y(x0_fallback_y);

    if isfinite(f0_fallback)

        [best_sol_y, best_fval, flag_br] = fmincon( ...
            F2_y, ...
            x0_fallback_y, ...
            [], [], [], [], ...
            lb_brush_y, ...
            ub_brush_y, ...
            [], ...
            options);

        if flag_br <= 0 || any(~isfinite(best_sol_y)) || ~isfinite(best_fval)
            best_sol_y = x0_fallback_y;
            best_flag = flag_br;
        else
            best_flag = flag_br;
        end

    else
        error('Even fallback point is undefined. Check Ftotal2 domain/log terms.');
    end
end

            %% Convert log-space result back to physical variables

            x1 = best_sol_y(1);
            x2 = best_sol_y(2);
            xp = best_sol_y(3);
            xpB = 10.^best_sol_y(4);

            solutions_brush(p_idx, :, E_idx) = [x1, x2, xp, xpB];
if best_flag > 0
    x0_brush_current(E_idx, :) = [x1, x2, xp, xpB];
end
            exitflag_results(p_idx, E_idx) = best_flag;
            xp_results(p_idx, E_idx) = xp;
            xpB_results(p_idx, E_idx) = xpB;
            phi_p_results(p_idx, E_idx) = phipB(config, xp, xpB, Omega, Q);
        end
    end

    %% Convert results to long-format arrays

    total_rows = num_p * num_E;

    AMP_uM = zeros(total_rows, 1);
    EpepB_pri_kBT = zeros(total_rows, 1);
    EpepB_ter_kBT = zeros(total_rows, 1);

    x1_brush = zeros(total_rows, 1);
    x2_brush = zeros(total_rows, 1);
    Np_over_N0_brush = zeros(total_rows, 1);
    xpB_brush = zeros(total_rows, 1);

    Q_Np_over_N0_brush = zeros(total_rows, 1);
    Omega_Np_over_N0_brush = zeros(total_rows, 1);
    phi_p = zeros(total_rows, 1);
    exitflag = zeros(total_rows, 1);

    row = 0;

    for E_idx = 1:num_E
        for p_idx = 1:num_p

            row = row + 1;

            xp = xp_results(p_idx, E_idx);

            AMP_uM(row) = new_p_con_range(p_idx);
            EpepB_pri_kBT(row) = EpepB_pri_range(E_idx);
            EpepB_ter_kBT(row) = EpepB_ter_range(E_idx);

            x1_brush(row) = solutions_brush(p_idx, 1, E_idx);
            x2_brush(row) = solutions_brush(p_idx, 2, E_idx);
            Np_over_N0_brush(row) = xp;
            xpB_brush(row) = xpB_results(p_idx, E_idx);

            Q_Np_over_N0_brush(row) = Q * xp;
            Omega_Np_over_N0_brush(row) = Omega * xp;
            phi_p(row) = phi_p_results(p_idx, E_idx);
            exitflag(row) = exitflag_results(p_idx, E_idx);
        end
    end

    Results.AMP_uM = AMP_uM;
    Results.EpepB_pri_kBT = EpepB_pri_kBT;
    Results.EpepB_ter_kBT = EpepB_ter_kBT;

    Results.x1_brush = x1_brush;
    Results.x2_brush = x2_brush;
    Results.Np_over_N0_brush = Np_over_N0_brush;
    Results.xpB_brush = xpB_brush;

    Results.Q_Np_over_N0_brush = Q_Np_over_N0_brush;
    Results.Omega_Np_over_N0_brush = Omega_Np_over_N0_brush;
    Results.phi_p = phi_p;
    Results.exitflag = exitflag;

    Results.raw_solutions_brush = solutions_brush;
    Results.raw_phi_p_results = phi_p_results;
    Results.raw_xp_results = xp_results;
    Results.raw_xpB_results = xpB_results;
    Results.raw_exitflag_results = exitflag_results;
end

function T = make_long_table(Results)

    T = table( ...
        Results.AMP_uM(:), ...
        Results.EpepB_pri_kBT(:), ...
        Results.EpepB_ter_kBT(:), ...
        Results.x1_brush(:), ...
        Results.x2_brush(:), ...
        Results.Np_over_N0_brush(:), ...
        Results.xpB_brush(:), ...
        Results.Q_Np_over_N0_brush(:), ...
        Results.Omega_Np_over_N0_brush(:), ...
        Results.phi_p(:), ...
        Results.exitflag(:), ...
        'VariableNames', { ...
            'AMP_uM', ...
            'EpepB_pri_kBT', ...
            'EpepB_ter_kBT', ...
            'x1_brush', ...
            'x2_brush', ...
            'Np_over_N0_brush', ...
            'xpB_brush', ...
            'Q_Np_over_N0_brush', ...
            'Omega_Np_over_N0_brush', ...
            'phi_p', ...
            'exitflag'});
end

function print_sweep_diagnostics(Results, sweep_name)

    sweep_values = unique(Results.(sweep_name));

    for i = 1:length(sweep_values)

        val = sweep_values(i);
        idx = Results.(sweep_name) == val;

        phi_vals = Results.phi_p(idx);
        xpB_vals = Results.xpB_brush(idx);

        positive_phi = phi_vals(isfinite(phi_vals) & phi_vals > 0);
        positive_xpB = xpB_vals(isfinite(xpB_vals) & xpB_vals > 0);

        if isempty(positive_phi)
            fprintf('%s = %.2f: no positive phi_p values\n', sweep_name, val);
        else
            fprintf('%s = %.2f: phi_p range = %.3e to %.3e\n', ...
                sweep_name, val, min(positive_phi), max(positive_phi));
        end

        if isempty(positive_xpB)
            fprintf('%s = %.2f: no positive xpB values\n', sweep_name, val);
        else
            fprintf('%s = %.2f: xpB range = %.3e to %.3e\n', ...
                sweep_name, val, min(positive_xpB), max(positive_xpB));
        end
    end
end