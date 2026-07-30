%% QSensitivity_Protegrin_FixedAMP_EpepB.m
% Protegrin Q sensitivity at fixed AMP and fixed Mg.
% Smart et al. Fig. 4-style: x-axis is Q.
% Different curves correspond to different EpepB values.

clear; clc;

%% Build Protegrin configuration
config.NA = 6.023e23;
config.V = 1e24;
config.conv = config.NA * 1e-30;      % uM -> molecules/nm^3
config.convMg = config.NA * 1e-27;    % mM -> molecules/nm^3
config.convCt = 1e-21;
config.Ct = 1e5 * config.convCt;

config.lB = 0.7;
config.aLPS = 1.66;
config.a = 0.644;
config.KA = 240 / 4.114;

config.n1mol = 0.1;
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

%% Fixed model parameters
Omega = 3;
config.c_bilayer = 0.5;
H = -13;                  % kBT

AMP_fixed = 5;            % uM
p_con = AMP_fixed * config.conv;

mg_current = 5;           % mM, fixed Mg concentration
n2 = mg_current * config.convMg;

Q_range = 1:8;
EpepB_range = [-0.01, -0.5, -1];

num_Q = length(Q_range);
num_E = length(EpepB_range);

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

%% Log-space setup for xpB
eps_x = 1e-15;
yB_min = -15;
yB_max = 0;

%% Preallocate
solutions_no_brush = zeros(num_Q, 3);
solutions_brush = zeros(num_Q, 4, num_E);

xp_results = zeros(num_Q, num_E);
xpB_results = zeros(num_Q, num_E);
phi_p_results = zeros(num_Q, num_E);
exitflag_results = zeros(num_Q, num_E);

OmegaNp_N0_no_brush = zeros(num_Q, 1);
OmegaNp_N0_brush = zeros(num_Q, num_E);
QNp_N0_brush = zeros(num_Q, num_E);
Mg_occupancy_brush = zeros(num_Q, num_E);   % 2N2/N0 equivalent

%% First solve no-brush once for each Q
for q_idx = 1:num_Q

    Q = Q_range(q_idx);

    fprintf('\nSolving no-brush Q = %d\n', Q);

    lb_no_brush = [0, 0, 0];
    ub_no_brush = [1, 1/2, 1/Q];

    x0_no_brush = [0.2, 0.1, min(0.01, 0.5 / Q)];
    x0_no_brush = max(x0_no_brush, lb_no_brush);
    x0_no_brush = min(x0_no_brush, ub_no_brush);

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

    solutions_no_brush(q_idx, :) = sol_nb;
    OmegaNp_N0_no_brush(q_idx) = Omega * sol_nb(3);
end

%% Main loop over EpepB and Q
for e_idx = 1:num_E

    EpepB = EpepB_range(e_idx);

    fprintf('\n=============================\n');
    fprintf('Solving EpepB = %.2f kBT\n', EpepB);
    fprintf('=============================\n');

    for q_idx = 1:num_Q

        Q = Q_range(q_idx);
        sol_nb = solutions_no_brush(q_idx, :);

        fprintf('Solving Q = %d\n', Q);

        %% Brush solution using log-space xpB
        lb_brush_y = [eps_x, eps_x, eps_x, yB_min];
        ub_brush_y = [1 - eps_x, 1/2 - eps_x, 1/Q - eps_x, yB_max];

        F2_y = @(y) Ftotal2(config, p_con, n2, ...
            y(1), y(2), y(3), 10.^y(4), ...
            Omega, Q, EpepB, H);

        %% Candidate initial guesses
        yB_guesses = -14.5:0.25:-3;

        candidates = cell(1, length(yB_guesses) + 2);

        % Generic starting point
        x0_warm_y = [0.2, 0.1, min(0.01, 0.5 / Q), -12];
        x0_warm_y = max(x0_warm_y, lb_brush_y);
        x0_warm_y = min(x0_warm_y, ub_brush_y);
        candidates{1} = x0_warm_y;

        % No-brush-based starting point
        x0_from_nb_y = [sol_nb(1), sol_nb(2), sol_nb(3), -12];
        x0_from_nb_y = max(x0_from_nb_y, lb_brush_y);
        x0_from_nb_y = min(x0_from_nb_y, ub_brush_y);
        candidates{2} = x0_from_nb_y;

        % Grid of brush guesses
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

        %% Local refinement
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

        %% Fallback
        if isempty(best_sol_y)

            warning('All brush candidates failed for EpepB = %.2f, Q = %d. Using fallback.', ...
                EpepB, Q);

            best_sol_y = [ ...
                max(sol_nb(1), eps_x), ...
                max(sol_nb(2), eps_x), ...
                max(sol_nb(3), eps_x), ...
                yB_min + 0.5];

            best_sol_y = max(best_sol_y, lb_brush_y);
            best_sol_y = min(best_sol_y, ub_brush_y);
            best_flag = -99;
        end

        %% Convert back to physical variables
        x1 = best_sol_y(1);
        x2 = best_sol_y(2);
        xp = best_sol_y(3);
        xpB = 10.^best_sol_y(4);

        solutions_brush(q_idx, :, e_idx) = [x1, x2, xp, xpB];

        xp_results(q_idx, e_idx) = xp;
        xpB_results(q_idx, e_idx) = xpB;
        phi_p_results(q_idx, e_idx) = phipB(config, xp, xpB, Omega, Q);
        exitflag_results(q_idx, e_idx) = best_flag;

        OmegaNp_N0_brush(q_idx, e_idx) = Omega * xp;
        QNp_N0_brush(q_idx, e_idx) = Q * xp;
        Mg_occupancy_brush(q_idx, e_idx) = 2 * x2;
    end
end

%% Diagnostics
fprintf('\n=== Lower-bound diagnostic for xpB ===\n');
for e_idx = 1:num_E
    EpepB = EpepB_range(e_idx);
    for q_idx = 1:num_Q
        near_lb = xpB_results(q_idx, e_idx) <= 10 * 10^yB_min;
        fprintf('EpepB = %.2f, Q = %d: near lower bound = %d\n', ...
            EpepB, Q_range(q_idx), near_lb);
    end
end

%% Save data to Excel
output_xlsx = 'Protegrin_Q_sensitivity_EpepB_fixedAMP_data.xlsx';

if exist(output_xlsx, 'file')
    delete(output_xlsx);
end

NoBrushTable = table( ...
    Q_range(:), ...
    repmat(AMP_fixed, num_Q, 1), ...
    repmat(mg_current, num_Q, 1), ...
    solutions_no_brush(:, 1), ...
    solutions_no_brush(:, 2), ...
    solutions_no_brush(:, 3), ...
    Q_range(:) .* solutions_no_brush(:, 3), ...
    Omega * solutions_no_brush(:, 3), ...
    'VariableNames', { ...
        'Q', ...
        'AMP_uM', ...
        'Mg_mM', ...
        'x1_noBrush', ...
        'x2_noBrush', ...
        'Np_over_N0_noBrush', ...
        'Q_Np_over_N0_noBrush', ...
        'Omega_Np_over_N0_noBrush'});

writetable(NoBrushTable, output_xlsx, 'Sheet', 'NoBrush');

ResultTable = table();

for e_idx = 1:num_E

    EpepB = EpepB_range(e_idx);

    tempTable = table( ...
        Q_range(:), ...
        repmat(AMP_fixed, num_Q, 1), ...
        repmat(mg_current, num_Q, 1), ...
        repmat(EpepB, num_Q, 1), ...
        xp_results(:, e_idx), ...
        xpB_results(:, e_idx), ...
        QNp_N0_brush(:, e_idx), ...
        OmegaNp_N0_brush(:, e_idx), ...
        Mg_occupancy_brush(:, e_idx), ...
        phi_p_results(:, e_idx), ...
        exitflag_results(:, e_idx), ...
        'VariableNames', { ...
            'Q', ...
            'AMP_uM', ...
            'Mg_mM', ...
            'EpepB_kBT', ...
            'Np_over_N0', ...
            'xpB_brush', ...
            'Q_Np_over_N0', ...
            'Omega_Np_over_N0', ...
            'TwoN2_over_N0', ...
            'phi_p', ...
            'exitflag'});

    ResultTable = [ResultTable; tempTable];
end

writetable(ResultTable, output_xlsx, 'Sheet', 'QSensitivity');

ParameterTable = table( ...
    Omega, ...
    H, ...
    AMP_fixed, ...
    mg_current, ...
    config.nr, ...
    config.Nb(config.nr), ...
    'VariableNames', { ...
        'Omega', ...
        'H_kBT', ...
        'AMP_uM', ...
        'Mg_mM', ...
        'nr', ...
        'Nb'});

writetable(ParameterTable, output_xlsx, 'Sheet', 'Parameters');

fprintf('\nSaved data to %s\n', output_xlsx);

%% Plot from Excel
ResultTable = readtable(output_xlsx, 'Sheet', 'QSensitivity');

colors = [
    0.0000, 0.4470, 0.7410;
    0.8500, 0.3250, 0.0980;
    0.4660, 0.6740, 0.1880
];

markers = {'o', 's', 'd'};

figure('Position', [100, 100, 1200, 520]);
set(gcf, 'Color', 'w');

%% Panel A: membrane coverage vs Q
subplot(1,2,1);
hold on;

% No-brush reference curve
plot(NoBrushTable.Q, NoBrushTable.Omega_Np_over_N0_noBrush, ...
    'k--', ...
    'LineWidth', 2.0, ...
    'Marker', 'x', ...
    'MarkerSize', 7, ...
    'DisplayName', 'No Brush');

% Brush curves for different EpepB
for e_idx = 1:num_E

    EpepB = EpepB_range(e_idx);
    rows = ResultTable.EpepB_kBT == EpepB;

    plot(ResultTable.Q(rows), ResultTable.Omega_Np_over_N0(rows), '-', ...
        'Color', colors(e_idx, :), ...
        'LineWidth', 1.8, ...
        'Marker', markers{e_idx}, ...
        'MarkerSize', 7, ...
        'MarkerFaceColor', 'none', ...
        'MarkerEdgeColor', colors(e_idx, :), ...
        'DisplayName', sprintf('$E_{\\mathrm{pepB}}=%.2f\\ k_BT$', EpepB));
end

xlabel('$Q$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$\Omega N_p/N_0$', 'Interpreter', 'latex', 'FontSize', 14);

title('(a) Membrane coverage', ...
    'Interpreter', 'latex', ...
    'FontSize', 14, ...
    'FontWeight', 'normal');

legend('Location', 'best', ...
    'Interpreter', 'latex', ...
    'FontSize', 10, ...
    'Box', 'off', ...
    'Color', 'none');

grid on;
box on;
set(gca, 'FontSize', 12, 'LineWidth', 1);

%% Panel B: brush peptide volume fraction vs Q
subplot(1,2,2);
hold on;

for e_idx = 1:num_E

    EpepB = EpepB_range(e_idx);
    rows = ResultTable.EpepB_kBT == EpepB;

    phi_plot = ResultTable.phi_p(rows);
    phi_plot(phi_plot <= 0) = NaN;

    plot(ResultTable.Q(rows), phi_plot, '-', ...
        'Color', colors(e_idx, :), ...
        'LineWidth', 1.8, ...
        'Marker', markers{e_idx}, ...
        'MarkerSize', 7, ...
        'MarkerFaceColor', 'none', ...
        'MarkerEdgeColor', colors(e_idx, :), ...
        'DisplayName', sprintf('$E_{\\mathrm{pepB}}=%.2f\\ k_BT$', EpepB));
end

set(gca, 'YScale', 'log');

xlabel('$Q$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$\phi_p$', 'Interpreter', 'latex', 'FontSize', 14);

title('(b) Trapped peptides volume fraction', ...
    'Interpreter', 'latex', ...
    'FontSize', 14, ...
    'FontWeight', 'normal');

legend('Location', 'best', ...
    'Interpreter', 'latex', ...
    'FontSize', 10, ...
    'Box', 'off', ...
    'Color', 'none');

grid on;
box on;

ax = gca;
ax.YMinorGrid = 'off';
set(gca, 'FontSize', 12, 'LineWidth', 1);

%% Y-limit for Panel B
positive_phi = ResultTable.phi_p;
positive_phi = positive_phi(isfinite(positive_phi) & positive_phi > 0);

if ~isempty(positive_phi)
    ymin = 10^floor(log10(min(positive_phi)));
    ymax = 10^ceil(log10(max(positive_phi)));
    ylim([ymin, ymax]);
end
