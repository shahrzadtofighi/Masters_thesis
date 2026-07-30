%% Plot_QSensitivity_EpepB_fromExcel.m
% Plot Q-sensitivity figure directly from saved Excel data.
% x-axis: Q
% Panel A: Omega Np/N0, including No Brush reference
% Panel B: phi_p, brush only

clear; clc;

%% Excel file
output_xlsx = 'Protegrin_Q_sensitivity_EpepB_fixedAMP_data.xlsx';

%% Read data
NoBrushTable = readtable(output_xlsx, 'Sheet', 'NoBrush');
ResultTable  = readtable(output_xlsx, 'Sheet', 'QSensitivity');
ParameterTable = readtable(output_xlsx, 'Sheet', 'Parameters');

%% Extract unique values
Q_range = unique(ResultTable.Q);
EpepB_range = unique(ResultTable.EpepB_kBT, 'stable');

num_E = length(EpepB_range);

%% Plot style
colors = [
    0.0000, 0.4470, 0.7410;   % blue
    0.8500, 0.3250, 0.0980;   % orange
    0.4660, 0.6740, 0.1880    % green
];

markers = {'o', 's', 'd'};

%% Create two-panel figure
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
