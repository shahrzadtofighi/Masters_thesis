%% Plot_Protegrin_phi_p_sensitivity_2panel.m
% Reads Excel output from Protegrin_mode_dependent_EpepB_data.m
% and creates Figure 2:
%
% (a) phi_p vs [AMP], sweep EpepB_ter, fixed EpepB_pri
% (b) phi_p vs [AMP], sweep EpepB_pri, fixed EpepB_ter
%
% Linear x-axis and log y-axis.

clear; clc;

%% Input Excel file

input_xlsx = 'Protegrin_mode_dependent_EpepB_sensitivity_dataOmega4H12.xlsx';

%% Read data

PanelA_primarySweep = readtable(input_xlsx, 'Sheet', 'PanelA_primary_sweep');
PanelC_ternarySweep = readtable(input_xlsx, 'Sheet', 'PanelC_phi_p_log');

%% Plot settings

display_limit = 20;  % uM

colors = [
    0.0000, 0.4470, 0.7410;   % blue
    0.8500, 0.3250, 0.0980;   % orange
    0.4660, 0.6740, 0.1880;   % green
    0.4940, 0.1840, 0.5560;   % purple
    0.9290, 0.6940, 0.1250    % yellow
];

markers = {'o', 's', 'd', '^', 'v'};
lineStyles = {'-', '--', ':', '-.'};

%% Create figure

figure('Position', [100, 100, 1100, 460]);
set(gcf, 'Color', 'w');

%% ------------------------------------------------------------------------
% Panel A: phi_p vs [AMP], sweep ternary epsilon
%% ------------------------------------------------------------------------

subplot(1,2,1);
hold on;

Eter_values = unique(PanelC_ternarySweep.EpepB_ter_kBT);
Eter_values = sort(Eter_values, 'descend');  % 0, -0.5, -1.0

for i = 1:length(Eter_values)

    Eter = Eter_values(i);

    idx = PanelC_ternarySweep.EpepB_ter_kBT == Eter & ...
          PanelC_ternarySweep.AMP_uM <= display_limit;

    x = PanelC_ternarySweep.AMP_uM(idx);
    y = PanelC_ternarySweep.phi_p(idx);

    [x, order] = sort(x);
    y = y(order);

    y(y <= 0) = NaN;

    nMarkers = 5;
    offset = 2*(i - 1);

    base_idx = round(linspace(1, length(x), nMarkers + 2));
    base_idx = base_idx(2:end-1);

    marker_idx = base_idx + offset;
    marker_idx = marker_idx(marker_idx >= 1 & marker_idx <= length(x));

plot(x, y, ...
    'LineStyle', '--', ..., ...
        'Color', colors(i, :), ...
        'LineWidth', 1.7, ...
        'Marker', markers{i}, ...
        'MarkerIndices', marker_idx, ...
        'MarkerSize', 6, ...
        'MarkerFaceColor', 'none', ...
        'MarkerEdgeColor', colors(i, :), ...
        'DisplayName', sprintf('$\\epsilon_{\\mathrm{att}}^{\\mathrm{ter}}=%.2g$', Eter));
end

set(gca, 'YScale', 'log');

xlabel('[AMP] ($\mu$M)', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('$\phi_p$', 'Interpreter', 'latex', 'FontSize', 13);
title('(a) Ternary attraction sweep', ...
    'Interpreter', 'latex', ...
    'FontSize', 13, ...
    'FontWeight', 'normal');

legend('Location', 'southeast', ...
    'Interpreter', 'latex', ...
    'FontSize', 10, ...
    'Box', 'off');

grid on;
box on;
set(gca, 'FontSize', 11, 'LineWidth', 1);
xlim([0, display_limit]);

ax = gca;
ax.GridAlpha = 0.22;
ax.MinorGridAlpha = 0.10;
ax.YMinorGrid = 'off';

%% ------------------------------------------------------------------------
% Panel B: phi_p vs [AMP], sweep primary epsilon
%% ------------------------------------------------------------------------

subplot(1,2,2);
hold on;

Epri_values = unique(PanelA_primarySweep.EpepB_pri_kBT);
Epri_values = sort(Epri_values, 'descend');  % 0, -0.05, -0.1, -0.5

for i = 1:length(Epri_values)

    Epri = Epri_values(i);

    idx = PanelA_primarySweep.EpepB_pri_kBT == Epri & ...
          PanelA_primarySweep.AMP_uM <= display_limit;

    x = PanelA_primarySweep.AMP_uM(idx);
    y = PanelA_primarySweep.phi_p(idx);

    [x, order] = sort(x);
    y = y(order);

    y(y <= 0) = NaN;

    nMarkers = 5;
    offset = 2*(i - 1);

    base_idx = round(linspace(1, length(x), nMarkers + 2));
    base_idx = base_idx(2:end-1);

    marker_idx = base_idx + offset;
    marker_idx = marker_idx(marker_idx >= 1 & marker_idx <= length(x));

    plot(x, y, ...
        'LineStyle', lineStyles{mod(i-1, length(lineStyles)) + 1}, ...
        'Color', colors(i, :), ...
        'LineWidth', 1.7, ...
        'Marker', markers{i}, ...
        'MarkerIndices', marker_idx, ...
        'MarkerSize', 6, ...
        'MarkerFaceColor', 'none', ...
        'MarkerEdgeColor', colors(i, :), ...
        'DisplayName', sprintf('$\\epsilon_{\\mathrm{att}}^{\\mathrm{pri}}=%.2g$', Epri));
end

set(gca, 'YScale', 'log');

xlabel('[AMP] ($\mu$M)', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('$\phi_p$', 'Interpreter', 'latex', 'FontSize', 13);
title('(b) Primary attraction sweep', ...
    'Interpreter', 'latex', ...
    'FontSize', 13, ...
    'FontWeight', 'normal');

legend('Location', 'southeast', ...
    'Interpreter', 'latex', ...
    'FontSize', 10, ...
    'Box', 'off');

grid on;
box on;
set(gca, 'FontSize', 11, 'LineWidth', 1);
xlim([0, display_limit]);

ax = gca;
ax.GridAlpha = 0.22;
ax.MinorGridAlpha = 0.10;
ax.YMinorGrid = 'off';

%% Set y-limits separately for each panel

subplot(1,2,1);
ylim([1e-14, 1e-2]);

subplot(1,2,2);
ylim([1e-5, 1e-2]);

%% Save figure

output_png = 'Protegrin_phi_p_sensitivity_2panel.png';
output_fig = 'Protegrin_phi_p_sensitivity_2panel.fig';

exportgraphics(gcf, output_png, 'Resolution', 600);
savefig(gcf, output_fig);

fprintf('\nSaved figure files:\n');
fprintf('%s\n', output_png);
fprintf('%s\n', output_fig);