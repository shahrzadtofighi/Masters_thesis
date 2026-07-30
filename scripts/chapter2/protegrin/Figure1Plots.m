%% Plot_Protegrin_OmegaNp_sensitivity_2panel.m
% Reads Excel output from Protegrin_mode_dependent_EpepB_data.m
% and creates Figure 1:
%
% (a) Omega Np/N0 vs [AMP], sweep EpepB_pri, fixed EpepB_ter
% (b) Omega Np/N0 vs [AMP], sweep EpepB_ter, fixed EpepB_pri
%
% Linear x-axis and linear y-axis.

clear; clc;

%% Input Excel file

input_xlsx = 'Protegrin_mode_dependent_EpepB_sensitivity_dataOmega4H12.xlsx';

%% Read data

NoBrush = readtable(input_xlsx, 'Sheet', 'NoBrush');
PanelA  = readtable(input_xlsx, 'Sheet', 'PanelA_primary_sweep');
PanelB  = readtable(input_xlsx, 'Sheet', 'PanelB_ternary_sweep');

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
lineStyles = {'-', '--', ':'};
%% Create figure

figure('Position', [100, 100, 1100, 460]);
set(gcf, 'Color', 'w');


%% ------------------------------------------------------------------------
% Panel A: Omega Np/N0 vs [AMP], sweep primary epsilon
%% ------------------------------------------------------------------------

subplot(1,2,1);
hold on;

idx_nb = NoBrush.AMP_uM <= display_limit;

plot(NoBrush.AMP_uM(idx_nb), NoBrush.Omega_Np_over_N0_noBrush(idx_nb), ...
    'k--', ...
    'LineWidth', 2, ...
    'DisplayName', 'No brush');

Epri_values = unique(PanelA.EpepB_pri_kBT);
Epri_values = sort(Epri_values, 'descend');  % 0, -0.05, -0.1, -0.5

for i = 1:length(Epri_values)

    Epri = Epri_values(i);

    idx = PanelA.EpepB_pri_kBT == Epri & ...
          PanelA.AMP_uM <= display_limit;

    x = PanelA.AMP_uM(idx);
    y = PanelA.Omega_Np_over_N0_brush(idx);

    [x, order] = sort(x);
    y = y(order);

nMarkers = 7;
offset = 2*(i - 1);
base_idx = round(linspace(1, length(x), nMarkers + 2));
base_idx = base_idx(2:end-1);   % avoid first and last point

marker_idx = base_idx + offset;
marker_idx = marker_idx(marker_idx >= 1 & marker_idx <= length(x));

plot(x, y, ...
    '-', ...
    'Color', colors(i, :), ...
    'LineWidth', 1.5, ...
    'Marker', markers{i}, ...
    'MarkerIndices', marker_idx, ...
    'MarkerSize', 6, ...
    'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', colors(i, :), ...
    'DisplayName', sprintf('$\\epsilon_{\\mathrm{att}}^{\\mathrm{pri}}=%.2g$', Epri));
end

xlabel('[AMP] ($\mu$M)', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('$\Omega N_p/N_0$', 'Interpreter', 'latex', 'FontSize', 13);
title('(a) Primary attraction sweep', ...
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

%% ------------------------------------------------------------------------
% Panel B: Omega Np/N0 vs [AMP], sweep ternary epsilon
%% ------------------------------------------------------------------------

subplot(1,2,2);
hold on;

plot(NoBrush.AMP_uM(idx_nb), NoBrush.Omega_Np_over_N0_noBrush(idx_nb), ...
    'k--', ...
    'LineWidth', 2, ...
    'DisplayName', 'No brush');

Eter_values = unique(PanelB.EpepB_ter_kBT);
Eter_values = sort(Eter_values, 'descend');  % 0, -0.5, -1.0

for i = 1:length(Eter_values)

    Eter = Eter_values(i);

    idx = PanelB.EpepB_ter_kBT == Eter & ...
          PanelB.AMP_uM <= display_limit;

    x = PanelB.AMP_uM(idx);
    y = PanelB.Omega_Np_over_N0_brush(idx);

    [x, order] = sort(x);
    y = y(order);

nMarkers = 5;
offset = 2*(i - 1);

base_idx = round(linspace(1, length(x), nMarkers + 2));
base_idx = base_idx(2:end-1);

marker_idx = base_idx + offset;
marker_idx = marker_idx(marker_idx >= 1 & marker_idx <= length(x));

plot(x, y, ...
    'LineStyle', lineStyles{i}, ...
    'Color', colors(i, :), ...
    'LineWidth', 1.6, ...
    'Marker', markers{i}, ...
    'MarkerIndices', marker_idx, ...
    'MarkerSize', 6, ...
    'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', colors(i, :), ...
    'DisplayName', sprintf('$\\epsilon_{\\mathrm{att}}^{\\mathrm{ter}}=%.2g$', Eter));
end

xlabel('[AMP] ($\mu$M)', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('$\Omega N_p/N_0$', 'Interpreter', 'latex', 'FontSize', 13);
title('(b) Ternary attraction sweep', ...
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

%% Make y-limits identical for both panels

subplot(1,2,1);
ylim([0.06, 0.185]);

subplot(1,2,2);
ylim([0.06, 0.185]);

%% Overall title

%sgtitle('Primary peptide area coverage sensitivity for Protegrin', ...
%    'Interpreter', 'latex', ...
%    'FontSize', 15);

%% Save figure

output_png = 'Fig1ProtegrinOmega4H12.png';
output_fig = 'Fig1ProtegrinOmega4H12.fig';

exportgraphics(gcf, output_png, 'Resolution', 600);
savefig(gcf, output_fig);

fprintf('\nSaved figure files:\n');
fprintf('%s\n', output_png);
fprintf('%s\n', output_fig);