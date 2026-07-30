%% Plot_Mg_Sweep_Na100mM.m
% Reads equilibrium coverage results from:
%   Mg_Sweep_Na100mM.xlsx
%
% Produces a two-panel figure:
%   (a) Magainin-II
%   (b) LL-37
%
% Line colour:
%   Mg2+ concentration
%
% Line style:
%   Solid  = brush model
%   Dashed = no-brush model
%
% Fixed condition:
%   [Na+] = 100 mM

clear;
clc;
close all;

%% =========================================================
%  FILE AND FIGURE SETTINGS
%% =========================================================

input_file = 'Mg_Sweep_Na100mM.xlsx';

output_png = 'Mg_Sweep_Na100mM.png';
output_pdf = 'Mg_Sweep_Na100mM.pdf';
output_fig = 'Mg_Sweep_Na100mM.fig';

mg_values_mM = [0, 0.5, 1, 5];

target_Mag  = 0.10;
target_LL37 = 0.05;

x_limits = [0, 20];
y_limits = [0, 0.20];

% Colours corresponding to:
% [Mg2+] = 0, 0.5, 1, and 5 mM
colors = [
    0.0000, 0.4470, 0.7410
    0.8500, 0.3250, 0.0980
    0.9290, 0.6940, 0.1250
    0.4940, 0.1840, 0.5560
    ];

line_width = 2.2;
threshold_line_width = 1.4;

font_name = 'Times New Roman';
axis_font_size = 14;
label_font_size = 16;
title_font_size = 16;
legend_font_size = 12;

%% =========================================================
%  CHECK INPUT FILE
%% =========================================================

if ~isfile(input_file)
    error('Input file not found: %s', input_file);
end

%% =========================================================
%  READ EXCEL DATA
%% =========================================================

Mag_Brush = readtable(input_file, ...
    'Sheet', 'Magainin_Brush');

Mag_NoBrush = readtable(input_file, ...
    'Sheet', 'Magainin_NoBrush');

LL37_Brush = readtable(input_file, ...
    'Sheet', 'LL37_Brush');

LL37_NoBrush = readtable(input_file, ...
    'Sheet', 'LL37_NoBrush');

%% =========================================================
%  CHECK REQUIRED COLUMNS
%% =========================================================

required_brush_columns = {
    'AMP_uM'
    'Mg_mM'
    'QNp_N0'
    'ExitFlag'
    };

required_no_brush_columns = {
    'AMP_uM'
    'Mg_mM'
    'QNp_N0'
    'ExitFlag'
    };

check_required_columns( ...
    Mag_Brush, required_brush_columns, 'Magainin_Brush');

check_required_columns( ...
    Mag_NoBrush, required_no_brush_columns, 'Magainin_NoBrush');

check_required_columns( ...
    LL37_Brush, required_brush_columns, 'LL37_Brush');

check_required_columns( ...
    LL37_NoBrush, required_no_brush_columns, 'LL37_NoBrush');

%% =========================================================
%  REPORT NON-CONVERGED POINTS
%% =========================================================

fprintf('Non-converged points found in workbook:\n');
fprintf('  Magainin-II, brush:    %d\n', ...
    sum(Mag_Brush.ExitFlag <= 0));
fprintf('  Magainin-II, no brush: %d\n', ...
    sum(Mag_NoBrush.ExitFlag <= 0));
fprintf('  LL-37, brush:          %d\n', ...
    sum(LL37_Brush.ExitFlag <= 0));
fprintf('  LL-37, no brush:       %d\n', ...
    sum(LL37_NoBrush.ExitFlag <= 0));

% Only converged, finite solutions are plotted.
Mag_Brush = filter_valid_rows(Mag_Brush);
Mag_NoBrush = filter_valid_rows(Mag_NoBrush);

LL37_Brush = filter_valid_rows(LL37_Brush);
LL37_NoBrush = filter_valid_rows(LL37_NoBrush);

%% =========================================================
%  CREATE FIGURE
%% =========================================================

fig = figure( ...
    'Color', 'w', ...
    'Units', 'pixels', ...
    'Position', [100, 100, 1400, 720]);

layout = tiledlayout(fig, 1, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

%% =========================================================
%  PANEL (a): MAGAININ-II
%% =========================================================

ax1 = nexttile(layout, 1);
hold(ax1, 'on');

plot_peptide_panel( ...
    ax1, ...
    Mag_Brush, ...
    Mag_NoBrush, ...
    mg_values_mM, ...
    colors, ...
    line_width);

yline(ax1, target_Mag, 'k--', ...
    'LineWidth', threshold_line_width, ...
    'HandleVisibility', 'off');

xlabel(ax1, '[AMP] (\muM)', ...
    'FontName', font_name, ...
    'FontSize', label_font_size, ...
    'FontWeight', 'normal');

ylabel(ax1, 'QN_p/N_0', ...
    'FontName', font_name, ...
    'FontSize', label_font_size, ...
    'FontWeight', 'normal');

title(ax1, '(a) Magainin-II', ...
    'FontName', font_name, ...
    'FontSize', title_font_size, ...
    'FontWeight', 'normal');

xlim(ax1, x_limits);
ylim(ax1, y_limits);

pbaspect(ax1, [1 1 1]);

xticks(ax1, 0:5:20);
yticks(ax1, 0:0.05:0.20);

set(ax1, ...
    'FontName', font_name, ...
    'FontSize', axis_font_size, ...
    'LineWidth', 1.1, ...
    'Box', 'on', ...
    'Layer', 'top');

grid(ax1, 'on');
ax1.GridAlpha = 0.22;
ax1.GridColor = [0.55 0.55 0.55];

%% =========================================================
%  PANEL (b): LL-37
%% =========================================================

ax2 = nexttile(layout, 2);
hold(ax2, 'on');

plot_peptide_panel( ...
    ax2, ...
    LL37_Brush, ...
    LL37_NoBrush, ...
    mg_values_mM, ...
    colors, ...
    line_width);

yline(ax2, target_LL37, 'k--', ...
    'LineWidth', threshold_line_width, ...
    'HandleVisibility', 'off');

xlabel(ax2, '[AMP] (\muM)', ...
    'FontName', font_name, ...
    'FontSize', label_font_size, ...
    'FontWeight', 'normal');

ylabel(ax2, 'QN_p/N_0', ...
    'FontName', font_name, ...
    'FontSize', label_font_size, ...
    'FontWeight', 'normal');

title(ax2, '(b) LL-37', ...
    'FontName', font_name, ...
    'FontSize', title_font_size, ...
    'FontWeight', 'normal');

xlim(ax2, x_limits);
ylim(ax2, y_limits);

pbaspect(ax2, [1 1 1]);

xticks(ax2, 0:5:20);
yticks(ax2, 0:0.05:0.20);

set(ax2, ...
    'FontName', font_name, ...
    'FontSize', axis_font_size, ...
    'LineWidth', 1.1, ...
    'Box', 'on', ...
    'Layer', 'top');

grid(ax2, 'on');
ax2.GridAlpha = 0.22;
ax2.GridColor = [0.55 0.55 0.55];

%% =========================================================
%  SEPARATE LEGENDS
%% =========================================================

% ---------- Legend for panel (a) ----------
legend_handles_a = gobjects(0);
legend_labels_a = {};

% Model-type handles
legend_handles_a(end+1) = plot(ax1, NaN, NaN, ...
    'k-', ...
    'LineWidth', line_width);

legend_labels_a{end+1} = 'Brush';

legend_handles_a(end+1) = plot(ax1, NaN, NaN, ...
    'k--', ...
    'LineWidth', line_width);

legend_labels_a{end+1} = 'No brush';

% Mg2+ colour handles
for mg_idx = 1:numel(mg_values_mM)

    legend_handles_a(end+1) = plot(ax1, NaN, NaN, ...
        '-', ...
        'Color', colors(mg_idx, :), ...
        'LineWidth', line_width);

    legend_labels_a{end+1} = sprintf( ...
        '[Mg^{2+}] = %g mM', mg_values_mM(mg_idx));
end

legend(ax1, ...
    legend_handles_a, ...
    legend_labels_a, ...
    'Location', 'southeast', ...
    'FontName', font_name, ...
    'FontSize', legend_font_size, ...
    'Interpreter', 'tex', ...
    'Box', 'off');


% ---------- Legend for panel (b) ----------
legend_handles_b = gobjects(0);
legend_labels_b = {};

legend_handles_b(end+1) = plot(ax2, NaN, NaN, ...
    'k-', ...
    'LineWidth', line_width);

legend_labels_b{end+1} = 'Brush';

legend_handles_b(end+1) = plot(ax2, NaN, NaN, ...
    'k--', ...
    'LineWidth', line_width);

legend_labels_b{end+1} = 'No brush';

for mg_idx = 1:numel(mg_values_mM)

    legend_handles_b(end+1) = plot(ax2, NaN, NaN, ...
        '-', ...
        'Color', colors(mg_idx, :), ...
        'LineWidth', line_width);

    legend_labels_b{end+1} = sprintf( ...
        '[Mg^{2+}] = %g mM', mg_values_mM(mg_idx));
end

legend(ax2, ...
    legend_handles_b, ...
    legend_labels_b, ...
    'Location', 'southeast', ...
    'FontName', font_name, ...
    'FontSize', legend_font_size, ...
    'Interpreter', 'tex', ...
    'Box', 'off');

%% =========================================================
%  EXPORT FIGURE
%% =========================================================

exportgraphics(fig, output_png, ...
    'Resolution', 600);

exportgraphics(fig, output_pdf, ...
    'ContentType', 'vector');

savefig(fig, output_fig);

fprintf('\nFigure saved as:\n');
fprintf('  %s\n', output_png);
fprintf('  %s\n', output_pdf);
fprintf('  %s\n', output_fig);

%% =========================================================
%  LOCAL FUNCTION: PLOT ONE PEPTIDE PANEL
%% =========================================================

function plot_peptide_panel( ...
    ax, BrushTable, NoBrushTable, ...
    mg_values_mM, colors, line_width)

    mg_tolerance = 1e-10;

    for mg_idx = 1:numel(mg_values_mM)

        mg_value = mg_values_mM(mg_idx);

        %% Brush model

        brush_mask = abs(BrushTable.Mg_mM - mg_value) ...
            < mg_tolerance;

        brush_data = BrushTable(brush_mask, :);

        brush_data = sortrows(brush_data, 'AMP_uM');

        if ~isempty(brush_data)

            plot(ax, ...
                brush_data.AMP_uM, ...
                brush_data.QNp_N0, ...
                '-', ...
                'Color', colors(mg_idx, :), ...
                'LineWidth', line_width, ...
                'HandleVisibility', 'off');
        end

        %% No-brush model

        no_brush_mask = abs(NoBrushTable.Mg_mM - mg_value) ...
            < mg_tolerance;

        no_brush_data = NoBrushTable(no_brush_mask, :);

        no_brush_data = sortrows(no_brush_data, 'AMP_uM');

        if ~isempty(no_brush_data)

            plot(ax, ...
                no_brush_data.AMP_uM, ...
                no_brush_data.QNp_N0, ...
                '--', ...
                'Color', colors(mg_idx, :), ...
                'LineWidth', line_width, ...
                'HandleVisibility', 'off');
        end
    end
end

%% =========================================================
%  LOCAL FUNCTION: FILTER INVALID RESULTS
%% =========================================================

function T = filter_valid_rows(T)

    valid_rows = ...
        T.ExitFlag > 0 & ...
        isfinite(T.AMP_uM) & ...
        isfinite(T.Mg_mM) & ...
        isfinite(T.QNp_N0);

    T = T(valid_rows, :);
end

%% =========================================================
%  LOCAL FUNCTION: CHECK EXCEL COLUMNS
%% =========================================================

function check_required_columns(T, required_columns, sheet_name)

    existing_columns = T.Properties.VariableNames;

    missing_columns = setdiff( ...
        required_columns, existing_columns);

    if ~isempty(missing_columns)

        error( ...
            'Sheet "%s" is missing required columns: %s', ...
            sheet_name, ...
            strjoin(missing_columns, ', '));
    end
end