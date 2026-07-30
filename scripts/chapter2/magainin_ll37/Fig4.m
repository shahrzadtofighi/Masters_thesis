%% Plot_MIC_vs_CellDensity_MultipleMg_BothModels.m
% Calculates and plots MIC as a function of bacterial cell density for:
%   (a) Magainin-II
%   (b) LL-37
%
% Models:
%   No brush
%   Brush
%
% Fixed monovalent salt:
%   [Na+] = 100 mM
%
% Selected divalent salt concentrations:
%   [Mg2+] = 0, 1, and 5 mM
%
% Magainin-II MIC0 values are read from:
%   MIC0_vs_Mg_Na100mM_ThresholdWarmStart.xlsx
%
% LL-37 MIC0 values are read from:
%   MIC0_vs_Mg_LL37_DenseGrid.xlsx
%
% The inoculum-effect relation is:
%
%   MIC(C_B) = MIC0 + [(P/L)(A/a) + Nt] * (10^9/NA) * C_B
%
% Current assumption:
%   Nt = 0 for both models.
%
% Therefore, within each peptide, brush and no-brush curves have
% the same inoculum-effect slope and differ through their MIC0 values.
%
% Outputs:
%   MIC_vs_CellDensity_MultipleMg_BothModels.fig
%   MIC_vs_CellDensity_MultipleMg_BothModels.png
%   MIC_vs_CellDensity_MultipleMg_BothModels.pdf
%   MIC_vs_CellDensity_MultipleMg_BothModels.xlsx

clear;
clc;
close all;

%% =========================================================
%  FILE SETTINGS
%% =========================================================

input_file_Mag = ...
    'MIC0_vs_Mg_Na100mM_ThresholdWarmStart.xlsx';

input_file_LL37 = ...
    'MIC0_vs_Mg_LL37_DenseGrid.xlsx';

output_fig = ...
    'MIC_vs_CellDensity_MultipleMg_BothModels.fig';

output_png = ...
    'MIC_vs_CellDensity_MultipleMg_BothModels.png';

output_pdf = ...
    'MIC_vs_CellDensity_MultipleMg_BothModels.pdf';

output_xlsx = ...
    'MIC_vs_CellDensity_MultipleMg_BothModels.xlsx';

if ~isfile(input_file_Mag)
    error('Magainin-II input workbook not found: %s', ...
        input_file_Mag);
end

if ~isfile(input_file_LL37)
    error('LL-37 input workbook not found: %s', ...
        input_file_LL37);
end

%% =========================================================
%  ENVIRONMENTAL CONDITIONS
%% =========================================================

na_fixed_mM = 100;

mg_selected_mM = [0, 1, 5];

%% =========================================================
%  BACTERIAL CELL-DENSITY RANGE
%% =========================================================

C_B = logspace(8, 11, 250);     % cells/mL

x_limits = [1e8, 1e11];

x_tick_values = 10.^(8:11);

%% =========================================================
%  READ MIC0 DATA
%% =========================================================

Mag = readtable( ...
    input_file_Mag, ...
    'Sheet', 'Magainin_Summary');

LL37 = readtable( ...
    input_file_LL37, ...
    'Sheet', 'LL37_Summary');

%% =========================================================
%  CONVERT STATUS COLUMNS TO STRINGS
%% =========================================================

Mag.Status_NoBrush = string(Mag.Status_NoBrush);
Mag.Status_Brush   = string(Mag.Status_Brush);

LL37.Status_NoBrush = string(LL37.Status_NoBrush);
LL37.Status_Brush   = string(LL37.Status_Brush);

%% =========================================================
%  DETECT Mg COLUMN NAMES
%% =========================================================

mag_variable_names = Mag.Properties.VariableNames;
ll37_variable_names = LL37.Properties.VariableNames;

if ismember('Mg_mM', mag_variable_names)

    mag_Mg_column = Mag.Mg_mM;

elseif ismember('Mg2_mM', mag_variable_names)

    mag_Mg_column = Mag.Mg2_mM;

else

    error(['Could not find an Mg concentration column in ' ...
        'Magainin_Summary.']);
end

if ismember('Mg_mM', ll37_variable_names)

    ll37_Mg_column = LL37.Mg_mM;

elseif ismember('Mg2_mM', ll37_variable_names)

    ll37_Mg_column = LL37.Mg2_mM;

else

    error(['Could not find an Mg concentration column in ' ...
        'LL37_Summary.']);
end

%% =========================================================
%  EXTRACT SELECTED MIC0 VALUES
%% =========================================================

n_mg = numel(mg_selected_mM);

MIC0_Mag_NoBrush = NaN(1, n_mg);
MIC0_Mag_Brush   = NaN(1, n_mg);

MIC0_LL37_NoBrush = NaN(1, n_mg);
MIC0_LL37_Brush   = NaN(1, n_mg);

mg_tolerance = 1e-9;

for mg_idx = 1:n_mg

    mg_value = mg_selected_mM(mg_idx);

    mag_mask = ...
        abs(mag_Mg_column - mg_value) < mg_tolerance;

    ll37_mask = ...
        abs(ll37_Mg_column - mg_value) < mg_tolerance;

    if sum(mag_mask) ~= 1

        error(['Expected exactly one Magainin-II result at ' ...
            '[Mg2+] = %.3g mM, but found %d.'], ...
            mg_value, ...
            sum(mag_mask));
    end

    if sum(ll37_mask) ~= 1

        error(['Expected exactly one LL-37 result at ' ...
            '[Mg2+] = %.3g mM, but found %d.'], ...
            mg_value, ...
            sum(ll37_mask));
    end

    %% Validate Magainin-II statuses

    if Mag.Status_NoBrush(mag_mask) ~= "OK"

        error(['Magainin-II no-brush MIC0 at [Mg2+] = %.3g mM ' ...
            'has status: %s'], ...
            mg_value, ...
            Mag.Status_NoBrush(mag_mask));
    end

    if Mag.Status_Brush(mag_mask) ~= "OK"

        error(['Magainin-II brush MIC0 at [Mg2+] = %.3g mM ' ...
            'has status: %s'], ...
            mg_value, ...
            Mag.Status_Brush(mag_mask));
    end

    %% Validate LL-37 statuses

    if LL37.Status_NoBrush(ll37_mask) ~= "OK"

        error(['LL-37 no-brush MIC0 at [Mg2+] = %.3g mM ' ...
            'has status: %s'], ...
            mg_value, ...
            LL37.Status_NoBrush(ll37_mask));
    end

    if LL37.Status_Brush(ll37_mask) ~= "OK"

        error(['LL-37 brush MIC0 at [Mg2+] = %.3g mM ' ...
            'has status: %s'], ...
            mg_value, ...
            LL37.Status_Brush(ll37_mask));
    end

    %% Extract Magainin-II MIC0 values

    MIC0_Mag_NoBrush(mg_idx) = ...
        Mag.MIC0_NoBrush_uM(mag_mask);

    MIC0_Mag_Brush(mg_idx) = ...
        Mag.MIC0_Brush_uM(mag_mask);

    %% Extract LL-37 MIC0 values

    MIC0_LL37_NoBrush(mg_idx) = ...
        LL37.MIC0_NoBrush_uM(ll37_mask);

    MIC0_LL37_Brush(mg_idx) = ...
        LL37.MIC0_Brush_uM(ll37_mask);
end

%% =========================================================
%  PRINT SELECTED MIC0 VALUES
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Selected MIC0 values\n');
fprintf('Fixed [Na+] = %.1f mM\n', na_fixed_mM);
fprintf('============================================================\n');

for mg_idx = 1:n_mg

    fprintf('\n[Mg2+] = %.2f mM\n', ...
        mg_selected_mM(mg_idx));

    fprintf('  Magainin-II no brush: %.8g microM\n', ...
        MIC0_Mag_NoBrush(mg_idx));

    fprintf('  Magainin-II brush:    %.8g microM\n', ...
        MIC0_Mag_Brush(mg_idx));

    fprintf('  LL-37 no brush:       %.8g microM\n', ...
        MIC0_LL37_NoBrush(mg_idx));

    fprintf('  LL-37 brush:          %.8g microM\n', ...
        MIC0_LL37_Brush(mg_idx));
end

%% =========================================================
%  INOCULUM-EFFECT PARAMETERS
%% =========================================================

NA = 6.022e23;                  % molecules/mol

% Total bacterial membrane area per cell.
A_cell_A2 = 1.2e9;             % Angstrom^2/cell

% Membrane headgroup area.
a_lipid_A2 = 71;               % Angstrom^2/site

% Threshold peptide-to-lipid ratios.
PL_Mag = 0.10;
PL_LL37 = 0.05;

% Number of peptides trapped outside the membrane per cell.
Nt_Mag_NoBrush = 0;
Nt_Mag_Brush   = 0;

Nt_LL37_NoBrush = 0;
Nt_LL37_Brush   = 0;

% Number of membrane sites per bacterial cell.
sites_per_cell = A_cell_A2 / a_lipid_A2;

% Conversion from molecules/mL to microM.
molecules_per_mL_to_uM = 1e9 / NA;

%% =========================================================
%  CALCULATE INOCULUM-EFFECT SLOPES
%% =========================================================
% Units:
%   microM*mL/cell

slope_Mag_NoBrush = ...
    (PL_Mag * sites_per_cell + Nt_Mag_NoBrush) ...
    * molecules_per_mL_to_uM;

slope_Mag_Brush = ...
    (PL_Mag * sites_per_cell + Nt_Mag_Brush) ...
    * molecules_per_mL_to_uM;

slope_LL37_NoBrush = ...
    (PL_LL37 * sites_per_cell + Nt_LL37_NoBrush) ...
    * molecules_per_mL_to_uM;

slope_LL37_Brush = ...
    (PL_LL37 * sites_per_cell + Nt_LL37_Brush) ...
    * molecules_per_mL_to_uM;

fprintf('\n============================================================\n');
fprintf('Inoculum-effect slopes\n');
fprintf('============================================================\n');

fprintf('Magainin-II no brush: %.8e microM*mL/cell\n', ...
    slope_Mag_NoBrush);

fprintf('Magainin-II brush:    %.8e microM*mL/cell\n', ...
    slope_Mag_Brush);

fprintf('LL-37 no brush:       %.8e microM*mL/cell\n', ...
    slope_LL37_NoBrush);

fprintf('LL-37 brush:          %.8e microM*mL/cell\n', ...
    slope_LL37_Brush);

%% =========================================================
%  CALCULATE MIC(C_B)
%% =========================================================

MIC_Mag_NoBrush = NaN(n_mg, numel(C_B));
MIC_Mag_Brush   = NaN(n_mg, numel(C_B));

MIC_LL37_NoBrush = NaN(n_mg, numel(C_B));
MIC_LL37_Brush   = NaN(n_mg, numel(C_B));

for mg_idx = 1:n_mg

    MIC_Mag_NoBrush(mg_idx, :) = ...
        MIC0_Mag_NoBrush(mg_idx) ...
        + slope_Mag_NoBrush .* C_B;

    MIC_Mag_Brush(mg_idx, :) = ...
        MIC0_Mag_Brush(mg_idx) ...
        + slope_Mag_Brush .* C_B;

    MIC_LL37_NoBrush(mg_idx, :) = ...
        MIC0_LL37_NoBrush(mg_idx) ...
        + slope_LL37_NoBrush .* C_B;

    MIC_LL37_Brush(mg_idx, :) = ...
        MIC0_LL37_Brush(mg_idx) ...
        + slope_LL37_Brush .* C_B;
end

%% =========================================================
%  STYLE SETTINGS
%% =========================================================

font_name = 'Times New Roman';

axis_font_size   = 14;
label_font_size  = 16;
title_font_size  = 16;
legend_font_size = 10;

line_width = 2.3;
marker_size = 5.5;

% Colors represent Mg2+ concentration.
mg_colors = [
    0.0000, 0.4470, 0.7410
    0.8500, 0.3250, 0.0980
    0.4660, 0.6740, 0.1880
    ];

% Markers represent Mg2+ concentration.
marker_symbols = {'o', 's', '^'};

% Line styles represent model.
line_style_no_brush = '--';
line_style_brush    = '-';

marker_indices = 1:18:numel(C_B);

%% =========================================================
%  Y-AXIS LIMITS
%% =========================================================

mag_max = max([ ...
    MIC_Mag_NoBrush(:); ...
    MIC_Mag_Brush(:)]);

ll37_max = max([ ...
    MIC_LL37_NoBrush(:); ...
    MIC_LL37_Brush(:)]);

y_limits_Mag = [0, 1.06 * mag_max];
y_limits_LL37 = [0, 1.06 * ll37_max];

%% =========================================================
%  CREATE FIGURE
%% =========================================================

fig = figure( ...
    'Color', 'w', ...
    'Units', 'pixels', ...
    'Position', [100, 100, 1500, 760]);

layout = tiledlayout( ...
    fig, ...
    1, ...
    2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

%% =========================================================
%  PANEL (a): MAGAININ-II
%% =========================================================

ax1 = nexttile(layout, 1);
hold(ax1, 'on');

mag_handles = gobjects(1, 2*n_mg);
mag_legend_labels = strings(1, 2*n_mg);

handle_idx = 0;

for mg_idx = 1:n_mg

    %% No-brush curve

    handle_idx = handle_idx + 1;

    mag_handles(handle_idx) = semilogx( ...
        ax1, ...
        C_B, ...
        MIC_Mag_NoBrush(mg_idx, :), ...
        'LineStyle', line_style_no_brush, ...
        'Color', mg_colors(mg_idx, :), ...
        'LineWidth', line_width, ...
        'Marker', marker_symbols{mg_idx}, ...
        'MarkerIndices', marker_indices, ...
        'MarkerSize', marker_size, ...
        'MarkerFaceColor', 'none', ...
        'MarkerEdgeColor', mg_colors(mg_idx, :));

    mag_legend_labels(handle_idx) = compose( ...
        '%.2g mM, no brush', ...
        mg_selected_mM(mg_idx));

    %% Brush curve

    handle_idx = handle_idx + 1;

    mag_handles(handle_idx) = semilogx( ...
        ax1, ...
        C_B, ...
        MIC_Mag_Brush(mg_idx, :), ...
        'LineStyle', line_style_brush, ...
        'Color', mg_colors(mg_idx, :), ...
        'LineWidth', line_width, ...
        'Marker', marker_symbols{mg_idx}, ...
        'MarkerIndices', marker_indices, ...
        'MarkerSize', marker_size, ...
        'MarkerFaceColor', mg_colors(mg_idx, :), ...
        'MarkerEdgeColor', mg_colors(mg_idx, :));

    mag_legend_labels(handle_idx) = compose( ...
        '%.2g mM, brush', ...
        mg_selected_mM(mg_idx));
end

xlabel(ax1, ...
    'Bacterial cell density, C_B (cells/mL)', ...
    'FontName', font_name, ...
    'FontSize', label_font_size, ...
    'FontWeight', 'normal');

ylabel(ax1, ...
    'MIC (\muM)', ...
    'FontName', font_name, ...
    'FontSize', label_font_size, ...
    'FontWeight', 'normal');

title(ax1, ...
    '(a) Magainin-II', ...
    'FontName', font_name, ...
    'FontSize', title_font_size, ...
    'FontWeight', 'normal');

xlim(ax1, x_limits);
ylim(ax1, y_limits_Mag);

xticks(ax1, x_tick_values);

pbaspect(ax1, [1, 1, 1]);

set(ax1, ...
    'XScale', 'log', ...
    'FontName', font_name, ...
    'FontSize', axis_font_size, ...
    'LineWidth', 1.1, ...
    'Box', 'on', ...
    'Layer', 'top');

grid(ax1, 'on');
grid(ax1, 'minor');

ax1.GridAlpha = 0.22;
ax1.MinorGridAlpha = 0.12;

ax1.GridColor = [0.55, 0.55, 0.55];
ax1.MinorGridColor = [0.65, 0.65, 0.65];

legend(ax1, ...
    mag_handles, ...
    cellstr(mag_legend_labels), ...
    'Location', 'northwest', ...
    'FontName', font_name, ...
    'FontSize', legend_font_size, ...
    'NumColumns', 2, ...
    'Box', 'off');

%% =========================================================
%  PANEL (b): LL-37
%% =========================================================

ax2 = nexttile(layout, 2);
hold(ax2, 'on');

ll37_handles = gobjects(1, 2*n_mg);
ll37_legend_labels = strings(1, 2*n_mg);

handle_idx = 0;

for mg_idx = 1:n_mg

    %% No-brush curve

    handle_idx = handle_idx + 1;

    ll37_handles(handle_idx) = semilogx( ...
        ax2, ...
        C_B, ...
        MIC_LL37_NoBrush(mg_idx, :), ...
        'LineStyle', line_style_no_brush, ...
        'Color', mg_colors(mg_idx, :), ...
        'LineWidth', line_width, ...
        'Marker', marker_symbols{mg_idx}, ...
        'MarkerIndices', marker_indices, ...
        'MarkerSize', marker_size, ...
        'MarkerFaceColor', 'none', ...
        'MarkerEdgeColor', mg_colors(mg_idx, :));

    ll37_legend_labels(handle_idx) = compose( ...
        '%.2g mM, no brush', ...
        mg_selected_mM(mg_idx));

    %% Brush curve

    handle_idx = handle_idx + 1;

    ll37_handles(handle_idx) = semilogx( ...
        ax2, ...
        C_B, ...
        MIC_LL37_Brush(mg_idx, :), ...
        'LineStyle', line_style_brush, ...
        'Color', mg_colors(mg_idx, :), ...
        'LineWidth', line_width, ...
        'Marker', marker_symbols{mg_idx}, ...
        'MarkerIndices', marker_indices, ...
        'MarkerSize', marker_size, ...
        'MarkerFaceColor', mg_colors(mg_idx, :), ...
        'MarkerEdgeColor', mg_colors(mg_idx, :));

    ll37_legend_labels(handle_idx) = compose( ...
        '%.2g mM, brush', ...
        mg_selected_mM(mg_idx));
end

xlabel(ax2, ...
    'Bacterial cell density, C_B (cells/mL)', ...
    'FontName', font_name, ...
    'FontSize', label_font_size, ...
    'FontWeight', 'normal');

ylabel(ax2, ...
    'MIC (\muM)', ...
    'FontName', font_name, ...
    'FontSize', label_font_size, ...
    'FontWeight', 'normal');

title(ax2, ...
    '(b) LL-37', ...
    'FontName', font_name, ...
    'FontSize', title_font_size, ...
    'FontWeight', 'normal');

xlim(ax2, x_limits);
ylim(ax2, y_limits_LL37);

xticks(ax2, x_tick_values);

pbaspect(ax2, [1, 1, 1]);

set(ax2, ...
    'XScale', 'log', ...
    'FontName', font_name, ...
    'FontSize', axis_font_size, ...
    'LineWidth', 1.1, ...
    'Box', 'on', ...
    'Layer', 'top');

grid(ax2, 'on');
grid(ax2, 'minor');

ax2.GridAlpha = 0.22;
ax2.MinorGridAlpha = 0.12;

ax2.GridColor = [0.55, 0.55, 0.55];
ax2.MinorGridColor = [0.65, 0.65, 0.65];

legend(ax2, ...
    ll37_handles, ...
    cellstr(ll37_legend_labels), ...
    'Location', 'northwest', ...
    'FontName', font_name, ...
    'FontSize', legend_font_size, ...
    'NumColumns', 2, ...
    'Box', 'off');

%% =========================================================
%  EXPORT FIGURE
%% =========================================================

savefig(fig, output_fig);

exportgraphics( ...
    fig, ...
    output_png, ...
    'Resolution', 600);

exportgraphics( ...
    fig, ...
    output_pdf, ...
    'ContentType', 'vector');

%% =========================================================
%  PREPARE EXCEL OUTPUT
%% =========================================================

Cell_Density_cells_per_mL = C_B(:);

Mag_Output = table(Cell_Density_cells_per_mL);
LL37_Output = table(Cell_Density_cells_per_mL);

for mg_idx = 1:n_mg

    mg_text = strrep( ...
        sprintf('%.2g', mg_selected_mM(mg_idx)), ...
        '.', ...
        '_');

    %% Magainin-II output names

    mag_nb_variable_name = ...
        ['MIC_NoBrush_Mg_' mg_text '_mM_uM'];

    mag_b_variable_name = ...
        ['MIC_Brush_Mg_' mg_text '_mM_uM'];

    %% LL-37 output names

    ll37_nb_variable_name = ...
        ['MIC_NoBrush_Mg_' mg_text '_mM_uM'];

    ll37_b_variable_name = ...
        ['MIC_Brush_Mg_' mg_text '_mM_uM'];

    Mag_Output.(mag_nb_variable_name) = ...
        MIC_Mag_NoBrush(mg_idx, :)';

    Mag_Output.(mag_b_variable_name) = ...
        MIC_Mag_Brush(mg_idx, :)';

    LL37_Output.(ll37_nb_variable_name) = ...
        MIC_LL37_NoBrush(mg_idx, :)';

    LL37_Output.(ll37_b_variable_name) = ...
        MIC_LL37_Brush(mg_idx, :)';
end

MIC0_Summary = table( ...
    mg_selected_mM(:), ...
    MIC0_Mag_NoBrush(:), ...
    MIC0_Mag_Brush(:), ...
    MIC0_LL37_NoBrush(:), ...
    MIC0_LL37_Brush(:), ...
    'VariableNames', { ...
    'Mg_mM', ...
    'MIC0_Magainin_NoBrush_uM', ...
    'MIC0_Magainin_Brush_uM', ...
    'MIC0_LL37_NoBrush_uM', ...
    'MIC0_LL37_Brush_uM' ...
    });

Parameter = {
    'Magainin-II input workbook'
    'LL-37 input workbook'
    'Fixed Na concentration'
    'Minimum bacterial cell density'
    'Maximum bacterial cell density'
    'Number of cell-density points'
    'Cell membrane area'
    'Lipid headgroup area'
    'Magainin-II P/L threshold'
    'LL-37 P/L threshold'
    'Magainin-II no-brush Nt'
    'Magainin-II brush Nt'
    'LL-37 no-brush Nt'
    'LL-37 brush Nt'
    'Magainin-II no-brush slope'
    'Magainin-II brush slope'
    'LL-37 no-brush slope'
    'LL-37 brush slope'
    };

Value = {
    input_file_Mag
    input_file_LL37
    na_fixed_mM
    min(C_B)
    max(C_B)
    numel(C_B)
    A_cell_A2
    a_lipid_A2
    PL_Mag
    PL_LL37
    Nt_Mag_NoBrush
    Nt_Mag_Brush
    Nt_LL37_NoBrush
    Nt_LL37_Brush
    slope_Mag_NoBrush
    slope_Mag_Brush
    slope_LL37_NoBrush
    slope_LL37_Brush
    };

Unit = {
    ''
    ''
    'mM'
    'cells/mL'
    'cells/mL'
    ''
    'Angstrom^2/cell'
    'Angstrom^2/site'
    ''
    ''
    'peptides/cell'
    'peptides/cell'
    'peptides/cell'
    'peptides/cell'
    'microM*mL/cell'
    'microM*mL/cell'
    'microM*mL/cell'
    'microM*mL/cell'
    };

Parameters = table(Parameter, Value, Unit);

%% =========================================================
%  WRITE EXCEL OUTPUT
%% =========================================================

if isfile(output_xlsx)
    delete(output_xlsx);
end

writetable( ...
    Parameters, ...
    output_xlsx, ...
    'Sheet', 'Parameters');

writetable( ...
    MIC0_Summary, ...
    output_xlsx, ...
    'Sheet', 'MIC0_Summary');

writetable( ...
    Mag_Output, ...
    output_xlsx, ...
    'Sheet', 'Magainin_MIC_vs_CB');

writetable( ...
    LL37_Output, ...
    output_xlsx, ...
    'Sheet', 'LL37_MIC_vs_CB');

%% =========================================================
%  FINAL MESSAGE
%% =========================================================

fprintf('\n============================================================\n');
fprintf('Cell-density figure completed\n');
fprintf('============================================================\n');

fprintf('Fixed [Na+] = %.1f mM\n', ...
    na_fixed_mM);

fprintf('Selected [Mg2+] values: ');

fprintf('%.2g ', ...
    mg_selected_mM);

fprintf('mM\n');

fprintf('Bacterial density range: %.1e to %.1e cells/mL\n', ...
    min(C_B), ...
    max(C_B));

fprintf('\nFiles saved:\n');
fprintf('  %s\n', output_fig);
fprintf('  %s\n', output_png);
fprintf('  %s\n', output_pdf);
fprintf('  %s\n', output_xlsx);