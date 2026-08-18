clear; clc; close all;

%% ============================================================
% Data
% ============================================================

x = 0:0.1:1;

qc_sim = [0.3818 0.3864 0.3848 0.3844 0.3839 0.3868 ...
          0.3878 0.3908 0.3909 0.3918 0.3934];

qc_sim_err = [0.00319623 0.00296489 0.0029525 0.00194728 0.0028625 ...
              0.00287198 0.00280024 0.00161017 0.00272717 ...
              0.00256946 0.00259074];

qc_tree = [0.124349959 0.124788188 0.125079252 0.125189589 ...
           0.125181154 0.124926239 0.124542972 0.123929906 ...
           0.123237553 0.12239379 0.121393495];

qc_1 = [0.185733252 0.186626138 0.187345302 0.187774889 ...
        0.187994344 0.187800295 0.187310916 0.186446806 ...
        0.185329944 0.183891861 0.181935647];

qc_2 = [0.348649 0.340552 0.331883 0.323937 0.316114 ...
        0.30839 0.301221 0.295349 0.289515 0.285151 0.279093];

GECC_1 = [0.433693333 0.456645833 0.477307917 0.494336667 ...
          0.5100775 0.524205833 0.535919167 0.54742125 ...
          0.556960833 0.56601375 0.574275];

GECC_1_err = [0.000316654 0.000333227 0.000344315 0.000350687 ...
              0.000354909 0.000357491 0.000357919 0.000357908 ...
              0.000356959 0.000355748 0.000353659];

GECC_2 = [0.000185584 0.073699037 0.145250916 0.213178211 ...
          0.279553765 0.34425846 0.407720266 0.46613179 ...
          0.520512863 0.568718918 0.611906077];

GECC_2_err = [1.57315E-05 0.000303149 0.000399079 0.000450398 ...
              0.000476544 0.00048222 0.000471038 0.0004469 ...
              0.0004101 0.000367591 0.000321837];

gap = qc_sim - qc_2;
gap_err = qc_sim_err;

%% ============================================================
% Style
% ============================================================

fontName = 'Arial';
fsTick   = 8.0;
fsLabel  = 9.2;
fsLegend = 7.5;
fsPanel  = 15;   % <<< 原来是 11，现在放大到 15（可再微调这一个数字）

lw_main = 1.35; lw_ref = 1.05; lw_gecc = 1.30;
ms_main = 4.6; ms_gecc = 4.3; capSize = 2.0;

col_sim  = [0.05 0.05 0.05];
col_tree = [0.58 0.58 0.58];
col_1    = [0.63 0.39 0.13];
col_2    = [0.76 0.24 0.12];
col_gap  = [0.93 0.58 0.28];

col_gecc1 = [0.20 0.55 0.74];
col_gecc2 = [0.08 0.25 0.55];
col_gecc_area = [0.56 0.75 0.88];

col_axis_left  = [0.10 0.10 0.10];
col_axis_right = col_gecc2;
grid_col       = [0.92 0.92 0.92];

%% ============================================================
% Figure
% ============================================================

fig = figure('Color','w');
fig.Units = 'centimeters';
fig.Position = [2 2 19.0 9.0];

tl = tiledlayout(fig, 1, 2, 'TileSpacing','compact', 'Padding','compact');
tl.OuterPosition = [0 0 1 0.88];

%% ============================================================
% Panel A
% ============================================================

axA = nexttile(tl,1);
hold(axA,'on'); box(axA,'off');

yyaxis(axA,'left'); hold on;

x_gap = [x, fliplr(x)];
y_gap = [qc_sim, fliplr(qc_2)];
fill(x_gap, y_gap, col_gap, 'EdgeColor','none', 'FaceAlpha',0.13);

p_tree = plot(x, qc_tree, '--', 'Color', col_tree, 'LineWidth', lw_ref);
p_1    = plot(x, qc_1, '--', 'Color', col_1, 'LineWidth', lw_ref);
p_2    = plot(x, qc_2, 'd-', 'Color', col_2, ...
    'MarkerFaceColor',[0.98 0.86 0.78], 'MarkerEdgeColor',col_2, ...
    'LineWidth',lw_main, 'MarkerSize',ms_main);
p_sim  = errorbar(x, qc_sim, qc_sim_err, 'o-', 'Color',col_sim, ...
    'MarkerFaceColor',col_sim, 'MarkerEdgeColor',col_sim, ...
    'LineWidth',lw_main, 'MarkerSize',ms_main, 'CapSize',capSize);

ylabel('Percolation threshold', 'FontName',fontName, 'FontSize',fsLabel, ...
    'Color',col_axis_left);
ylim([0 0.42]); yticks(0:0.1:0.4);
axA.YColor = col_axis_left;

yyaxis(axA,'right'); hold on;
area(x, GECC_2, 'FaceColor', col_gecc_area, 'FaceAlpha',0.12, 'EdgeColor','none');
p_gecc1 = errorbar(x, GECC_1, GECC_1_err, 's-', 'Color', col_gecc1, ...
    'MarkerFaceColor',[0.86 0.94 0.98], 'MarkerEdgeColor',col_gecc1, ...
    'LineWidth',lw_gecc, 'MarkerSize',ms_gecc, 'CapSize',capSize);
p_gecc2 = errorbar(x, GECC_2, GECC_2_err, 'o-', 'Color', col_gecc2, ...
    'MarkerFaceColor',col_gecc2, 'MarkerEdgeColor',col_gecc2, ...
    'LineWidth',lw_gecc, 'MarkerSize',ms_gecc, 'CapSize',capSize);

ylabel('GECC', 'FontName',fontName, 'FontSize',fsLabel, 'Color',col_axis_right);
ylim([0 0.68]); yticks(0:0.2:0.6);
axA.YColor = col_axis_right;

xlabel(axA, 'Conversion parameter \phi', 'Interpreter','tex', ...
    'FontName',fontName, 'FontSize',fsLabel);
xlim(axA, [-0.03 1.03]); xticks(axA, 0:0.2:1);

set(axA, 'FontName',fontName, 'FontSize',fsTick, 'LineWidth',0.75, ...
    'TickDir','out', 'TickLength',[0.013 0.013], 'Layer','top', ...
    'XColor',[0.10 0.10 0.10]);
axA.YGrid = 'on'; axA.XGrid = 'off';
axA.GridColor = grid_col; axA.GridAlpha = 0.35;

text(axA, -0.16, 1.06, 'A', 'Units','normalized', ...
    'FontName',fontName, 'FontSize',fsPanel, 'FontWeight','bold');

%% ============================================================
% Panel B
% ============================================================

axB = nexttile(tl,2);
hold(axB,'on'); box(axB,'off');

errorbar(GECC_2, gap, gap_err, gap_err, GECC_2_err, GECC_2_err, 'o-', ...
    'Color', col_gecc2, 'MarkerFaceColor', col_gecc2, ...
    'MarkerEdgeColor', col_gecc2, 'LineWidth', lw_main, ...
    'MarkerSize', ms_main+0.5, 'CapSize', capSize);

xlabel(axB, 'GECC^{(2)}', 'Interpreter','tex', ...
    'FontName',fontName, 'FontSize',fsLabel);

ylabel(axB, '$|q_c^{\mathrm{sim}} - q_c^{(2)}|$', 'Interpreter','latex', ...
    'FontName',fontName, 'FontSize',fsLabel);

set(axB, 'FontName',fontName, 'FontSize',fsTick, 'LineWidth',0.75, ...
    'TickDir','out', 'TickLength',[0.013 0.013], 'Layer','top', ...
    'XColor',[0.10 0.10 0.10], 'YColor',[0.10 0.10 0.10]);
axB.YGrid = 'on'; axB.XGrid = 'off';
axB.GridColor = grid_col; axB.GridAlpha = 0.35;

text(axB, -0.16, 1.06, 'B', 'Units','normalized', ...
    'FontName',fontName, 'FontSize',fsPanel, 'FontWeight','bold');

%% ============================================================
% Legend: independent axis, pulled back closer to the panels
% ============================================================

lgdAx = axes(fig, 'Position',[0 0.885 1 0.09], 'Visible','off');
hold(lgdAx,'on');

h_sim  = plot(lgdAx, nan, nan, 'o-', 'Color',col_sim, ...
    'MarkerFaceColor',col_sim, 'MarkerEdgeColor',col_sim, ...
    'LineWidth',lw_main, 'MarkerSize',ms_main);
h_tree = plot(lgdAx, nan, nan, '--', 'Color',col_tree, 'LineWidth',lw_ref);
h_1    = plot(lgdAx, nan, nan, '--', 'Color',col_1, 'LineWidth',lw_ref);
h_2    = plot(lgdAx, nan, nan, 'd-', 'Color',col_2, ...
    'MarkerFaceColor',[0.98 0.86 0.78], 'MarkerEdgeColor',col_2, ...
    'LineWidth',lw_main, 'MarkerSize',ms_main);
h_gecc1 = plot(lgdAx, nan, nan, 's-', 'Color',col_gecc1, ...
    'MarkerFaceColor',[0.86 0.94 0.98], 'MarkerEdgeColor',col_gecc1, ...
    'LineWidth',lw_gecc, 'MarkerSize',ms_gecc);
h_gecc2 = plot(lgdAx, nan, nan, 'o-', 'Color',col_gecc2, ...
    'MarkerFaceColor',col_gecc2, 'MarkerEdgeColor',col_gecc2, ...
    'LineWidth',lw_gecc, 'MarkerSize',ms_gecc);

lgd = legend(lgdAx, [h_sim, h_tree, h_1, h_2, h_gecc1, h_gecc2], ...
    {'Simulation', 'Tree-like', 'First order', 'Second order', ...
     'GECC^{(1)}', 'GECC^{(2)}'}, ...
    'Orientation','horizontal', ...
    'Box','off', 'FontSize',fsLegend, 'NumColumns',6, ...
    'Location','north');
lgd.ItemTokenSize = [12 7];

%% ============================================================
% Export
% ============================================================

set(fig, 'Renderer','painters');

exportgraphics(fig, 'fig_threshold_gecc_PNAS_final.pdf', ...
    'ContentType','vector');

exportgraphics(fig, 'fig_threshold_gecc_PNAS_final.png', ...
    'Resolution',600);

disp('Exported: fig_threshold_gecc_PNAS_final.pdf and .png');
