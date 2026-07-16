clear; clc; close all;

%% ============================================================
% Data
% ============================================================

networks_all = {'Facebook','GitHub','P2P','Email-Enron'};

qc_sim_all  = [0.482, 0.265, 0.126, 0.027];
qc_tree_all = [0.00733, 0.007598, 0.1099, 0.009248];
qc_1_all    = [0.02754, 0.009369, 0.1106, 0.011994];
qc_2_all    = [0.03962, 0.0103, 0.1167, 0.012997];

GECC_1_all = [0.977512, 0.6494, 0.007634, 0.724253];
GECC_2_all = [0.994306, 0.998588, 0.187673, 0.980638];

% Keep only P2P and Email-Enron
idx = [3 4];

networks = networks_all(idx);

qc_sim  = qc_sim_all(idx);
qc_tree = qc_tree_all(idx);
qc_1    = qc_1_all(idx);
qc_2    = qc_2_all(idx);

GECC_1 = GECC_1_all(idx);
GECC_2 = GECC_2_all(idx);

%% ============================================================
% Style: PNAS-like
% ============================================================

fontName = 'Arial';

fsTick   = 7.5;
fsLabel  = 8.8;
fsTitle  = 8.8;
fsLegend = 7.6;
fsPanel  = 12.0;

% Marker and axis settings
ms_main   = 5.2;
ms_gecc   = 5.8;
lw_marker = 0.95;
axlw      = 0.65;

% Muted, PNAS-like palette
col_sim  = [0.05 0.05 0.05];    % black
col_tree = [0.50 0.50 0.50];    % gray
col_1    = [0.16 0.43 0.68];    % muted blue
col_2    = [0.75 0.32 0.20];    % muted vermilion

col_g1   = [0.56 0.45 0.70];    % muted lavender
col_g2   = [0.38 0.16 0.50];    % muted purple

grid_col = [0.92 0.92 0.92];

%% ============================================================
% Helper positions: two horizontal panels
% ============================================================

left0 = 0.155;
rightMargin = 0.045;
gapx  = 0.085;
w     = (1 - left0 - rightMargin - gapx) / 2;

%% ============================================================
% Figure 1: threshold, normal linear axes
% ============================================================

fig1 = figure('Color','w');
fig1.Units = 'centimeters';
fig1.Position = [2 2 9.2 5.4];
set(fig1,'Toolbar','none');

bottom = 0.220;
h      = 0.600;

axT = gobjects(1,2);

% Normal y-axis ranges
ylim_threshold = [
    0.100 0.132;    % P2P
    0.000 0.030     % Email-Enron
];

yticks_threshold = {
    [0.10 0.11 0.12 0.13], ...
    [0.00 0.01 0.02 0.03]
};

yticklabels_threshold = {
    {'0.10','0.11','0.12','0.13'}, ...
    {'0','0.01','0.02','0.03'}
};

for i = 1:2

    left = left0 + (i-1)*(w + gapx);

    axT(i) = axes('Position',[left bottom w h]);
    hold(axT(i),'on');
    box(axT(i),'off');

    % Simulation: solid black circle
    p_sim = plot(axT(i),1,qc_sim(i),'o', ...
        'Color',col_sim, ...
        'MarkerFaceColor',col_sim, ...
        'MarkerEdgeColor',col_sim, ...
        'MarkerSize',ms_main, ...
        'LineWidth',lw_marker);

    % Tree-like: soft gray square
    p_tree = plot(axT(i),2,qc_tree(i),'s', ...
        'Color',col_tree, ...
        'MarkerFaceColor',[0.88 0.88 0.88], ...
        'MarkerEdgeColor',col_tree, ...
        'MarkerSize',ms_main, ...
        'LineWidth',lw_marker);

    % First order: muted blue triangle
    p_1 = plot(axT(i),3,qc_1(i),'^', ...
        'Color',col_1, ...
        'MarkerFaceColor',[0.82 0.90 0.96], ...
        'MarkerEdgeColor',col_1, ...
        'MarkerSize',ms_main + 0.2, ...
        'LineWidth',lw_marker);

    % Second order: muted vermilion diamond
    p_2 = plot(axT(i),4,qc_2(i),'d', ...
        'Color',col_2, ...
        'MarkerFaceColor',[0.96 0.84 0.78], ...
        'MarkerEdgeColor',col_2, ...
        'MarkerSize',ms_main + 0.2, ...
        'LineWidth',lw_marker);

    xlim(axT(i),[0.45 4.55]);
    ylim(axT(i),ylim_threshold(i,:));

    yticks(axT(i),yticks_threshold{i});
    yticklabels(axT(i),yticklabels_threshold{i});

    xticks(axT(i),1:4);
    xticklabels(axT(i),{'Sim','Tree','1st','2nd'});
    xtickangle(axT(i),28);

    title(axT(i),networks{i}, ...
        'FontName',fontName, ...
        'FontSize',fsTitle, ...
        'FontWeight','normal');

    set(axT(i), ...
        'FontName',fontName, ...
        'FontSize',fsTick, ...
        'LineWidth',axlw, ...
        'TickDir','out', ...
        'TickLength',[0.010 0.010], ...
        'Layer','top', ...
        'XColor',[0.10 0.10 0.10], ...
        'YColor',[0.10 0.10 0.10]);

    axT(i).YGrid = 'on';
    axT(i).XGrid = 'off';
    axT(i).GridColor = grid_col;
    axT(i).GridAlpha = 0.35;

    if i == 1
        text(axT(i), -0.40, 1.16, 'a', ...
            'Units','normalized', ...
            'FontName',fontName, ...
            'FontSize',fsPanel, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','left', ...
            'VerticalAlignment','top');
    end
end

%% Real y-label for panel a
ylabel(axT(1),'Percolation threshold', ...
    'FontName',fontName, ...
    'FontSize',fsLabel, ...
    'FontWeight','normal');

%% Legend for threshold figure
lgd1 = legend(axT(1),[p_sim p_tree p_1 p_2], ...
    {'Simulation','Tree-like','First order','Second order'}, ...
    'Orientation','horizontal', ...
    'Box','off', ...
    'FontSize',fsLegend);

lgd1.Units = 'normalized';
lgd1.Position = [0.130 0.895 0.800 0.070];
lgd1.ItemTokenSize = [9 6];

set(fig1,'Renderer','painters');

exportgraphics(fig1, 'fig_empirical_threshold_P2P_EE_PNAS.pdf', ...
    'ContentType','vector');

exportgraphics(fig1, 'fig_empirical_threshold_P2P_EE_PNAS.png', ...
    'Resolution',600);

disp('Exported: fig_empirical_threshold_P2P_EE_PNAS.pdf and .png');

%% ============================================================
% Figure 2: GECC, normal linear axes
% ============================================================

fig2 = figure('Color','w');
fig2.Units = 'centimeters';
fig2.Position = [2 2 9.2 5.0];
set(fig2,'Toolbar','none');

bottom = 0.220;
h      = 0.600;

axG = gobjects(1,2);

for i = 1:2

    left = left0 + (i-1)*(w + gapx);

    axG(i) = axes('Position',[left bottom w h]);
    hold(axG(i),'on');
    box(axG(i),'off');

    % GECC(1): soft lavender circle
    g1 = plot(axG(i),1,GECC_1(i),'o', ...
        'Color',col_g1, ...
        'MarkerFaceColor',[0.92 0.88 0.96], ...
        'MarkerEdgeColor',col_g1, ...
        'MarkerSize',ms_gecc, ...
        'LineWidth',lw_marker);

    % GECC(2): solid purple star
    g2 = plot(axG(i),2,GECC_2(i),'p', ...
        'Color',col_g2, ...
        'MarkerFaceColor',col_g2, ...
        'MarkerEdgeColor',col_g2, ...
        'MarkerSize',ms_gecc + 1.2, ...
        'LineWidth',lw_marker);

    xlim(axG(i),[0.55 2.45]);
    ylim(axG(i),[0 1.05]);

    yticks(axG(i),[0 0.25 0.50 0.75 1.00]);
    yticklabels(axG(i),{'0','0.25','0.5','0.75','1'});

    xticks(axG(i),1:2);
    xticklabels(axG(i),{'GECC^{(1)}','GECC^{(2)}'});
    xtickangle(axG(i),18);

    title(axG(i),networks{i}, ...
        'FontName',fontName, ...
        'FontSize',fsTitle, ...
        'FontWeight','normal');

    set(axG(i), ...
        'FontName',fontName, ...
        'FontSize',fsTick, ...
        'LineWidth',axlw, ...
        'TickDir','out', ...
        'TickLength',[0.010 0.010], ...
        'Layer','top', ...
        'XColor',[0.10 0.10 0.10], ...
        'YColor',[0.10 0.10 0.10]);

    axG(i).YGrid = 'on';
    axG(i).XGrid = 'off';
    axG(i).GridColor = grid_col;
    axG(i).GridAlpha = 0.35;

    if i == 1
        text(axG(i), -0.40, 1.16, 'b', ...
            'Units','normalized', ...
            'FontName',fontName, ...
            'FontSize',fsPanel, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','left', ...
            'VerticalAlignment','top');
    end
end

%% Real y-label for panel b
ylabel(axG(1),'GECC', ...
    'FontName',fontName, ...
    'FontSize',fsLabel, ...
    'FontWeight','normal');

%% Legend for GECC figure
lgd2 = legend(axG(1),[g1 g2], ...
    {'GECC^{(1)}','GECC^{(2)}'}, ...
    'Orientation','horizontal', ...
    'Box','off', ...
    'FontSize',fsLegend);

lgd2.Units = 'normalized';
lgd2.Position = [0.330 0.895 0.380 0.070];
lgd2.ItemTokenSize = [9 6];

set(fig2,'Renderer','painters');

exportgraphics(fig2, 'fig_empirical_GECC_P2P_EE_PNAS.pdf', ...
    'ContentType','vector');

exportgraphics(fig2, 'fig_empirical_GECC_P2P_EE_PNAS.png', ...
    'Resolution',600);

disp('Exported: fig_empirical_GECC_P2P_EE_PNAS.pdf and .png');
