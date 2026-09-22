clear; clc; close all;

%% 1. 数据
% 列依次为：
% 模拟阈值, 树阈值, 一阶阈值, 二阶阈值, S1封闭系数, S2封闭系数

names = {
    'County adjacency-census_counties_2025'
    'Traffic-TNTP Anaheim'
    'Traffic-TNTP Barcelona'
    'Traffic-TNTP Chicago'
    'Traffic-TNTP Chicago Regional'
    'Urban road-Ahmedabad'
    'Urban road-Barcelona'
    'Urban road-Bologna'
    'Urban road-Cairo'
    'Urban road-London'
    'Urban road-New York'
    'Urban road-Paris'
    'Urban road-Richmond'
    'Urban road-Savannah'
    'Urban road-Seoul'
    'Urban road-Venice'
    'Urban road-Vienna'
    'P2p-Gnutella25'
    'P2p-Gnutella24'
    'Road-Washington DC'
    'Road-Minnesota'
    'Road-Pennsylvania'
    'Road-Texas'
    'Road-California'
    'Structural mesh-pkustk13'
    'Structural mesh-pwtk'
    'Structural mesh-shipsec1'
    'Structural mesh-shipsec5'
    'Power grid-US power'
    'Synthetic power grid-Base Eastern'
    'Synthetic power grid-Synthetic USA'
};

data = [
    0.503, 0.191994, 0.321679, 0.271437, 0.820835, 0.931938
    0.668, 0.432875, 0.486103, 0.594166, 0.000000, 0.106732
    0.613, 0.347317, 0.380501, 0.427607, 0.027553, 0.569255
    0.572, 0.292918, 0.323133, 0.361002, 0.046178, 0.517352
    0.652, 0.394643, 0.418723, 0.521990, 0.007291, 0.254908
    0.711, 0.459969, 0.482619, 0.680700, 0.000956, 0.082878
    0.628, 0.392423, 0.405031, 0.498145, 0.006680, 0.342848
    0.700, 0.459414, 0.474456, 0.646292, 0.000000, 0.120354
    0.715, 0.464577, 0.484398, 0.687118, 0.002813, 0.083010
    0.690, 0.440601, 0.451060, 0.603122, 0.000000, 0.164581
    0.630, 0.383257, 0.397357, 0.491660, 0.005108, 0.435826
    0.685, 0.428904, 0.456385, 0.603852, 0.008615, 0.220653
    0.672, 0.417554, 0.444923, 0.588105, 0.013430, 0.207067
    0.670, 0.399964, 0.400853, 0.522112, 0.000000, 0.354888
    0.691, 0.444462, 0.462995, 0.6351244,0.000000, 0.117542
    0.824, 0.505728, 0.529817, 0.729325, 0.002890, 0.082814
    0.672, 0.438024, 0.444125, 0.577536, 0.000000, 0.182949
    0.126, 0.109900, 0.110600, 0.116700, 0.007634, 0.187673
    0.120, 0.091570, 0.092341, 0.094332, 0.007621, 0.136598
    0.798, 0.408433, 0.431974, 0.533119, 0.002415, 0.268227
    0.804, 0.599021, 0.621815, 0.858388, 0.001298, 0.015613
    0.753, 0.444140, 0.477417, 0.614224, 0.007417, 0.158984
    0.787, 0.453711, 0.488292, 0.625253, 0.007868, 0.149587
    0.764, 0.450000, 0.485400, 0.617100, 0.001900, 0.254900
    0.055, 0.012098, 0.028077, 0.022954, 0.915679, 0.996265
    0.088, 0.019431, 0.046248, 0.034475, 0.863614, 0.977138
    0.105, 0.028872, 0.053272, 0.044225, 0.914733, 0.990419
    0.101, 0.028884, 0.051403, 0.043700, 0.845248, 0.992114
    0.758, 0.338225, 0.420263, 0.450504, 0.047839, 0.120627
    0.648, 0.427746, 0.451324, 0.574760, 0.004701, 0.015492
    0.746, 0.507843, 0.546927, 0.694403, 0.011823, 0.024040
];

qSim  = data(:, 1);
qTree = data(:, 2);
q1    = data(:, 3);
q2    = data(:, 4);
GECC1 = data(:, 5);
GECC2 = data(:, 6);

%% 2. 计算纵轴：二阶阈值相对误差
relativeError2 = abs(q2 - qSim) ./ qSim;

%% 3. 网络类别
% 类别编号：
% 1 = County adjacency
% 2 = Traffic
% 3 = Urban road
% 4 = P2P
% 5 = Road
% 6 = Structural mesh
% 7 = Power grid
% 8 = Synthetic power grid

group = [
    1   % County adjacency
    2   % Traffic-TNTP Anaheim
    2   % Traffic-TNTP Barcelona
    2   % Traffic-TNTP Chicago
    2   % Traffic-TNTP Chicago Regional
    3   % Urban road-Ahmedabad
    3   % Urban road-Barcelona
    3   % Urban road-Bologna
    3   % Urban road-Cairo
    3   % Urban road-London
    3   % Urban road-New York
    3   % Urban road-Paris
    3   % Urban road-Richmond
    3   % Urban road-Savannah
    3   % Urban road-Seoul
    3   % Urban road-Venice
    3   % Urban road-Vienna
    4   % P2P-Gnutella25
    4   % P2P-Gnutella24
    5   % Road-Washington DC
    5   % Road-Minnesota
    5   % Road-Pennsylvania
    5   % Road-Texas
    5   % Road-California
    6   % Structural mesh-pkustk13
    6   % Structural mesh-pwtk
    6   % Structural mesh-shipsec1
    6   % Structural mesh-shipsec5
    7   % Power grid-US power
    8   % Synthetic power grid-Base Eastern
    8   % Synthetic power grid-Synthetic USA
];

groupNames = {
    'County adjacency'
    'Traffic'
    'Urban road'
    'P2P'
    'Road'
    'Structural mesh'
    'Power grid'
    'Synthetic power grid'
};

% 同类网络使用相同形状
markers = {
    'p'   % County adjacency：五角星
    '^'   % Traffic：上三角
    'o'   % Urban road：圆形
    's'   % P2P：方形
    'd'   % Road：菱形
    'v'   % Structural mesh：倒三角
    'h'   % Power grid：六边形
    '>'   % Synthetic power grid：右三角
};

%% 4. 每个网络使用不同颜色
% turbo 色图比 lines 在 30 个点以上更容易区分
if exist('turbo', 'file')
    colors = turbo(numel(names));
else
    colors = hsv(numel(names));
end

% 为了避免颜色顺序太接近，对颜色顺序做一次打散
perm = [1 8 15 22 29 4 11 18 25 31 6 13 20 27 2 9 16 23 30 5 12 19 26 3 10 17 24 7 14 21 28];
colors = colors(perm, :);

%% 5. 绘图
fig = figure( ...
    'Color', 'w', ...
    'Units', 'pixels', ...
    'Position', [100, 100, 1200, 720]);

ax = axes('Parent', fig);
hold(ax, 'on');

set(ax, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 15, ...
    'LineWidth', 1.2, ...
    'Box', 'on', ...
    'TickDir', 'out', ...
    'XMinorTick', 'on', ...
    'YMinorTick', 'on', ...
    'XGrid', 'on', ...
    'YGrid', 'on', ...
    'XMinorGrid', 'off', ...
    'YMinorGrid', 'off', ...
    'GridLineStyle', '-', ...
    'GridAlpha', 0.22);

h = gobjects(numel(names), 1);

% 点大小和边框粗细
markerSize = 7.5;
markerLineWidth = 0.8;

for i = 1:numel(names)
    h(i) = plot(ax, GECC2(i), relativeError2(i), ...
        'LineStyle', 'none', ...
        'Marker', markers{group(i)}, ...
        'MarkerSize', markerSize, ...
        'MarkerFaceColor', colors(i, :), ...
        'MarkerEdgeColor', 'k', ...
        'LineWidth', markerLineWidth, ...
        'DisplayName', names{i});
end

%% 6. 坐标轴设置
xlim(ax, [-0.04, 1.05]);

% 纵轴线性
ylim(ax, [0, 0.65]);

xticks(ax, 0:0.2:1);
yticks(ax, 0:0.1:0.6);

% GECC 使用正体，不使用斜体
xlabel(ax, '$$\mathrm{GECC}^{(2)}$$', ...
    'Interpreter', 'latex', ...
    'FontSize', 22);

ylabel(ax, ...
    '$$\left|q_c^{(2)}-q_c^{\mathrm{sim}}\right|/q_c^{\mathrm{sim}}$$', ...
    'Interpreter', 'latex', ...
    'FontSize', 22);

% 保持主图接近方形，类似参考图
pbaspect(ax, [1, 1, 1]);

%% 7. 图例：每个网络一个条目
lgd = legend(ax, h, names, ...
    'Location', 'eastoutside', ...
    'Interpreter', 'none', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 9, ...
    'Box', 'off');

title(lgd, { ...
    'Color: individual network'
    'Marker: network class'
}, ...
    'FontSize', 10, ...
    'FontWeight', 'normal');

hold(ax, 'off');
drawnow;

%% 8. 输出计算结果，便于核查
results = table(names, qSim, qTree, q1, q2, GECC1, GECC2, relativeError2, group, ...
    'VariableNames', { ...
    'Network', 'q_sim', 'q_tree', 'q_first', 'q_second', ...
    'GECC1', 'GECC2', 'RelativeErrorSecond', 'GroupID'});

disp(results);

%% 9. 保存文件
savefig(fig, 'GECC2_second_order_relative_error_linear.fig');

if exist('exportgraphics', 'file')
    exportgraphics(fig, 'GECC2_second_order_relative_error_linear.png', ...
        'Resolution', 600);
    exportgraphics(fig, 'GECC2_second_order_relative_error_linear.pdf', ...
        'ContentType', 'vector');
else
    set(fig, 'PaperPositionMode', 'auto');
    print(fig, 'GECC2_second_order_relative_error_linear.png', '-dpng', '-r600');
    print(fig, 'GECC2_second_order_relative_error_linear.pdf', '-dpdf', '-painters');
end

writetable(results, 'GECC2_second_order_relative_error_linear_data.csv');
