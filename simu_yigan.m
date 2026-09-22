clear; clc;

%% ============================================================
% Site Percolation（独立重采样）
% 观测量：
% 0) largest cluster density:  s1 = S1 / N
% 1) susceptibility: chi = (sum_{s!=smax} s^2 n_s)/(sum_{s!=smax} s n_s)
% 2) second-largest cluster density: s2 = S2 / N
%
% 特点：
% - 先检测原始网络连通性
% - 只保留最大连通分量 LCC 后再做渗流
% - 稀疏邻接 + 每个p过滤边
% - graph/conncomp 求连通分量
% - parfor 并行 trial
% - bootstrap估计 susceptibility peak 位置的不确定性
%% ============================================================

%% ---------- 参数 ----------
fname = 'us_roads_DC.txt';        % 边列表文件（两列）
p_list = 0:0.001:1;        % 扫描范围：根据具体网络修改，需覆盖转变区域
nTrials = 5000;                % 每个p的独立重复次数
useParallel = true;            % 是否并行
rngSeed = 2023;                % 随机种子基准

% Bootstrap settings
nBoot = 2000;                  % bootstrap重复次数，用于估计pc_chi不确定性
bootstrapSeed = 777;           % bootstrap随机种子

% 是否只保留最大连通分量
keepLargestComponentOnly = true;

%% ---------- 读边（兼容空白/逗号） ----------
A = readmatrix(fname);
if isempty(A) || size(A,2) < 2 || all(isnan(A(:)))
    fid = fopen(fname,'r');
    assert(fid>0, '打不开文件: %s', fname);
    C = textscan(fid, '%f%f%*[^\n]', 'CommentStyle','#');
    fclose(fid);
    A = [C{1}, C{2}];
end

A = A(:,1:2);
A = A(all(isfinite(A),2), :);
assert(~isempty(A), '边数据为空');

% 任意节点ID -> 1..N
[originalNodeIDs,~,idx] = unique(A(:));
Eraw = reshape(idx, size(A));

% 去自环 + 无向去重
u = Eraw(:,1);
v = Eraw(:,2);
numSelfLoops0 = sum(u == v);

mask = (u ~= v);
u = u(mask);
v = v(mask);

a = min(u,v);
b = max(u,v);
E = unique([a b], 'rows');

N = max(E(:));
M = size(E,1);

fprintf('读入网络完成: N=%d, M=%d\n', N, M);
fprintf('去除自环数量 = %d\n', numSelfLoops0);

% 稀疏无向邻接 -> 上三角边列表
S = sparse([E(:,1);E(:,2)], [E(:,2);E(:,1)], true, N, N);
[iAll, jAll] = find(triu(S,1));

%% ---------- 初始网络连通性检测 ----------
G0 = graph(iAll, jAll, [], N);

bins0 = conncomp(G0);                 % 每个节点所属连通分量编号
compSizes0_raw = accumarray(bins0(:), 1);
compSizes0 = sort(compSizes0_raw, 'descend');

numComp0 = numel(compSizes0);
largestComp0 = compSizes0(1);
largestRatio0 = largestComp0 / N;

deg0 = degree(G0);
avgDeg0 = mean(deg0);
maxDeg0 = max(deg0);
minDeg0 = min(deg0);
numIsolated0 = sum(deg0 == 0);

fprintf('\n========== 初始网络连通性检测 ==========\n');
fprintf('节点数 N_original = %d\n', N);
fprintf('边数 M_original = %d\n', M);
fprintf('平均度 <k> = %.6f\n', avgDeg0);
fprintf('最大度 k_max = %d\n', maxDeg0);
fprintf('最小度 k_min = %d\n', minDeg0);
fprintf('孤立节点数 = %d\n', numIsolated0);
fprintf('孤立节点占比 = %.6f\n', numIsolated0 / N);

fprintf('\n连通分量数量 = %d\n', numComp0);
fprintf('最大连通分量大小 = %d\n', largestComp0);
fprintf('最大连通分量占比 = %.6f\n', largestRatio0);

if numComp0 >= 2
    fprintf('第二大连通分量大小 = %d\n', compSizes0(2));
    fprintf('第二大连通分量占比 = %.6f\n', compSizes0(2) / N);
else
    fprintf('第二大连通分量大小 = 0\n');
    fprintf('第二大连通分量占比 = 0.000000\n');
end

if numComp0 == 1
    fprintf('\n结论：初始网络是连通图。\n');
else
    fprintf('\n结论：初始网络不是连通图，被分成了 %d 个连通分量。\n', numComp0);
end

topK = min(20, numComp0);
fprintf('\n前 %d 大连通分量大小:\n', topK);
disp(compSizes0(1:topK)');

fprintf('========================================\n\n');

%% ---------- 保存原始网络信息 ----------
N_original = N;
M_original = M;
numComp_original = numComp0;
largestComp_original = largestComp0;
largestRatio_original = largestRatio0;
compSizes_original = compSizes0;
avgDeg_original = avgDeg0;
maxDeg_original = maxDeg0;
minDeg_original = minDeg0;
numIsolated_original = numIsolated0;

%% ---------- 只保留最大连通分量 ----------
if keepLargestComponentOnly && numComp0 > 1

    fprintf('\n开始只保留最大连通分量...\n');

    % 找最大连通分量编号
    [~, largestCompID] = max(compSizes0_raw);

    % 最大连通分量中的旧节点编号
    keepNodes = find(bins0 == largestCompID);

    % 从原图中截取最大连通分量
    G_lcc = subgraph(G0, keepNodes);

    % 重新提取边。subgraph 后节点编号会重排为 1..numnodes(G_lcc)
    EndNodes_lcc = G_lcc.Edges.EndNodes;

    if isempty(EndNodes_lcc)
        error('最大连通分量没有边，无法进行渗流分析。');
    end

    iAll = EndNodes_lcc(:,1);
    jAll = EndNodes_lcc(:,2);

    N = numnodes(G_lcc);
    M = numedges(G_lcc);

    % 保险：确保 iAll < jAll
    a_lcc = min(iAll, jAll);
    b_lcc = max(iAll, jAll);
    E_lcc = unique([a_lcc, b_lcc], 'rows');

    iAll = E_lcc(:,1);
    jAll = E_lcc(:,2);
    M = size(E_lcc, 1);

    % 检查裁剪后是否连通
    G_check = graph(iAll, jAll, [], N);
    bins_check = conncomp(G_check);
    compSizes_check = sort(accumarray(bins_check(:), 1), 'descend');

    fprintf('\n========== 已保留最大连通分量 ==========\n');
    fprintf('原始节点数 N_original = %d\n', N_original);
    fprintf('原始边数 M_original = %d\n', M_original);
    fprintf('新节点数 N = %d\n', N);
    fprintf('新边数 M = %d\n', M);
    fprintf('删除节点数 = %d\n', N_original - N);
    fprintf('删除边数 = %d\n', M_original - M);
    fprintf('保留节点比例 = %.6f\n', N / N_original);
    fprintf('保留边比例 = %.6f\n', M / M_original);
    fprintf('裁剪后连通分量数量 = %d\n', numel(compSizes_check));
    fprintf('裁剪后最大连通分量大小 = %d\n', compSizes_check(1));

    if numel(compSizes_check) == 1
        fprintf('结论：裁剪后网络是连通图。\n');
    else
        warning('裁剪后网络仍然不是连通图，请检查数据。');
    end

    fprintf('========================================\n\n');

else

    fprintf('\n不裁剪网络：原始网络已经连通，或 keepLargestComponentOnly=false。\n');

end

% 后续真正用于渗流的网络规模
N_used = N;
M_used = M;

fprintf('\n========== 后续渗流使用的网络 ==========\n');
fprintf('N_used = %d\n', N_used);
fprintf('M_used = %d\n', M_used);
fprintf('========================================\n\n');

clear A Eraw u v a b mask S E G0 bins0 compSizes0_raw deg0;
clear G_lcc EndNodes_lcc a_lcc b_lcc E_lcc G_check bins_check compSizes_check;

%% ---------- 并行池：固定使用6核 ----------
if useParallel
    poolobj = gcp('nocreate');

    if isempty(poolobj)
        parpool('local', 7);
    elseif poolobj.NumWorkers ~= 7
        delete(poolobj);
        parpool('local', 7);
    end
end

poolobj = gcp('nocreate');
if ~isempty(poolobj)
    fprintf('当前并行 worker 数 = %d\n', poolobj.NumWorkers);
end

%% ---------- 主循环 ----------
P = numel(p_list);
S1_trials  = zeros(nTrials, P, 'double');   % 每次trial的s1曲线（S1/N）
CHI_trials = zeros(nTrials, P, 'double');   % 每次trial的chi曲线
S2_trials  = zeros(nTrials, P, 'double');   % 每次trial的s2曲线

fprintf('开始模拟: nTrials=%d, #p=%d\n', nTrials, P);
tStart = tic;

parfor t = 1:nTrials
    rng(rngSeed + t, 'twister');

    s1_row  = zeros(1, P);
    chi_row = zeros(1, P);
    s2_row  = zeros(1, P);

    for ip = 1:P
        p = p_list(ip);

        % 节点独立占据
        active = rand(N,1) < p;
        nAct = nnz(active);

        if nAct <= 1
            s1_row(ip)  = 0;
            chi_row(ip) = 0;
            s2_row(ip)  = 0;
            continue;
        end

        % 过滤边：两端都active
        keep = active(iAll) & active(jAll);
        ii = iAll(keep);
        jj = jAll(keep);

        % 构建子图（N个节点，只有active之间边）
        G = graph(ii, jj, [], N);

        % 连通分量标签
        bins = conncomp(G);  % 1..K

        % 仅统计active节点所属分量的大小
        ba = bins(active);
        compSizes = accumarray(ba(:), 1, [], @sum);

        if isempty(compSizes)
            s1_row(ip)  = 0;
            chi_row(ip) = 0;
            s2_row(ip)  = 0;
            continue;
        end

        % 降序排列分量大小
        cs = sort(compSizes, 'descend');

        % ---- 指标0: largest cluster density ----
        S1 = cs(1);
        s1_row(ip) = S1 / N;

        % ---- 指标1: second-largest cluster density ----
        if numel(cs) >= 2
            S2 = cs(2);
        else
            S2 = 0;
        end
        s2_row(ip) = S2 / N;

        % ---- 指标2: susceptibility（去掉最大簇）----
        if numel(cs) <= 1
            chi_row(ip) = 0;
        else
            den = sum(cs(2:end));
            if den == 0
                chi_row(ip) = 0;
            else
                chi_row(ip) = sum(cs(2:end).^2) / den;
            end
        end
    end

    S1_trials(t,:)  = s1_row;
    CHI_trials(t,:) = chi_row;
    S2_trials(t,:)  = s2_row;
end

elapsed = toc(tStart);
fprintf('模拟完成，用时 %.2f s\n', elapsed);

%% ---------- 统计 ----------
S1_mean = mean(S1_trials, 1);
S1_std  = std(S1_trials, 0, 1);
S1_sem  = S1_std / sqrt(nTrials);

CHI_mean = mean(CHI_trials, 1);
CHI_std  = std(CHI_trials, 0, 1);
CHI_sem  = CHI_std / sqrt(nTrials);

S2_mean = mean(S2_trials, 1);
S2_std  = std(S2_trials, 0, 1);
S2_sem  = S2_std / sqrt(nTrials);

%% ---------- 峰位估计 ----------
[~, idx_s1 ] = max(S1_mean);
[~, idx_chi] = max(CHI_mean);
[~, idx_s2 ] = max(S2_mean);

pc_s1  = p_list(idx_s1);
pc_chi = p_list(idx_chi);
pc_s2  = p_list(idx_s2);

fprintf('pc from S1  peak = %.4f\n', pc_s1);
fprintf('pc from chi peak = %.4f\n', pc_chi);
fprintf('pc from S2  peak = %.4f\n', pc_s2);
fprintf('|pc_chi - pc_s2| = %.4f\n', abs(pc_chi - pc_s2));

% 检查峰是否落在扫描区间边界
if idx_chi == 1 || idx_chi == numel(p_list)
    warning('chi峰位在扫描区间边界，可能没有覆盖完整临界区！');
end

if idx_s2 == 1 || idx_s2 == numel(p_list)
    warning('S2峰位在扫描区间边界，可能没有覆盖完整临界区！');
end

%% ---------- Bootstrap uncertainty for pc_chi ----------
% Bootstrap over independent realizations.
% 每次bootstrap对nTrials条chi曲线有放回抽样，
% 重新计算平均chi曲线，并记录其峰值位置。

rng(bootstrapSeed, 'twister');

pc_chi_boot = zeros(nBoot, 1);
idx_chi_boot = zeros(nBoot, 1);

for b = 1:nBoot
    bootIdx = randi(nTrials, nTrials, 1);
    CHI_boot_mean = mean(CHI_trials(bootIdx, :), 1);

    [~, idx_b] = max(CHI_boot_mean);
    idx_chi_boot(b) = idx_b;
    pc_chi_boot(b) = p_list(idx_b);
end

% Bootstrap Monte Carlo uncertainty of peak location
pc_chi_boot_mean = mean(pc_chi_boot);
pc_chi_boot_std  = std(pc_chi_boot, 0);
pc_chi_boot_ci95 = prctile(pc_chi_boot, [2.5, 97.5]);

% Grid-resolution uncertainty
delta_p = p_list(2) - p_list(1);
pc_grid_uncertainty = delta_p / 2;

% 若需要单个one-sigma uncertainty:
% 将网格误差视为[-Delta p/2, Delta p/2]上的均匀舍入误差，
% 其标准差为Delta p/sqrt(12)。
pc_grid_std = delta_p / sqrt(12);
pc_chi_total_std = sqrt(pc_chi_boot_std^2 + pc_grid_std^2);

fprintf('\nBootstrap uncertainty for pc_chi:\n');
fprintf('  nBoot = %d\n', nBoot);
fprintf('  pc_chi original       = %.6f\n', pc_chi);
fprintf('  pc_chi bootstrap mean = %.6f\n', pc_chi_boot_mean);
fprintf('  bootstrap std         = %.6g\n', pc_chi_boot_std);
fprintf('  bootstrap 95%% CI      = [%.6f, %.6f]\n', pc_chi_boot_ci95(1), pc_chi_boot_ci95(2));
fprintf('  grid half-spacing     = %.6g\n', pc_grid_uncertainty);
fprintf('  grid std              = %.6g\n', pc_grid_std);
fprintf('  total one-sigma std   = %.6g\n', pc_chi_total_std);

%% ---------- 作图1：S1/N ----------
figure('Color','w');
errorbar(p_list, S1_mean, S1_sem, '-^', 'LineWidth', 1.2, 'MarkerSize', 4);
hold on;
xline(pc_s1, '--m', sprintf('peak S_1/N at p=%.3f', pc_s1), ...
    'LabelVerticalAlignment','bottom');
xlabel('Occupation probability p');
ylabel('S_1 / N');
title('Largest Cluster Density');
grid on;
yl = ylim;
ylim([0, yl(2)]);

%% ---------- 作图2：chi ----------
figure('Color','w');
errorbar(p_list, CHI_mean, CHI_sem, '-o', 'LineWidth', 1.2, 'MarkerSize', 4);
hold on;
xline(pc_chi, '--r', sprintf('peak \\chi at p=%.3f', pc_chi), ...
    'LabelVerticalAlignment','bottom');
xlabel('Occupation probability p');
ylabel('\chi (excluding largest cluster)');
title('Site Percolation Susceptibility');
grid on;
yl = ylim;
ylim([0, yl(2)]);

%% ---------- 作图3：S2/N ----------
figure('Color','w');
errorbar(p_list, S2_mean, S2_sem, '-s', 'LineWidth', 1.2, 'MarkerSize', 4);
hold on;
xline(pc_s2, '--b', sprintf('peak S_2/N at p=%.3f', pc_s2), ...
    'LabelVerticalAlignment','bottom');
xlabel('Occupation probability p');
ylabel('S_2 / N');
title('Second-largest Cluster Density');
grid on;
yl = ylim;
ylim([0, yl(2)]);

%% ---------- 作图4：三指标叠加 ----------
figure('Color','w');

yyaxis left
plot(p_list, CHI_mean, '-o', 'LineWidth', 1.2, 'MarkerSize', 4);
hold on;
ylabel('\chi');

yyaxis right
plot(p_list, S1_mean, '-^', 'LineWidth', 1.2, 'MarkerSize', 4);
hold on;
plot(p_list, S2_mean, '-s', 'LineWidth', 1.2, 'MarkerSize', 4);
ylabel('Cluster density (S_1/N, S_2/N)');

xline(pc_chi, '--r', sprintf('p_{\\chi}=%.3f', pc_chi), ...
    'LabelVerticalAlignment','bottom');
xline(pc_s1, '--m', sprintf('p_{S1}=%.3f', pc_s1), ...
    'LabelVerticalAlignment','middle');
xline(pc_s2, '--b', sprintf('p_{S2}=%.3f', pc_s2), ...
    'LabelVerticalAlignment','top');

xlabel('Occupation probability p');
title('Cross-check: \chi, S_1 and S_2');
grid on;
legend('\chi', 'S_1/N', 'S_2/N', 'Location', 'best');

%% ---------- 作图5：bootstrap pc_chi分布 ----------
figure('Color','w');
histogram(pc_chi_boot, 'BinMethod', 'integers');
hold on;
xline(pc_chi, '--r', sprintf('original p_c=%.4f', pc_chi), ...
    'LineWidth', 1.2, 'LabelVerticalAlignment','bottom');
xline(pc_chi_boot_ci95(1), '--k', sprintf('2.5%%=%.4f', pc_chi_boot_ci95(1)), ...
    'LineWidth', 1.0, 'LabelVerticalAlignment','middle');
xline(pc_chi_boot_ci95(2), '--k', sprintf('97.5%%=%.4f', pc_chi_boot_ci95(2)), ...
    'LineWidth', 1.0, 'LabelVerticalAlignment','top');
xlabel('Bootstrap peak location p_c^*');
ylabel('Count');
title('Bootstrap distribution of susceptibility peak location');
grid on;

%% ---------- 保存 ----------
save('percolation_chi_s1_s2_result.mat', ...
    'p_list', ...
    'S1_trials', 'S1_mean', 'S1_std', 'S1_sem', ...
    'CHI_trials', 'CHI_mean', 'CHI_std', 'CHI_sem', ...
    'S2_trials', 'S2_mean', 'S2_std', 'S2_sem', ...
    'pc_s1', 'pc_chi', 'pc_s2', ...
    'idx_s1', 'idx_chi', 'idx_s2', ...
    'nBoot', 'bootstrapSeed', ...
    'pc_chi_boot', 'idx_chi_boot', ...
    'pc_chi_boot_mean', 'pc_chi_boot_std', 'pc_chi_boot_ci95', ...
    'delta_p', 'pc_grid_uncertainty', 'pc_grid_std', 'pc_chi_total_std', ...
    'N_used', 'M_used', ...
    'N_original', 'M_original', ...
    'numComp_original', ...
    'largestComp_original', 'largestRatio_original', ...
    'compSizes_original', ...
    'avgDeg_original', 'maxDeg_original', 'minDeg_original', ...
    'numIsolated_original', ...
    'nTrials', 'elapsed', 'rngSeed', ...
    'keepLargestComponentOnly');

fprintf('结果已保存到 percolation_chi_s1_s2_result.mat\n');
