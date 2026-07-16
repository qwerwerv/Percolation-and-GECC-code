clear; clc;

%% ============================================================
% Site Percolation（独立重采样）
%
% 只计算 susceptibility:
%
%   chi = (sum_{s ~= smax} s^2 n_s) / (sum_{s ~= smax} s n_s)
%
% 统计：
%   1) 每个 q 下的均值 chi_mean
%   2) 标准差 chi_std
%   3) 标准误 chi_sem
%   4) 95% CI: chi_mean ± 1.96 * chi_sem
%   5) 模拟阈值 pc_chi = argmax_q chi_mean(q)
%   6) bootstrap 估计 pc_chi 的 Monte Carlo 不确定性
%   7) 合并网格分辨率误差后的单标准差不确定性 delta_q_c
%
% 特点：
% - 稀疏邻接 + 每个 q 过滤边
% - graph/conncomp 求连通分量
% - parfor 并行 trial
%% ============================================================

%% ---------- 参数 ----------

fname = 'network_after_convert_1.txt';          % 边列表文件，两列

q_list = 0.3:0.0001:0.6;          % 扫描范围
dq = q_list(2) - q_list(1);      % 网格间距，理论上为 1e-3

nTrials = 10000;                 % 独立重采样次数 R
nBoot = 1000;                    % bootstrap 次数

useParallel = true;              % 是否并行
rngSeed = 2023;                  % trial 随机种子基准
bootSeed = 20260430;             % bootstrap 随机种子

outFile = 'network_after_convert_1_simu.mat';

%% ---------- 读边，兼容空白/逗号 ----------

A = readmatrix(fname);

if isempty(A) || size(A,2) < 2 || all(isnan(A(:)))
    fid = fopen(fname,'r');
    assert(fid > 0, '打不开文件: %s', fname);
    C = textscan(fid, '%f%f%*[^\n]', 'CommentStyle','#');
    fclose(fid);
    A = [C{1}, C{2}];
end

A = A(:,1:2);
A = A(all(isfinite(A),2), :);

assert(~isempty(A), '边数据为空');

% 任意节点 ID -> 1..N
[~,~,idx] = unique(A(:));
Eraw = reshape(idx, size(A));

% 去自环 + 无向去重
u = Eraw(:,1);
v = Eraw(:,2);

mask = (u ~= v);
u = u(mask);
v = v(mask);

a = min(u,v);
b = max(u,v);

E = unique([a b], 'rows');

N = max(E(:));
M = size(E,1);

fprintf('\n====================================================\n');
fprintf('Site percolation susceptibility only\n');
fprintf('输入网络: %s\n', fname);
fprintf('N = %d, M = %d\n', N, M);
fprintf('q range = [%.4f, %.4f], dq = %.6f, #q = %d\n', ...
    q_list(1), q_list(end), dq, numel(q_list));
fprintf('R = nTrials = %d\n', nTrials);
fprintf('nBoot = %d\n', nBoot);
fprintf('输出文件: %s\n', outFile);
fprintf('====================================================\n\n');

% 稀疏无向邻接 -> 上三角边列表
S = sparse([E(:,1); E(:,2)], [E(:,2); E(:,1)], true, N, N);
[iAll, jAll] = find(triu(S,1));

clear A Eraw u v a b mask S E;

%% ---------- 并行池 ----------

if useParallel
    if isempty(gcp('nocreate'))
        parpool('local');
    end
end

%% ---------- 主循环：只计算 chi ----------

Q = numel(q_list);

CHI_trials = zeros(nTrials, Q, 'double');

fprintf('开始模拟: nTrials = %d, #q = %d\n', nTrials, Q);

tStart = tic;

parfor t = 1:nTrials

    rng(rngSeed + t, 'twister');

    chi_row = zeros(1, Q);

    for iq = 1:Q

        q = q_list(iq);

        % 节点独立占据
        active = rand(N,1) < q;
        nAct = nnz(active);

        if nAct <= 1
            chi_row(iq) = 0;
            continue;
        end

        % 过滤边：两端都 active
        keep = active(iAll) & active(jAll);
        ii = iAll(keep);
        jj = jAll(keep);

        % 构建子图，保留 N 个节点，其中 inactive 节点为孤立点
        G = graph(ii, jj, [], N);

        % 连通分量标签
        bins = conncomp(G);

        % 仅统计 active 节点所属分量大小
        ba = bins(active);
        compSizes = accumarray(ba(:), 1, [], @sum);

        if isempty(compSizes)
            chi_row(iq) = 0;
            continue;
        end

        % 降序排列分量大小
        cs = sort(compSizes, 'descend');

        % susceptibility：去掉最大簇
        if numel(cs) <= 1
            chi_row(iq) = 0;
        else
            den = sum(cs(2:end));

            if den == 0
                chi_row(iq) = 0;
            else
                chi_row(iq) = sum(cs(2:end).^2) / den;
            end
        end
    end

    CHI_trials(t,:) = chi_row;
end

elapsed = toc(tStart);

fprintf('模拟完成，用时 %.2f s\n', elapsed);

%% ---------- chi 统计 ----------

% mean susceptibility:
%   chi_hat(q) = 1/R sum_r chi_r(q)

CHI_mean = mean(CHI_trials, 1);

% sample standard deviation across independent realizations
CHI_std = std(CHI_trials, 0, 1);

% standard error:
%   SE_chi(q) = sqrt( 1/[R(R-1)] sum_r [chi_r(q)-chi_hat(q)]^2 )
% 等价于 std(CHI_trials,0,1) / sqrt(R)

CHI_sem = CHI_std / sqrt(nTrials);

% 95% confidence interval at fixed q
CHI_ciHalfWidth = 1.96 * CHI_sem;
CHI_ciLow = CHI_mean - CHI_ciHalfWidth;
CHI_ciHigh = CHI_mean + CHI_ciHalfWidth;

% susceptibility peak
[CHI_peak, idx_chi] = max(CHI_mean);
pc_chi = q_list(idx_chi);

fprintf('\n====================================================\n');
fprintf('Susceptibility statistics\n');
fprintf('====================================================\n');
fprintf('peak chi_mean = %.12f\n', CHI_peak);
fprintf('pc_chi = argmax_q chi_mean(q) = %.6f\n', pc_chi);
fprintf('SE_chi at peak = %.12f\n', CHI_sem(idx_chi));
fprintf('95%% CI of chi at peak = [%.12f, %.12f]\n', ...
    CHI_ciLow(idx_chi), CHI_ciHigh(idx_chi));
fprintf('====================================================\n');

%% ============================================================
%% Bootstrap peak-location uncertainty
%% ============================================================

fprintf('\n开始 bootstrap 估计 pc_chi 的 Monte Carlo 不确定性...\n');

rng(bootSeed, 'twister');

pc_boot = zeros(nBoot, 1);
idx_boot = zeros(nBoot, 1);

tBoot = tic;

for bID = 1:nBoot

    % 从 R 条独立 susceptibility 曲线中有放回抽样 R 条
    bootIdx = randi(nTrials, nTrials, 1);

    % 重新计算 bootstrap mean curve
    chi_boot_mean = mean(CHI_trials(bootIdx, :), 1);

    % 记录峰位置
    [~, idxMaxBoot] = max(chi_boot_mean);

    idx_boot(bID) = idxMaxBoot;
    pc_boot(bID) = q_list(idxMaxBoot);
end

elapsedBoot = toc(tBoot);

% Monte Carlo uncertainty: bootstrap peak locations 的标准差
delta_q_MC = std(pc_boot, 0);

% bootstrap 95% interval
pc_boot_ci = prctile(pc_boot, [2.5, 97.5]);
pc_boot_ciLow = pc_boot_ci(1);
pc_boot_ciHigh = pc_boot_ci(2);

% 有限网格带来的 peak-location resolution
delta_q_grid = dq / 2;

% 若需要单标准差不确定性，把网格贡献作为 uniform rounding error:
% std of uniform rounding error on interval of width dq is dq/sqrt(12)
delta_q_rounding = dq / sqrt(12);

% 合并 bootstrap Monte Carlo uncertainty 与 grid rounding uncertainty
delta_q_c = sqrt(delta_q_MC^2 + delta_q_rounding^2);

fprintf('bootstrap 完成，用时 %.2f s\n', elapsedBoot);

fprintf('\n====================================================\n');
fprintf('Peak-location uncertainty\n');
fprintf('====================================================\n');
fprintf('pc_chi = %.6f\n', pc_chi);
fprintf('delta_q_MC = std(pc_boot) = %.12f\n', delta_q_MC);
fprintf('bootstrap 95%% interval = [%.6f, %.6f]\n', ...
    pc_boot_ciLow, pc_boot_ciHigh);
fprintf('delta_q_grid = dq/2 = %.12f\n', delta_q_grid);
fprintf('delta_q_rounding = dq/sqrt(12) = %.12f\n', delta_q_rounding);
fprintf('combined one-sigma delta_q_c = %.12f\n', delta_q_c);
fprintf('final: pc_chi = %.6f ± %.6f\n', pc_chi, delta_q_c);
fprintf('====================================================\n');

%% ---------- 作图1：chi mean ± SEM ----------

figure('Color','w');

errorbar(q_list, CHI_mean, CHI_sem, '-o', ...
    'LineWidth', 1.2, ...
    'MarkerSize', 4);

hold on;

xline(pc_chi, '--r', ...
    sprintf('q_c^{sim}=%.3f', pc_chi), ...
    'LabelVerticalAlignment','bottom');

xlabel('Occupation probability q');
ylabel('\chi excluding largest cluster');
title('Site Percolation Susceptibility');
grid on;

yl = ylim;
ylim([0, yl(2)]);

%% ---------- 作图2：chi mean with 95% CI band ----------

figure('Color','w');

x = q_list(:);
y = CHI_mean(:);
lo = CHI_ciLow(:);
hi = CHI_ciHigh(:);

fill([x; flipud(x)], [lo; flipud(hi)], ...
    [0.85 0.85 1.0], ...
    'EdgeColor', 'none', ...
    'FaceAlpha', 0.45);

hold on;

plot(q_list, CHI_mean, '-b', ...
    'LineWidth', 1.5);

xline(pc_chi, '--r', ...
    sprintf('q_c^{sim}=%.3f', pc_chi), ...
    'LabelVerticalAlignment','bottom');

xlabel('Occupation probability q');
ylabel('\chi excluding largest cluster');
title('Mean susceptibility with 95% confidence band');
grid on;

yl = ylim;
ylim([0, yl(2)]);

legend('95% CI', 'mean \chi', 'q_c^{sim}', 'Location', 'best');

%% ---------- 作图3：bootstrap peak-location distribution ----------

figure('Color','w');

histogram(pc_boot, ...
    'BinMethod', 'integers', ...
    'FaceColor', [0.3 0.5 0.9], ...
    'EdgeColor', 'none');

hold on;

xline(pc_chi, '--r', ...
    sprintf('q_c^{sim}=%.3f', pc_chi), ...
    'LineWidth', 1.2, ...
    'LabelVerticalAlignment','bottom');

xline(pc_boot_ciLow, ':k', ...
    sprintf('2.5%%=%.3f', pc_boot_ciLow), ...
    'LabelVerticalAlignment','bottom');

xline(pc_boot_ciHigh, ':k', ...
    sprintf('97.5%%=%.3f', pc_boot_ciHigh), ...
    'LabelVerticalAlignment','top');

xlabel('Bootstrap peak location q');
ylabel('Count');
title('Bootstrap distribution of susceptibility peak location');
grid on;

%% ---------- 保存 ----------

save(outFile, ...
    'fname', ...
    'q_list', 'dq', ...
    'CHI_trials', ...
    'CHI_mean', 'CHI_std', 'CHI_sem', ...
    'CHI_ciHalfWidth', 'CHI_ciLow', 'CHI_ciHigh', ...
    'CHI_peak', 'idx_chi', 'pc_chi', ...
    'pc_boot', 'idx_boot', 'nBoot', ...
    'delta_q_MC', ...
    'pc_boot_ciLow', 'pc_boot_ciHigh', ...
    'delta_q_grid', 'delta_q_rounding', 'delta_q_c', ...
    'N', 'M', 'nTrials', ...
    'elapsed', 'elapsedBoot', ...
    'rngSeed', 'bootSeed', '-v7.3');

fprintf('\n结果已保存到: %s\n', outFile);
