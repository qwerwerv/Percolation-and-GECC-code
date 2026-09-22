clear; clc;

%% ----------------------------
% 参数区
%% ----------------------------

fname = 'us_roads_DC.txt';   % 边文件，两列[u v]，可含#注释行

NsampleTotal = 1000000;     % 全局总样本量：平均到每个实际出现正度
numWorkers   = 8;           % 并行worker数

% 是否只保留最大连通分量
keepLargestComponentOnly = true;

% q* 求解参数，当前 1-hop 版本实际不使用 Newton
qL = 0.0;
qR = 1.0;
q_init = 0.03;
tolF = 1e-10;
tolQ = 1e-12;
maxIter = 50;

rng('shuffle');

%% ============================================================
%% 0) 读取边 + 清洗 + 重映射到 1..N
%% ============================================================

fid = fopen(fname,'r');
assert(fid > 0, '打不开文件：%s', fname);

C = textscan(fid, '%f%f%*[^\n]', 'CommentStyle', '#');
fclose(fid);

rawEdges = [C{1}, C{2}];

if isempty(rawEdges) || size(rawEdges,2) < 2
    error('%s 至少应有两列 [u v]', fname);
end

rawEdges = rawEdges(:,1:2);

% 去掉 NaN / Inf
rawEdges = rawEdges(all(isfinite(rawEdges), 2), :);

if isempty(rawEdges)
    error('去掉 NaN/Inf 后没有有效边。');
end

% ------------------------------------------------------------
% 先去自环，再重映射
% 这样可以避免“只出现在自环中的节点”被映射后变成孤立节点
% ------------------------------------------------------------
numSelfLoopsRaw = sum(rawEdges(:,1) == rawEdges(:,2));
rawEdges = rawEdges(rawEdges(:,1) ~= rawEdges(:,2), :);

if isempty(rawEdges)
    error('去自环后没有有效边。');
end

% 无向化 i<j 并去重
u = rawEdges(:,1);
v = rawEdges(:,2);

sw = u > v;
tmp = u(sw);
u(sw) = v(sw);
v(sw) = tmp;

rawEdges = unique([u v], 'rows');

% 再重映射到 1..N
[originalNodeIDs,~,newIdx] = unique(rawEdges(:));
edges = reshape(newIdx, size(rawEdges));

% 再保险：无向化 + 去重
u = edges(:,1);
v = edges(:,2);

sw = u > v;
tmp = u(sw);
u(sw) = v(sw);
v(sw) = tmp;

edges = unique([u v], 'rows');

N = max(edges(:));
E = size(edges,1);

fprintf('\n========== 读入与清洗完成 ==========\n');
fprintf('输入文件: %s\n', fname);
fprintf('去除自环数量 = %d\n', numSelfLoopsRaw);
fprintf('清洗+重映射后: N=%d, E=%d\n', N, E);
fprintf('====================================\n');

%% ============================================================
%% 1) 建图 + 初始连通性检测 + 只保留最大连通簇 + 度 + 邻居表
%% ============================================================

G = graph(edges(:,1), edges(:,2), [], N);
G = simplify(G);

N = numnodes(G);
E = numedges(G);
edges = G.Edges.EndNodes;

fprintf('\n========== 原始图信息 ==========\n');
fprintf('原始图: N = %d, E = %d\n', N, E);

%% ---------- 初始连通性检测 ----------
bins0 = conncomp(G);
compSizes0_raw = accumarray(bins0(:), 1);
compSizes0 = sort(compSizes0_raw, 'descend');

numComp0 = numel(compSizes0);
largestComp0 = compSizes0(1);
largestRatio0 = largestComp0 / N;

deg0 = degree(G);
avgDeg0 = mean(deg0);
maxDeg0 = max(deg0);
minDeg0 = min(deg0);
numIsolated0 = nnz(deg0 == 0);

fprintf('\n========== 初始网络连通性检测 ==========\n');
fprintf('节点数 N_original = %d\n', N);
fprintf('边数 E_original = %d\n', E);
fprintf('平均度 <k> = %.6f\n', avgDeg0);
fprintf('最大度 k_max = %d\n', maxDeg0);
fprintf('最小度 k_min = %d\n', minDeg0);
fprintf('孤立节点数 deg=0 = %d\n', numIsolated0);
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

topK_comp = min(20, numComp0);
fprintf('\n前 %d 大连通分量大小:\n', topK_comp);
disp(compSizes0(1:topK_comp)');

if numComp0 == 1
    fprintf('\n结论：初始网络是连通图。\n');
else
    fprintf('\n结论：初始网络不是连通图，被分成了 %d 个连通分量。\n', numComp0);
end

fprintf('========================================\n');

%% ---------- 保存原始网络信息 ----------
N_original = N;
E_original = E;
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

    [~, largestCompID] = max(compSizes0_raw);
    keepNodes = find(bins0 == largestCompID);

    G_lcc = subgraph(G, keepNodes);
    G_lcc = simplify(G_lcc);

    G = G_lcc;

    N = numnodes(G);
    E = numedges(G);

    % 重新提取边列表，后面 P(l|k) 统计还要用 edges
    edges = G.Edges.EndNodes;

    % 保险：无向边标准化 + 去重
    u_lcc = edges(:,1);
    v_lcc = edges(:,2);

    sw_lcc = u_lcc > v_lcc;
    tmp_lcc = u_lcc(sw_lcc);
    u_lcc(sw_lcc) = v_lcc(sw_lcc);
    v_lcc(sw_lcc) = tmp_lcc;

    edges = unique([u_lcc, v_lcc], 'rows');
    E = size(edges, 1);

    % 再用 edges 重建一次 G，确保编号和边表一致
    G = graph(edges(:,1), edges(:,2), [], N);
    G = simplify(G);

    N = numnodes(G);
    E = numedges(G);
    edges = G.Edges.EndNodes;

    % 裁剪后检查
    bins_check = conncomp(G);
    compSizes_check = sort(accumarray(bins_check(:), 1), 'descend');

    fprintf('\n========== 已保留最大连通分量 ==========\n');
    fprintf('原始节点数 N_original = %d\n', N_original);
    fprintf('原始边数 E_original = %d\n', E_original);
    fprintf('新节点数 N = %d\n', N);
    fprintf('新边数 E = %d\n', E);
    fprintf('删除节点数 = %d\n', N_original - N);
    fprintf('删除边数 = %d\n', E_original - E);
    fprintf('保留节点比例 = %.6f\n', N / N_original);
    fprintf('保留边比例 = %.6f\n', E / E_original);
    fprintf('裁剪后连通分量数量 = %d\n', numel(compSizes_check));
    fprintf('裁剪后最大连通分量大小 = %d\n', compSizes_check(1));

    if numel(compSizes_check) == 1
        fprintf('结论：裁剪后网络是连通图。\n');
    else
        warning('裁剪后网络仍然不是连通图，请检查。');
    end

    fprintf('========================================\n\n');

else

    fprintf('\n不裁剪网络：原始网络已经连通，或 keepLargestComponentOnly=false。\n\n');

end

%% ---------- 后续真正用于计算的网络 ----------
N_used = N;
E_used = E;

deg = degree(G);
Kmax = max(deg);

fprintf('后续计算使用图: N_used=%d, E_used=%d, 最大度 Kmax=%d\n', N_used, E_used, Kmax);
fprintf('孤立节点数 deg=0: %d\n', nnz(deg == 0));

if Kmax < 1
    error('图中没有正度节点，无法继续计算。');
end

%% ---------- 构造邻居表 ----------
nbr = cell(N,1);

for i = 1:N
    nbr{i} = neighbors(G,i).';
end

clear bins0 compSizes0_raw deg0 G_lcc bins_check compSizes_check;
clear u_lcc v_lcc sw_lcc tmp_lcc;
clear rawEdges u v sw tmp;

%% ============================================================
%% 2) 度分组
%% ============================================================

% 只保留正度
deg_list = unique(deg(deg > 0)).';
K = numel(deg_list);

if K == 0
    error('没有正度节点。');
end

nodesByDeg = cell(Kmax,1);

for i = 1:N
    k = deg(i);

    if k >= 1 && k <= Kmax
        nodesByDeg{k}(end+1) = i; %#ok<AGROW>
    end
end

existingDegs = find(~cellfun(@isempty, nodesByDeg));

assert(~isempty(existingDegs), '图中没有有效度节点。');

fprintf('\n========== 度分组信息 ==========\n');
fprintf('实际出现正度个数 = %d\n', numel(existingDegs));
fprintf('最小正度 = %d\n', min(existingDegs));
fprintf('最大正度 = %d\n', max(existingDegs));
fprintf('================================\n');

%% ============================================================
%% [AB] 并行分层抽样（只1-hop）
%% 记录格式: [y, w, k, l, r]，其中只会有 y=1,w=1
%% r = |S1(x)\S1(v)|，S1(node) = {node}∪N(node)
%% ============================================================

fprintf('\n[AB] 开始并行分层抽样(1-hop only)...\n');
fprintf('[AB] 总样本量 NsampleTotal = %d\n', NsampleTotal);

pool = gcp('nocreate');

if isempty(pool)
    pool = parpool('local', numWorkers);
elseif pool.NumWorkers ~= numWorkers
    delete(pool);
    pool = parpool('local', numWorkers);
end

fprintf('[AB] 并行池 workers 数: %d\n', pool.NumWorkers);

Vtask = zeros(0,1,'uint32');
Ktask = zeros(0,1,'uint32');
Mtask = zeros(0,1,'uint32');

numDeg = numel(existingDegs);
N1 = ceil(NsampleTotal / numDeg);

for di = 1:numel(existingDegs)

    k = existingDegs(di);
    vAll = nodesByDeg{k};
    nk = numel(vAll);

    if nk == 0
        continue;
    end

    mk = ceil(N1 / nk);

    Vtask = [Vtask; uint32(vAll(:))]; %#ok<AGROW>
    Ktask = [Ktask; uint32(repmat(k, nk, 1))]; %#ok<AGROW>
    Mtask = [Mtask; uint32(repmat(mk, nk, 1))]; %#ok<AGROW>
end

T = numel(Vtask);
assert(T > 0, '任务为空。');

taskMat = [double(Ktask), double(Mtask), double(Vtask)];
taskMat = sortrows(taskMat, [-1, -2]); % 大度优先

Ktask = uint32(taskMat(:,1));
Mtask = uint32(taskMat(:,2));
Vtask = uint32(taskMat(:,3));

fprintf('[AB] 节点任务数 T=%d\n', T);

dq = parallel.pool.DataQueue;
doneCounter = java.util.concurrent.atomic.AtomicInteger(0);
t0 = tic;

afterEach(dq, @(~) localProgressTick(doneCounter, T, t0));

results_cell = cell(T,1);

tAB_tic = tic;

parfor ti = 1:T

    v0 = double(Vtask(ti));
    kv = double(Ktask(ti));
    M  = double(Mtask(ti));

    Nv = nbr{v0};

    if isempty(Nv)
        results_cell{ti} = zeros(0,5);
        send(dq,1);
        continue;
    end

    % S1(v) = {v} U N(v)
    S1v = double(unique([v0, Nv(:).'], 'stable'));
    nS1v = numel(S1v);

    if nS1v <= 1
        results_cell{ti} = zeros(0,5);
        send(dq,1);
        continue;
    end

    % 只从1-hop里采样 x，不取 v 自己
    candX = double(Nv(:).');   % y=1, w=1
    nc = numel(candX);

    if M >= nc
        Xpick = candX;
    else
        Xpick = candX(randperm(nc, M));
    end

    inS1v = false(N,1);
    inS1v(S1v) = true;

    M_eff = numel(Xpick);
    rec_v = zeros(M_eff,5);

    for pp = 1:M_eff

        x = double(Xpick(pp));
        l = deg(x);

        % S1(x) = {x} U N(x)
        Nx = nbr{x};
        S1x = double(unique([x, Nx(:).'], 'stable'));

        rVal = nnz(~inS1v(S1x));   % |S1(x)\S1(v)|

        % 只1-hop: y=1, w=1
        rec_v(pp,:) = [1, 1, kv, l, rVal];
    end

    results_cell{ti} = rec_v;
    send(dq,1);
end

tAB = toc(tAB_tic);

r_records = vertcat(results_cell{:});
recordIdx = size(r_records,1);

fprintf('\n[AB] 完成，用时 %.3fs\n', tAB);
fprintf('[AB] 总样本记录数: %d\n', recordIdx);

if isempty(r_records)
    error('[AB] 没有产生任何样本记录。');
end

%% ============================================================
%% 统计阶段：计算 r(k,l)
%% ============================================================

fprintf('\n[统计] 计算 r(k,l) ...\n');

% 再保险：只考虑正度
deg_list = unique(deg(deg > 0)).';
K = numel(deg_list);

if K == 0
    error('没有正度节点，无法计算 r(k,l)。');
end

Kmax = max(deg_list);

deg2idx = zeros(Kmax,1,'uint32');

for ik = 1:K

    dval = deg_list(ik);

    if dval >= 1 && dval <= Kmax
        deg2idx(dval) = uint32(ik);
    end
end

% r_records: [y,w,k,l,r]
k_vec = r_records(:,3);
l_vec = r_records(:,4);
r_vec = r_records(:,5);

% 防止 k 或 l 为 0 或超过 Kmax
valid_kl = ...
    k_vec >= 1 & k_vec <= Kmax & ...
    l_vec >= 1 & l_vec <= Kmax;

if any(~valid_kl)
    warning('[统计] %d 条记录的 k/l 非法，已丢弃。', nnz(~valid_kl));
end

k_vec = k_vec(valid_kl);
l_vec = l_vec(valid_kl);
r_vec = r_vec(valid_kl);

ik_vec = double(deg2idx(uint32(k_vec)));
il_vec = double(deg2idx(uint32(l_vec)));

bad = (ik_vec == 0) | (il_vec == 0);

if any(bad)
    warning('[统计] %d 条记录(k或l)不在 deg_list 中，丢弃。', nnz(bad));

    r_vec  = r_vec(~bad);
    ik_vec = ik_vec(~bad);
    il_vec = il_vec(~bad);
end

if isempty(r_vec)
    error('[统计] 有效 r_records 为空，无法计算 r(k,l)。');
end

idx_kl = sub2ind([K,K], ik_vec, il_vec);

cnt_kl_r  = reshape(accumarray(idx_kl, 1,     [K*K,1]), [K,K]);
rsum_kl_r = reshape(accumarray(idx_kl, r_vec, [K*K,1]), [K,K]);

r_y1w1 = rsum_kl_r ./ cnt_kl_r;
r_y1w1(~isfinite(r_y1w1)) = 0;

fprintf('[统计] r(k,l) 非零计数格子数: %d\n', nnz(cnt_kl_r));

%% ============================================================
%% 由全网络直接统计 P(l|k)，无采样偏差
%% ============================================================

fprintf('\n[统计] 由全网络直接统计 P(l|k)...\n');

s = edges(:,1);
t = edges(:,2);

ks = deg(s);
ls = deg(t);

kt = deg(t);
lt = deg(s);

valid_st = ...
    ks >= 1 & ks <= Kmax & ...
    ls >= 1 & ls <= Kmax & ...
    kt >= 1 & kt <= Kmax & ...
    lt >= 1 & lt <= Kmax;

if any(~valid_st)
    warning('[统计] %d 条边的端点度非法，已丢弃。', nnz(~valid_st));
end

ks = ks(valid_st);
ls = ls(valid_st);
kt = kt(valid_st);
lt = lt(valid_st);

ik_s = double(deg2idx(uint32(ks)));
il_s = double(deg2idx(uint32(ls)));
ik_t = double(deg2idx(uint32(kt)));
il_t = double(deg2idx(uint32(lt)));

valid_idx = ...
    ik_s > 0 & il_s > 0 & ...
    ik_t > 0 & il_t > 0;

if any(~valid_idx)
    warning('[统计] %d 条边的度索引不存在，已丢弃。', nnz(~valid_idx));
end

ik_s = ik_s(valid_idx);
il_s = il_s(valid_idx);
ik_t = ik_t(valid_idx);
il_t = il_t(valid_idx);

idx_st = sub2ind([K,K], ik_s, il_s);
idx_ts = sub2ind([K,K], ik_t, il_t);

cnt_kl_net = reshape( ...
    accumarray(idx_st, 1, [K*K,1]) + accumarray(idx_ts, 1, [K*K,1]), ...
    [K,K]);

rowSum_net = sum(cnt_kl_net, 2);

P_l_given_k = cnt_kl_net ./ rowSum_net;
P_l_given_k(~isfinite(P_l_given_k)) = 0;

chk = sum(P_l_given_k, 2);

fprintf('[统计] P(l|k) 行归一化检查（前10行）:\n');
disp(chk(1:min(10,K)));

%% ============================================================
%% Part C：1-hop 下直接阈值
%% A(q)=q*B1 => q* = 1/rho(B1)
%% ============================================================

fprintf('\n[C] 直接计算 q* = 1/rho(B1) (1-hop only)...\n');

B1 = r_y1w1 .* P_l_given_k;

if isempty(B1) || all(B1(:) == 0)
    rho_B1 = 0;
else
    lambda_B1 = eig(B1);
    rho_B1 = max(abs(lambda_B1));
end

if rho_B1 > 0
    q_star = 1 / rho_B1;
else
    q_star = inf;
end

fprintf('[C] rho(B1)=%.12g\n', rho_B1);
fprintf('[C] q* = 1/rho(B1)=%.12g\n', q_star);

% sanity check
if isfinite(q_star)
    rho_check = max(abs(eig(q_star * B1)));
else
    rho_check = 0;
end

fprintf('[C] check rho(q*B1)=%.12g\n', rho_check);

%% ============================================================
%% Part C2：树近似阈值，用 l-1 替代 r
%% A_tree(q) = q * B1_tree
%% B1_tree(k,l) = (l-1) * P(l|k)
%% ============================================================

fprintf('\n[C2] 树近似阈值（r -> l-1）...\n');

Lmat = repmat(double(deg_list(:)).', K, 1);
Rtree = max(Lmat - 1, 0);

B1_tree = Rtree .* P_l_given_k;

if isempty(B1_tree) || all(B1_tree(:) == 0)
    rho_tree = 0;
else
    lambda_tree = eig(B1_tree);
    rho_tree = max(abs(lambda_tree));
end

if rho_tree > 0
    q_tree = 1 / rho_tree;
    rho_tree_check = max(abs(eig(q_tree * B1_tree)));
else
    q_tree = inf;
    rho_tree_check = 0;
end

fprintf('[C2] rho(B1_tree)=%.12g\n', rho_tree);
fprintf('[C2] q_tree = 1/rho(B1_tree) = %.12g\n', q_tree);
fprintf('[C2] check rho(q_tree*B1_tree)=%.12g\n', rho_tree_check);

%% ============================================================
%% 保存结果
%% ============================================================

outFile = 'threshold_1hop_LCC_result.mat';

save(outFile, ...
    'fname', ...
    'keepLargestComponentOnly', ...
    'originalNodeIDs', ...
    'N_original', 'E_original', ...
    'numComp_original', ...
    'largestComp_original', 'largestRatio_original', ...
    'compSizes_original', ...
    'avgDeg_original', 'maxDeg_original', 'minDeg_original', ...
    'numIsolated_original', ...
    'N_used', 'E_used', ...
    'edges', 'deg', 'deg_list', 'K', 'Kmax', ...
    'NsampleTotal', 'numWorkers', ...
    'r_records', 'recordIdx', ...
    'r_y1w1', 'cnt_kl_r', 'rsum_kl_r', ...
    'P_l_given_k', 'cnt_kl_net', ...
    'B1', 'rho_B1', 'q_star', 'rho_check', ...
    'B1_tree', 'rho_tree', 'q_tree', 'rho_tree_check', ...
    'tAB', ...
    '-v7.3');

fprintf('\n结果已保存到: %s\n', outFile);
fprintf('\n全部计算完成。\n');

%% ============================================================
%% Local functions
%% ============================================================

function localProgressTick(counter, T, t0)

    d = counter.incrementAndGet();
    dshow = min(d, T);

    fprintf('[AB] progress(v): %d/%d (%.1f%%), elapsed=%.1fs\n', ...
        dshow, T, 100*dshow/T, toc(t0));
end

function [rho, v] = power_rho(A, tol, maxIter, v0)

    n = size(A,1);

    if nargin < 4 || isempty(v0)
        v = rand(n,1);
    else
        v = v0;
    end

    nv = norm(v);

    if nv == 0
        v = ones(n,1);
        nv = norm(v);
    end

    v = v / nv;

    rho_old = 0;

    for it = 1:maxIter

        z = A * v;
        nz = norm(z);

        if nz == 0
            rho = 0;
            v = z;
            return;
        end

        v = z / nz;

        Av = A * v;
        rho = (v' * Av) / (v' * v);

        if abs(rho - rho_old) < tol * max(1, abs(rho))
            return;
        end

        rho_old = rho;
    end
end

function [q_star, rho_star, ok, iter] = solve_q_newton(B1, B2_cell, w_set, qL, qR, q_init, tolF, tolQ, maxIter)

    numW = numel(w_set);
    q = q_init;
    ok = true;
    rho_star = nan;
    rho = nan;

    for iter = 1:maxIter

        A = q * B1;

        for ii = 1:numW
            w = w_set(ii);
            A = A + q * (1 - (1 - q)^w) * B2_cell{ii};
        end

        [rho, v] = power_rho(A, 1e-10, 1000, []);
        f = rho - 1;

        if abs(f) < tolF
            q_star = q;
            rho_star = rho;
            return;
        end

        dA = B1;

        for ii = 1:numW
            w = w_set(ii);
            coeff = 1 - (1 - q)^w + q * w * (1 - q)^(w - 1);
            dA = dA + coeff * B2_cell{ii};
        end

        [~, u] = power_rho(A.', 1e-10, 1000, []);

        denom = u.' * v;

        if abs(denom) < 1e-14 || ~isfinite(denom)
            ok = false;
            break;
        end

        drho = (u.' * (dA * v)) / denom;

        if abs(drho) < 1e-14 || ~isfinite(drho)
            ok = false;
            break;
        end

        q_next = q - f / drho;
        q_next = min(max(q_next, qL), qR);

        if abs(q_next - q) < tolQ

            q_star = q_next;
            A2 = q_next * B1;

            for ii = 1:numW
                w = w_set(ii);
                A2 = A2 + q_next * (1 - (1 - q_next)^w) * B2_cell{ii};
            end

            rho_star = power_rho(A2, 1e-10, 1000, []);
            return;
        end

        q = q_next;
    end

    q_star = q;
    rho_star = rho;
    ok = false;
end
