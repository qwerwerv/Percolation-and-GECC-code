clear; clc;

%% ----------------------------
% 参数区
%% ----------------------------
fname = 'network_after_convert_1.txt';   % 边文件，两列[u v]，可含#注释行

NsampleTotal = 10000000;   % 全局总样本量：平均到每个实际出现度
numWorkers   = 6;          % 并行worker数

% q* 求解参数（rho(A(q))=1）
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
if size(rawEdges,2) < 2
    error('%s 至少应有两列 [u v]', fname);
end
rawEdges = rawEdges(:,1:2);

[~,~,newIdx] = unique(rawEdges(:));
edges = reshape(newIdx, size(rawEdges));

% 去自环
edges = edges(edges(:,1) ~= edges(:,2), :);

% 无向化 i<j 并去重
u = edges(:,1); v = edges(:,2);
sw = u > v; tmp = u(sw); u(sw) = v(sw); v(sw) = tmp;
edges = unique([u v], 'rows');

N = max(edges(:));
E = size(edges,1);
fprintf('清洗+重映射后: N=%d, E=%d\n', N, E);

%% ============================================================
%% 1) 建图 + 度 + 邻居表
%% ============================================================
G = graph(edges(:,1), edges(:,2));
G = simplify(G);

deg = degree(G);
Kmax = max(deg);

fprintf('图信息: N=%d, E=%d, 最大度Kmax=%d\n', numnodes(G), numedges(G), Kmax);

nbr = cell(N,1);
for i = 1:N
    nbr{i} = neighbors(G,i).';
end

%% ============================================================
%% 2) 度分组
%% ============================================================
deg_list = unique(deg).';
K = numel(deg_list);

nodesByDeg = cell(Kmax,1);
for i = 1:N
    k = deg(i);
    if k >= 1 && k <= Kmax
        nodesByDeg{k}(end+1) = i; %#ok<AGROW>
    end
end
existingDegs = find(~cellfun(@isempty, nodesByDeg));
assert(~isempty(existingDegs), '图中没有有效度节点。');

fprintf('实际出现度数个数=%d, 最小=%d, 最大=%d\n', ...
    numel(existingDegs), min(existingDegs), max(existingDegs));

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
    if nk == 0, continue; end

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

    % 只从1-hop里采样 x（不取 v 自己）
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

%% ============================================================
%% 统计阶段（仅提取 r(k,l)；不再用采样估计P）
%% ============================================================
fprintf('\n[统计] 计算 r(k,l) ...\n');

deg2idx = zeros(Kmax,1,'uint32');
for ik = 1:K
    deg2idx(deg_list(ik)) = uint32(ik);
end

% r_records: [y,w,k,l,r]
k_vec = r_records(:,3);
l_vec = r_records(:,4);
r_vec = r_records(:,5);

ik_vec = double(deg2idx(uint32(k_vec)));
il_vec = double(deg2idx(uint32(l_vec)));

bad = (ik_vec==0) | (il_vec==0);
if any(bad)
    warning('[统计] %d 条记录(k或l)不在deg_list中，丢弃。', nnz(bad));
    r_vec  = r_vec(~bad);
    ik_vec = ik_vec(~bad);
    il_vec = il_vec(~bad);
end

idx_kl = sub2ind([K,K], ik_vec, il_vec);
cnt_kl_r  = reshape(accumarray(idx_kl, 1,     [K*K,1]), [K,K]);
rsum_kl_r = reshape(accumarray(idx_kl, r_vec, [K*K,1]), [K,K]);

r_y1w1 = rsum_kl_r ./ cnt_kl_r;
r_y1w1(~isfinite(r_y1w1)) = 0;

fprintf('[统计] r(k,l) 非零计数格子数: %d\n', nnz(cnt_kl_r));

%% ============================================================
%% 由全网络直接统计 P(l|k)（无采样偏差）
%% ============================================================
fprintf('\n[统计] 由全网络直接统计 P(l|k)...\n');

s = edges(:,1);
t = edges(:,2);

ks = deg(s); ls = deg(t);   % 方向 s -> t
kt = deg(t); lt = deg(s);   % 方向 t -> s

ik_s = double(deg2idx(uint32(ks)));
il_s = double(deg2idx(uint32(ls)));
ik_t = double(deg2idx(uint32(kt)));
il_t = double(deg2idx(uint32(lt)));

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
%% Part C：1-hop 下直接阈值（无需牛顿）
%% A(q)=q*B1 => q* = 1/rho(B1)
%% ============================================================
fprintf('\n[C] 直接计算 q* = 1/rho(B1) (1-hop only)...\n');

B1 = r_y1w1 .* P_l_given_k;

% 如果 B1 非负，主特征值就是谱半径；用 eig 最直接
lambda_B1 = eig(B1);
rho_B1 = max(abs(lambda_B1));

if rho_B1 > 0
    q_star = 1 / rho_B1;
else
    q_star = inf;
end

fprintf('[C] rho(B1)=%.12g\n', rho_B1);
fprintf('[C] q* = 1/rho(B1)=%.12g\n', q_star);

% 可选 sanity check
if isfinite(q_star)
    rho_check = max(abs(eig(q_star * B1)));
else
    rho_check = 0;
end
fprintf('[C] check rho(q*B1)=%.12g\n', rho_check);

%% ============================================================
%% Part C2：树近似阈值（用 l-1 替代 r）
%% A_tree(q) = q * B1_tree,  B1_tree(k,l) = (l-1) * P(l|k)
%% ============================================================
fprintf('\n[C2] 树近似阈值（r -> l-1）...\n');

Lmat = repmat(double(deg_list(:)).', K, 1);   % KxK
Rtree = max(Lmat - 1, 0);

B1_tree = Rtree .* P_l_given_k;

% 直接算谱半径
lambda_tree = eig(B1_tree);
rho_tree = max(abs(lambda_tree));

if rho_tree > 0
    q_tree = 1 / rho_tree;
    rho_tree_check = max(abs(eig(q_tree * B1_tree)));  % 可选检查
else
    q_tree = inf;
    rho_tree_check = 0;
end

fprintf('[C2] rho(B1_tree)=%.12g\n', rho_tree);
fprintf('[C2] q_tree = 1/rho(B1_tree) = %.12g\n', q_tree);
fprintf('[C2] check rho(q_tree*B1_tree)=%.12g\n', rho_tree_check);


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
            ok = false; break;
        end

        drho = (u.' * (dA * v)) / denom;
        if abs(drho) < 1e-14 || ~isfinite(drho)
            ok = false; break;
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
