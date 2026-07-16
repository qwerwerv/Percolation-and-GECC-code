clear; clc;

%% ----------------------------
% 参数区
%% ----------------------------
fname = 'facebook.txt';     % 边文件，两列[u v]，可含#注释行

% ===== 新采样参数 =====
NsampleTotal = 10000000;      % 全局总样本量：平均分配到每个实际出现的度上

% 并行参数
numWorkers = 126;               % 建议 4~8，太大容易内存顶爆导致 worker 中止

% q* 求解参数（求 rho(A(q))=1）
qL = 0.0;
qR = 1.0;
q_init = 0.03;
tolF = 1e-10;
tolQ = 1e-12;
maxIter = 50;

rng('shuffle');

%% ============================================================
%% 0) 读取边信息 + 清洗 + 重映射到 1..N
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

[~, ~, newIdx] = unique(rawEdges(:));
edges = reshape(newIdx, size(rawEdges));

% 去自环
edges = edges(edges(:,1) ~= edges(:,2), :);

% 无向边：统一成 i<j 并去重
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
%% 2) deg_list 与按度分组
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
assert(~isempty(existingDegs), '图中不存在度为 1..Kmax 的节点？');

fprintf('实际出现度数个数=%d, 最小=%d, 最大=%d\n', numel(existingDegs), min(existingDegs), max(existingDegs));

%% ============================================================
%% [AB] 并行分层抽样（总样本量 -> 平均到每个度 -> 分给该度所有节点）
%% ============================================================
fprintf('\n[AB] 开始并行分层抽样...\n');
fprintf('[AB] 总样本量 NsampleTotal = %d\n', NsampleTotal);

pool = gcp('nocreate');
if isempty(pool)
    pool = parpool('local', numWorkers);
end
fprintf('[AB] 并行池 workers 数: %d\n', pool.NumWorkers);

% ---- 节点任务列表 ----
% Vtask: 中心节点
% Ktask: 节点度
% Mtask: 节点采样预算（该节点要采多少个 x）
Vtask = zeros(0,1,'uint32');
Ktask = zeros(0,1,'uint32');
Mtask = zeros(0,1,'uint32');

numDeg = numel(existingDegs);
N1 = ceil(NsampleTotal / numDeg);   % 每个实际度层平均分到的预算

fprintf('[AB] 实际度层数 numDeg = %d\n', numDeg);
fprintf('[AB] 每个度层预算 N1 = ceil(%d / %d) = %d\n', NsampleTotal, numDeg, N1);

for di = 1:numel(existingDegs)
    k = existingDegs(di);
    vAll = nodesByDeg{k};
    nk = numel(vAll);
    if nk == 0
        continue;
    end

    mk = ceil(N1 / nk);   % 该度层内每个节点的采样预算

    fprintf('[AB] 度 k=%d: 节点数=%d, 每节点预算 mk=%d, 该度实际总预算=%d\n', ...
        k, nk, mk, mk*nk);

    Vtask = [Vtask; uint32(vAll(:))]; %#ok<AGROW>
    Ktask = [Ktask; uint32(repmat(k, nk, 1))]; %#ok<AGROW>
    Mtask = [Mtask; uint32(repmat(mk, nk, 1))]; %#ok<AGROW>
end

T = numel(Vtask);
assert(T > 0, '[AB] 任务为空：没有任何节点被纳入采样');

% ---- 按“大度优先、预算优先”排序 ----
taskMat = [double(Ktask), double(Mtask), double(Vtask)];
taskMat = sortrows(taskMat, [-1, -2]);   % 先按度降序，再按预算降序

Ktask = uint32(taskMat(:,1));
Mtask = uint32(taskMat(:,2));
Vtask = uint32(taskMat(:,3));

fprintf('[AB] 节点任务数 T=%d（所有节点均参与，已按大度优先排序）\n', T);

% ---- 实时进度：封顶显示，避免 >100% ----
dq = parallel.pool.DataQueue;
doneCounter = java.util.concurrent.atomic.AtomicInteger(0);
t0 = tic;
afterEach(dq, @(~) localProgressTick(doneCounter, T, t0));

results_cell = cell(T,1);

tAB_tic = tic;
parfor ti = 1:T
    v0 = double(Vtask(ti));
    kv = double(Ktask(ti));      % deg(v)
    M  = double(Mtask(ti));      % 当前节点采样预算

    Nv = nbr{v0};
    if isempty(Nv)
        results_cell{ti} = zeros(0,5);
        send(dq,1);
        continue;
    end

    % 工作数组
    markV_local = false(N,1);
    markX_local = false(N,1);
    inS2v_local = false(N,1);

    % 构造 S2(v)
    [S2v, yv, wv] = buildS2v_nocap(v0, Nv, nbr, markV_local);
    S2v_size = numel(S2v);

    if S2v_size == 0
        results_cell{ti} = zeros(0,5);
        send(dq,1);
        continue;
    end

    % 采样 x
    if M >= S2v_size
        idx_pick = 1:S2v_size;            % 全取
    else
        idx_pick = randperm(S2v_size, M); % 不放回抽样
    end

    Xpick = S2v(idx_pick);
    Ypick = yv(idx_pick);
    Wpick = wv(idx_pick);

    % 标记 S2(v)，便于后面计算 |S2(x)\S2(v)|
    inS2v_local(:) = false;
    inS2v_local(S2v) = true;

    M_eff = numel(Xpick);
    rec_v = zeros(M_eff, 5);

    for pp = 1:M_eff
        x = double(Xpick(pp));
        y = double(Ypick(pp));
        w = double(Wpick(pp));
        l = deg(x);

        Nx = nbr{x};
        S2x = buildS2set(x, Nx, nbr, markX_local);

        if isempty(S2x)
            rVal = 0;
        else
            % r_x = |S2(x) \ S2(v)|
            rVal = nnz(~inS2v_local(S2x));
        end

        rec_v(pp,:) = [y, w, kv, l, rVal];
    end

    results_cell{ti} = rec_v;
    send(dq,1);
end

tAB = toc(tAB_tic);

r_records = vertcat(results_cell{:});
recordIdx = size(r_records,1);

fprintf('\n[AB] 并行抽样完成，用时 %.3fs\n', tAB);
fprintf('[AB] 总样本数(实际记录数): %d\n', recordIdx);

%% ============================================================
%% 统计阶段（动态 unique(w)）
%% ============================================================
fprintf('\n[统计] 动态统计(按 unique(w)) 并组装 B1/B2...\n');

deg2idx = zeros(Kmax,1,'uint32');
for ik = 1:K
    deg2idx(deg_list(ik)) = uint32(ik);
end

y_vec = r_records(:,1);
w_vec = r_records(:,2);
k_vec = r_records(:,3);   % deg(v)
l_vec = r_records(:,4);   % deg(x)
r_vec = r_records(:,5);   % r_x = |S2(x)\S2(v)|

ik_vec = double(deg2idx(uint32(k_vec)));
il_vec = double(deg2idx(uint32(l_vec)));

bad = (ik_vec==0) | (il_vec==0);
if any(bad)
    warning('[统计] %d 条记录(k或l)不在deg_list中，丢弃。', nnz(bad));
    y_vec  = y_vec(~bad);
    w_vec  = w_vec(~bad);
    r_vec  = r_vec(~bad);
    ik_vec = ik_vec(~bad);
    il_vec = il_vec(~bad);
end

cnt_k = accumarray(ik_vec, 1, [K,1]);  % 每个k样本总数

% y=1,w=1
mask_y1 = (y_vec==1);
ik_y1 = ik_vec(mask_y1);
il_y1 = il_vec(mask_y1);
r_y1  = r_vec(mask_y1);

idx_y1 = sub2ind([K,K], ik_y1, il_y1);
cnt_y1w1  = reshape(accumarray(idx_y1, 1,    [K*K,1]), [K,K]);
rsum_y1w1 = reshape(accumarray(idx_y1, r_y1, [K*K,1]), [K,K]);

P_y1w1 = cnt_y1w1 ./ cnt_k;
P_y1w1(~isfinite(P_y1w1)) = 0;

r_y1w1 = rsum_y1w1 ./ cnt_y1w1;
r_y1w1(~isfinite(r_y1w1)) = 0;

fprintf('[统计] y=1,w=1 样本数: %d\n', sum(cnt_y1w1,'all'));

% y=2,w>=2
mask_y2 = (y_vec==2) & (w_vec>=2);
ik_y2 = ik_vec(mask_y2);
il_y2 = il_vec(mask_y2);
w_y2  = w_vec(mask_y2);
r_y2  = r_vec(mask_y2);

w_set = unique(w_y2);
w_set = sort(w_set);

P_y2w_cell = cell(numel(w_set),1);
r_y2w_cell = cell(numel(w_set),1);

total_y2 = 0;
for ii = 1:numel(w_set)
    w = w_set(ii);
    mask_w = (w_y2 == w);

    ik_w = ik_y2(mask_w);
    il_w = il_y2(mask_w);
    r_w  = r_y2(mask_w);

    idx_w = sub2ind([K,K], ik_w, il_w);
    cntMat  = reshape(accumarray(idx_w, 1,   [K*K,1]), [K,K]);
    rsumMat = reshape(accumarray(idx_w, r_w, [K*K,1]), [K,K]);

    Ptmp = cntMat ./ cnt_k;
    Ptmp(~isfinite(Ptmp)) = 0;

    rtmp = rsumMat ./ cntMat;
    rtmp(~isfinite(rtmp)) = 0;

    P_y2w_cell{ii} = Ptmp;
    r_y2w_cell{ii} = rtmp;

    total_y2 = total_y2 + sum(cntMat,'all');
end

if isempty(w_set)
    fprintf('[统计] y=2: 没有 w>=2 样本。\n');
else
    fprintf('[统计] y=2: 样本数=%d, unique(w)=%d, 范围=[%d,%d]\n', ...
        total_y2, numel(w_set), w_set(1), w_set(end));
end

%% ============================================================
%% Part C：组装 B1/B2，Newton 求 q*
%% ============================================================
fprintf('\n[C] 求解 rho(A(q))=1 的 q* ...\n');
B1 = r_y1w1 .* P_y1w1;
numW = numel(w_set);
B2_cell = cell(numW,1);
for ii = 1:numW
    B2_cell{ii} = r_y2w_cell{ii} .* P_y2w_cell{ii};
end

[q_star, rho_star, ok_newton, it_newton] = solve_q_newton( ...
    B1, B2_cell, w_set, qL, qR, q_init, tolF, tolQ, maxIter);

fprintf('[C] Newton结束: ok=%d, iter=%d, q*=%.12g, rho(A(q*))=%.12g\n', ...
    ok_newton, it_newton, q_star, rho_star);

A_star = q_star * B1;
for ii = 1:numW
    w = w_set(ii);
    A_star = A_star + q_star * (1 - (1 - q_star)^w) * B2_cell{ii};
end
rho_check = power_rho(A_star, 1e-10, 1000, []);
fprintf('[C] check: rho(A(q*))=%.12g\n', rho_check);

%% ============================================================
%% 输出汇总
%% ============================================================
fprintf('\n========== 运行汇总 ==========\n');
fprintf('总样本记录数: %d\n', recordIdx);
fprintf('并行抽样用时: %.3fs\n', tAB);
fprintf('y=2 unique(w) 个数: %d\n', numel(w_set));
if ~isempty(w_set)
    fprintf('y=2 w范围: [%d, %d]\n', w_set(1), w_set(end));
end
fprintf('临界 q* = %.12g\n', q_star);
fprintf('rho(A(q*)) = %.12g\n', rho_star);
fprintf('Newton ok=%d, iter=%d\n', ok_newton, it_newton);

%% ============================================================
%% Local functions
%% ============================================================

function localProgressTick(counter, T, t0)
    d = counter.incrementAndGet();
    dshow = min(d, T);
    fprintf('[AB] progress(v): %d/%d (%.1f%%), elapsed=%.1fs\n', ...
        dshow, T, 100*dshow/T, toc(t0));
end

function [S2v, yv, wv] = buildS2v_nocap(v, Nv, nbr, markV)
% S2(v): 包含自己v（y=0,w=0） + 1-hop 全进（y=1,w=1） + 
%        2-hop 仅保留共同邻居>=2（y=2,w=真实共同邻居数，不截断）

    markV(:) = false;
    markV(Nv) = true;

    cand = unique([nbr{Nv}]);

    cap = 1 + numel(Nv) + numel(cand) + 16;
    S2v = zeros(cap,1,'uint32');
    yv  = zeros(cap,1,'uint8');
    wv  = zeros(cap,1,'uint32');

    % --- 先放自己 v ---
    s2vIdx = 1;
    S2v(s2vIdx) = uint32(v);
    yv(s2vIdx)  = uint8(0);
    wv(s2vIdx)  = uint32(0);

    % --- 再放 1-hop ---
    nNv = numel(Nv);
    if nNv > 0
        S2v(s2vIdx + (1:nNv)) = uint32(Nv(:));
        yv(s2vIdx + (1:nNv))  = uint8(1);
        wv(s2vIdx + (1:nNv))  = uint32(1);
        s2vIdx = s2vIdx + nNv;
    end

    % --- 2-hop ---
    for jj = 1:numel(cand)
        x0 = cand(jj);
        if x0 == v || markV(x0), continue; end

        Nx0 = nbr{x0};
        if isempty(Nx0), continue; end

        w0 = nnz(markV(Nx0));
        if w0 >= 2
            s2vIdx = s2vIdx + 1;
            if s2vIdx > numel(S2v)
                grow = max(1024, ceil(numel(S2v)*0.5));
                S2v = [S2v; zeros(grow,1,'uint32')]; %#ok<AGROW>
                yv  = [yv;  zeros(grow,1,'uint8')];  %#ok<AGROW>
                wv  = [wv;  zeros(grow,1,'uint32')]; %#ok<AGROW>
            end
            S2v(s2vIdx) = uint32(x0);
            yv(s2vIdx)  = uint8(2);
            wv(s2vIdx)  = uint32(w0);
        end
    end

    S2v = S2v(1:s2vIdx);
    yv  = yv(1:s2vIdx);
    wv  = wv(1:s2vIdx);

    [S2v, ia] = unique(S2v, 'stable');
    yv = double(yv(ia));
    wv = double(wv(ia));
    S2v = double(S2v);
end


function S2 = buildS2set(node, N1, nbr, mark)
% S2(node): 1-hop + 满足共同邻居>=2 的 2-hop
    if isempty(N1)
        S2 = [];
        return;
    end

    mark(:) = false;
    mark(N1) = true;

    cand = unique([nbr{N1}]);

    cap = numel(N1) + numel(cand) + 16;
    S2 = zeros(cap,1,'uint32');
    n1n = numel(N1);
    S2(1:n1n) = uint32(N1(:));
    s2Idx = n1n;

    for jj = 1:numel(cand)
        z = cand(jj);
        if z == node || mark(z), continue; end

        Nz = nbr{z};
        if isempty(Nz), continue; end

        if nnz(mark(Nz)) >= 2
            s2Idx = s2Idx + 1;
            if s2Idx > numel(S2)
                S2 = [S2; zeros(max(1024, ceil(numel(S2)*0.5)), 1, 'uint32')]; %#ok<AGROW>
            end
            S2(s2Idx) = uint32(z);
        end
    end

    S2 = double(unique(S2(1:s2Idx), 'stable'));
end

function [rho, v] = power_rho(A, tol, maxIter, v0)
% 幂法估计谱半径（非负矩阵适用）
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

        Av = A*v;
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

