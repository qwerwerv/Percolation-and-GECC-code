%% =========================================================
% 大网络 uv 随机抽样版：限制 v ∈ S2u
%
% 目标：
%   对大网络不再枚举所有 u<v，而是随机抽样 uv。
%
% 抽样对象：
%   只抽满足 v ∈ S2u 且 v ~= u 的节点对。
%
% 新估计对象：
%   对每个有效 uv，定义：
%
%       S2uv = S2u ∩ S2v
%       n = |S2uv|
%
%   在 S2uv 内部枚举所有节点对 xy，x<y。
%
%   若：
%       S2x ∩ S2y == S2uv
%   则该 xy 记为 0；
%   否则记为 1。
%
%   记 0 的数量为 zeroCount。
%
%   新 flag 定义为：
%
%       flag_uv = (C(n,2) - zeroCount) / C(n,2)
%
%   即 S2uv 内部所有节点对中，S2x ∩ S2y ~= S2uv 的比例。
%
% 有效节点对定义：
%   numel(S2u ∩ S2v) > 0
%
% 即：
%   排除 |S2u ∩ S2v| = 0 的 uv；
%   保留 |S2u ∩ S2v| = 1 的 uv。
%
% 特点：
%   1) 不构造 pairList
%   2) 不保存 flagEachPair
%   3) 不保存 candNumEachPair
%   4) 不保存 S2edgeCell
%   5) 不保存 adjEid / edgeIdMat
%   6) 随机抽样满足 v ∈ S2u 的 uv
%   7) 新 flag 是连续值，不再是 0/1
%   8) 给出 avgFlag 的样本均值标准误和 95% 置信区间
%% =========================================================

clc; clear;

%% ====================== 用户配置区 ======================

% 网络文件
fname = 'us_roads_DC.txt';

% MATLAB 并行 worker 数
% 大网络不要开太大，否则 S2cell 会被复制，占内存。
numWorkers = 8;

% 目标有效样本数
% 建议：
%   快速测试：1000 或 5000
%   正式估计：50000、100000、200000
targetValidSamples = 100000;

% 每轮随机抽多少个 uv
batchDraw = 20000;

% 最大随机抽样次数，防止有效 pair 太少导致无限循环
maxTotalDraw = 50000000;

% 随机种子，保证可复现
rngSeed = 20260429;

% 输出文件
outFile = 'sampling_uv_newFlag_result.mat';

%% ============================================================
%% 0) 读取边信息 + 清洗 + 重映射到 1..N
%% ============================================================

fprintf('\n====================================================\n');
fprintf('大网络 uv 随机抽样版：限制 v ∈ S2u\n');
fprintf('输入文件: %s\n', fname);
fprintf('目标有效样本数: %.0f\n', targetValidSamples);
fprintf('每轮抽样 uv 数: %.0f\n', batchDraw);
fprintf('抽样条件: v ∈ S2u, v ~= u\n');
fprintf('有效节点对定义: |S2u ∩ S2v| > 0\n');
fprintf('即：排除交集为 0，保留交集为 1\n');
fprintf('新 flag: (C(n,2)-zeroCount)/C(n,2), n=|S2uv|\n');
fprintf('====================================================\n\n');

fid = fopen(fname,'r');
assert(fid > 0, '打不开文件：%s', fname);

C = textscan(fid, '%f%f%*[^\n]', 'CommentStyle', '#');
fclose(fid);

rawEdges = [C{1}, C{2}];

if isempty(rawEdges)
    error('文件 %s 中没有读到有效边。', fname);
end

rawEdges = rawEdges(:,1:2);

% 将原始节点编号重映射到 1..N
[~, ~, newIdx] = unique(rawEdges(:));
edges = reshape(newIdx, size(rawEdges));

% 去自环
edges = edges(edges(:,1) ~= edges(:,2), :);

% 无向边：统一成 i<j 并去重
u0 = edges(:,1);
v0 = edges(:,2);

sw = u0 > v0;
tmp = u0(sw);
u0(sw) = v0(sw);
v0(sw) = tmp;

edges = unique([u0 v0], 'rows');

if isempty(edges)
    error('清洗后边集为空。');
end

n = max(edges(:));
m = size(edges,1);

numPairsAll = n * (n - 1) / 2;

fprintf('图读入完成: n=%d, m=%d\n', n, m);
fprintf('全部节点对数量: %.0f\n', numPairsAll);

%% ============================================================
%% 0.5) 检查连通性，并只保留最大连通簇
%% ============================================================

fprintf('\n开始检测原始网络连通性...\n');

Gtmp = graph(edges(:,1), edges(:,2), [], n);

bins = conncomp(Gtmp);
compSizesRaw = accumarray(bins(:), 1);
compSizes = sort(compSizesRaw, 'descend');

numComp = numel(compSizes);
largestCompSize = compSizes(1);
largestCompRatio = largestCompSize / n;

fprintf('\n===== 原始网络连通性 =====\n');
fprintf('原始节点数 n = %d\n', n);
fprintf('原始边数 m = %d\n', m);
fprintf('连通分量数量 = %d\n', numComp);
fprintf('最大连通分量大小 = %d\n', largestCompSize);
fprintf('最大连通分量占比 = %.6f\n', largestCompRatio);

if numComp >= 2
    fprintf('第二大连通分量大小 = %d\n', compSizes(2));
    fprintf('第二大连通分量占比 = %.6f\n', compSizes(2) / n);
else
    fprintf('第二大连通分量大小 = 0\n');
    fprintf('第二大连通分量占比 = 0.000000\n');
end

topK = min(20, numComp);
fprintf('前 %d 大连通分量大小:\n', topK);
disp(compSizes(1:topK)');

% 记录原始网络规模
n_original = n;
m_original = m;
numComp_original = numComp;
largestCompSize_original = largestCompSize;
largestCompRatio_original = largestCompRatio;
compSizes_original = compSizes;

%% ---------- 只保留最大连通簇 ----------
if numComp > 1

    [~, largestCompID] = max(compSizesRaw);
    keepNodes = find(bins == largestCompID);

    keepMask = false(n, 1);
    keepMask(keepNodes) = true;

    % 只保留两端都在最大连通簇中的边
    edgeKeep = keepMask(edges(:,1)) & keepMask(edges(:,2));
    edges_lcc_oldID = edges(edgeKeep, :);

    % 将最大连通簇节点重新编号为 1..n
    oldToNew = zeros(n, 1, 'uint32');
    oldToNew(keepNodes) = uint32(1:numel(keepNodes));

    edges = double([oldToNew(edges_lcc_oldID(:,1)), oldToNew(edges_lcc_oldID(:,2))]);

    % 再次标准化和去重，保险
    u_lcc = edges(:,1);
    v_lcc = edges(:,2);

    sw_lcc = u_lcc > v_lcc;
    tmp_lcc = u_lcc(sw_lcc);
    u_lcc(sw_lcc) = v_lcc(sw_lcc);
    v_lcc(sw_lcc) = tmp_lcc;

    edges = unique([u_lcc, v_lcc], 'rows');

    n = numel(keepNodes);
    m = size(edges, 1);

    fprintf('\n===== 已只保留最大连通簇 =====\n');
    fprintf('新节点数 n = %d\n', n);
    fprintf('新边数 m = %d\n', m);
    fprintf('删除节点数 = %d\n', n_original - n);
    fprintf('删除边数 = %d\n', m_original - m);
    fprintf('保留节点比例 = %.6f\n', n / n_original);
    fprintf('保留边比例 = %.6f\n', m / m_original);

else

    fprintf('\n原始网络已经是连通图，不需要裁剪。\n');

    keepNodes = (1:n)';
    n_original = n;
    m_original = m;
    numComp_original = 1;
    largestCompSize_original = n;
    largestCompRatio_original = 1;
    compSizes_original = n;

end

% 更新全部节点对数量
numPairsAll = n * (n - 1) / 2;

fprintf('\n用于后续测量的网络规模:\n');
fprintf('n = %d\n', n);
fprintf('m = %d\n', m);
fprintf('全部节点对数量 C(n,2) = %.0f\n', numPairsAll);
fprintf('================================\n');

clear Gtmp bins compSizesRaw compSizes keepMask edgeKeep edges_lcc_oldID;
clear oldToNew u_lcc v_lcc sw_lcc tmp_lcc;

%% ============================================================
%% 1) 构造稀疏邻接矩阵 G
%% ============================================================

fprintf('\n开始构造稀疏邻接矩阵 G...\n');

G = sparse(edges(:,1), edges(:,2), 1, n, n, 2*m);
G = G + G';
G = spones(G);

fprintf('G 构造完成，nnz(G)=%.0f\n', nnz(G));

%% ============================================================
%% 2) 构造邻接表 adjNbr
%% ============================================================

fprintf('\n开始构造邻接表 adjNbr...\n');

adjNbr = cell(n,1);

for i = 1:n
    nbr = find(G(:,i));
    adjNbr{i} = uint32(nbr(:)');
end

fprintf('邻接表构造完成。\n');

%% ============================================================
%% 3) 并行池
%% ============================================================

pool = gcp('nocreate');

if isempty(pool)
    pool = parpool('local', numWorkers);
elseif pool.NumWorkers ~= numWorkers
    delete(pool);
    pool = parpool('local', numWorkers);
end

fprintf('并行池 workers 数: %d\n', pool.NumWorkers);

%% ============================================================
%% 4) 预计算每个节点的 S2
%% ============================================================

fprintf('\n开始预计算所有节点的 S2...\n');

S2cell = cell(n,1);

dq1 = parallel.pool.DataQueue;
afterEach(dq1, @updateProgressS2);

tS2 = tic;

parfor u = 1:n
    S2cell{u} = buildS2set_sparse_uint(G, u);
    send(dq1, 1);
end

elapsedS2 = toc(tS2);

fprintf('S2 预计算完成，用时 %.3f 秒\n', elapsedS2);

%% 后面不再需要 G 和原始边变量
clear G rawEdges edges u0 v0 sw tmp;

%% S2 规模诊断
lens = cellfun(@numel, S2cell);

fprintf('\n===== S2 统计 =====\n');
fprintf('S2 平均长度 = %.3f\n', mean(lens));
fprintf('S2 中位数长度 = %.3f\n', median(lens));
fprintf('S2 最大长度 = %d\n', max(lens));
fprintf('S2 总 membership = %.0f\n', sum(lens));
fprintf('S2 元素本体内存约 = %.3f GB\n', sum(lens)*4/1024^3);

clear lens;

%% ============================================================
%% 4.5) 为 v ∈ S2u 的抽样预计算权重
%% ============================================================

fprintf('\n开始预计算 v ∈ S2u 抽样权重...\n');

% 当前 buildS2set_sparse_uint 中 S2cell{u} 包含 u 自身
% 所以每个 u 的可选 v 数量为 numel(S2cell{u}) - 1
s2Deg = cellfun(@numel, S2cell) - 1;

% 只保留至少存在一个 v ∈ S2u 且 v ~= u 的中心节点
validCenters = find(s2Deg > 0);

if isempty(validCenters)
    error('所有节点的 S2cell{u}\\{u} 都为空，无法进行 v ∈ S2u 抽样。');
end

weights = double(s2Deg(validCenters));
cumWeights = cumsum(weights);
totalDirectedS2Pairs = cumWeights(end);

fprintf('v ∈ S2u 抽样权重预计算完成。\n');
fprintf('可作为中心 u 的节点数 = %d / %d\n', numel(validCenters), n);
fprintf('有向 S2 对总数 sum_u(|S2u|-1) = %.0f\n', totalDirectedS2Pairs);

clear s2Deg weights;

%% ============================================================
%% 5) 随机抽样 uv 并计算新 flag
%% ============================================================

fprintf('\n开始随机抽样 uv，约束条件：v ∈ S2u, v ~= u...\n');

rng(rngSeed, 'twister');

numValidSamples = 0;

% 新 flag 是连续值，不再是 0/1
% sumFlag   = sum_uv flag_uv
% sumFlagSq = sum_uv flag_uv^2
sumFlag = 0;
sumFlagSq = 0;

totalUVDraw = 0;
batchID = 0;

tSample = tic;

while numValidSamples < targetValidSamples && totalUVDraw < maxTotalDraw

    batchID = batchID + 1;

    remainDraw = maxTotalDraw - totalUVDraw;
    batchNow = min(batchDraw, remainDraw);

    fprintf('\n----------------------------------------------------\n');
    fprintf('Batch %d 开始：本轮随机抽 %.0f 个满足 v ∈ S2u 的 uv\n', batchID, batchNow);

    %% 随机生成满足 v ∈ S2u 的节点对
    %
    % 抽样逻辑：
    %   1) 按照 |S2u|-1 的权重抽中心节点 u；
    %   2) 从 S2cell{u}\{u} 中随机抽 v；
    %   3) 最后转成 u<v，方便后续无向节点对处理。
    %
    % 注意：
    %   原始方向满足 vRaw ∈ S2cell{uRaw}。
    %   转成 u<v 后，uVec/vVec 只表示无向节点对。

    r = rand(batchNow, 1) * totalDirectedS2Pairs;

    % 用累计权重选择中心节点 u
    centerIdx = discretize(r, [0; cumWeights(:)]);

    % 极少数边界情况安全处理
    bad = isnan(centerIdx);
    if any(bad)
        centerIdx(bad) = numel(validCenters);
    end

    uRaw = uint32(validCenters(centerIdx));
    vRaw = zeros(batchNow, 1, 'uint32');

    % 对每个 u，从 S2u 中随机选一个 v，排除 v = u
    for ii = 1:batchNow

        uu = uRaw(ii);
        Su = S2cell{double(uu)};

        pos = randi(numel(Su));
        vv = Su(pos);

        while vv == uu
            pos = randi(numel(Su));
            vv = Su(pos);
        end

        vRaw(ii) = vv;
    end

    % 转成 u < v
    uVec = uRaw;
    vVec = vRaw;

    swapMask = uVec > vVec;
    tmp = uVec(swapMask);
    uVec(swapMask) = vVec(swapMask);
    vVec(swapMask) = tmp;

    totalUVDraw = totalUVDraw + batchNow;

    validBatch = false(batchNow, 1);

    % 新 flag 是连续值
    flagBatch = zeros(batchNow, 1);

    tBatch = tic;

    %% 并行判断每个抽样 uv
    parfor i = 1:batchNow
        [validBatch(i), flagBatch(i)] = judge_one_uv_sample( ...
            uVec(i), vVec(i), S2cell);
    end

    elapsedBatch = toc(tBatch);

    validIdx = find(validBatch);
    numValidThisBatch = numel(validIdx);

    if numValidThisBatch > 0

        need = targetValidSamples - numValidSamples;

        % 如果最后一个 batch 超过目标有效样本数，只取前 need 个有效样本
        if numValidThisBatch > need
            validIdx = validIdx(1:need);
            numValidThisBatch = need;
        end

        flagThis = flagBatch(validIdx);

        sumFlagThisBatch = sum(flagThis);
        sumFlagSqThisBatch = sum(flagThis.^2);

        numValidSamples = numValidSamples + numValidThisBatch;

        sumFlag = sumFlag + sumFlagThisBatch;
        sumFlagSq = sumFlagSq + sumFlagSqThisBatch;

    else
        sumFlagThisBatch = 0;
        sumFlagSqThisBatch = 0;
    end

    %% 当前估计值和置信区间
    if numValidSamples > 1

        avgFlag = sumFlag / numValidSamples;

        varFlag = (sumFlagSq - numValidSamples * avgFlag^2) / (numValidSamples - 1);
        varFlag = max(varFlag, 0);

        se = sqrt(varFlag / numValidSamples);
        ciLow = avgFlag - 1.96 * se;
        ciHigh = avgFlag + 1.96 * se;

    elseif numValidSamples == 1

        avgFlag = sumFlag;
        se = NaN;
        ciLow = NaN;
        ciHigh = NaN;

    else

        avgFlag = NaN;
        se = NaN;
        ciLow = NaN;
        ciHigh = NaN;

    end

    elapsedTotal = toc(tSample);
    validRate = numValidSamples / totalUVDraw;

    fprintf('Batch %d 完成，用时 %.3f 秒\n', batchID, elapsedBatch);
    fprintf('本轮有效样本数 = %.0f\n', numValidThisBatch);
    fprintf('本轮 flag 总和 = %.12f\n', sumFlagThisBatch);
    fprintf('累计随机 uv 抽样数 = %.0f\n', totalUVDraw);
    fprintf('累计有效样本数 = %.0f / %.0f\n', numValidSamples, targetValidSamples);
    fprintf('累计有效率约 = %.6f\n', validRate);
    fprintf('累计 flag 总和 = %.12f\n', sumFlag);
    fprintf('当前 avgFlag = %.12f\n', avgFlag);
    fprintf('当前 SE = %.12f\n', se);
    fprintf('当前 95%% CI = [%.12f, %.12f]\n', ciLow, ciHigh);
    fprintf('累计抽样用时 = %.3f 秒\n', elapsedTotal);

    %% 每个 batch 保存一次 checkpoint
    checkpointFile = 'sampling_uv_newFlag_checkpoint.mat';

    save(checkpointFile, ...
        'numValidSamples', ...
        'sumFlag', 'sumFlagSq', ...
        'totalUVDraw', 'targetValidSamples', 'batchID', ...
        'avgFlag', 'se', 'ciLow', 'ciHigh', ...
        'rngSeed', 'fname', 'n', 'm', ...
        'totalDirectedS2Pairs', '-v7.3');
end

elapsedSample = toc(tSample);

%% ============================================================
%% 6) 最终结果
%% ============================================================

if numValidSamples == 0

    avgFlag = NaN;
    se = NaN;
    ciLow = NaN;
    ciHigh = NaN;

    warning('没有抽到任何有效节点对，请增大 maxTotalDraw 或检查网络结构。');

elseif numValidSamples == 1

    avgFlag = sumFlag;
    se = NaN;
    ciLow = NaN;
    ciHigh = NaN;

else

    avgFlag = sumFlag / numValidSamples;

    varFlag = (sumFlagSq - numValidSamples * avgFlag^2) / (numValidSamples - 1);
    varFlag = max(varFlag, 0);

    se = sqrt(varFlag / numValidSamples);
    ciLow = avgFlag - 1.96 * se;
    ciHigh = avgFlag + 1.96 * se;

end

fprintf('\n====================================================\n');
fprintf('随机抽样完成\n');
fprintf('====================================================\n');
fprintf('抽样约束: v ∈ S2u, v ~= u\n');
fprintf('总随机 uv 抽样数 = %.0f\n', totalUVDraw);
fprintf('有效样本数 ns>0 = %.0f\n', numValidSamples);
fprintf('有效率约 = %.12f\n', numValidSamples / max(totalUVDraw, 1));
fprintf('flag 总和 = %.12f\n', sumFlag);
fprintf('avgFlag 估计值 = %.12f\n', avgFlag);
fprintf('标准误 SE = %.12f\n', se);
fprintf('95%% 置信区间 = [%.12f, %.12f]\n', ciLow, ciHigh);
fprintf('S2 预计算用时 = %.3f 秒\n', elapsedS2);
fprintf('抽样计算用时 = %.3f 秒\n', elapsedSample);
fprintf('====================================================\n');

save(outFile, ...
    'avgFlag', 'se', 'ciLow', 'ciHigh', ...
    'sumFlag', 'sumFlagSq', ...
    'numValidSamples', ...
    'totalUVDraw', 'targetValidSamples', 'batchDraw', ...
    'rngSeed', 'fname', 'n', 'm', ...
    'elapsedS2', 'elapsedSample', ...
    'totalDirectedS2Pairs', '-v7.3');

fprintf('最终结果已保存到: %s\n', outFile);

%% =========================================================
%% 本地函数区
%% =========================================================

function [isValid, flagValue] = judge_one_uv_sample(uu, vv, S2cell)
    % 判断一个抽样节点对 (uu,vv)
    %
    % 新 flag 定义：
    %
    %   S2uv = S2u ∩ S2v
    %   n = |S2uv|
    %
    %   在 S2uv 内部枚举所有节点对 xy，x<y。
    %
    %   若 S2x ∩ S2y == S2uv，则该 xy 记为 0；
    %   否则记为 1。
    %
    %   令 zeroCount = 记为 0 的 xy 数量。
    %
    %   新 flag:
    %
    %       flagValue = (C(n,2) - zeroCount) / C(n,2)
    %
    %   即 S2uv 内部所有节点对中，S2x ∩ S2y ~= S2uv 的比例。
    %
    % 注意：
    %   这里枚举的是 S2uv 内部所有节点对 xy；
    %   不要求 xy 是真实边。

    u = double(uu);
    v = double(vv);

    S2uv = intersect_sorted_uint(S2cell{u}, S2cell{v});
    ns = numel(S2uv);

    % 只排除交集为空的 uv；
    % 交集大小为 1 的 uv 保留。
    if ns == 0
        isValid = false;
        flagValue = 0;
        return;
    end

    isValid = true;

    totalPairs = ns * (ns - 1) / 2;

    % 如果 ns=1，则 C(n,2)=0。
    % 此时没有 xy 可枚举，按 0 处理，避免除以 0。
    if totalPairs == 0
        flagValue = 0;
        return;
    end

    zeroCount = 0;

    %% 枚举 S2uv 内部所有节点对 xy，x<y
    for ia = 1:ns-1

        x = S2uv(ia);

        for ib = ia+1:ns

            y = S2uv(ib);

            % 当前参考对 uv 本身也会被检验。
            % 对 uv 本身有 S2u ∩ S2v == S2uv，因此它会贡献一个 0。
            % 当前新公式不再额外 -1。

            if intersection_equals_target_uint( ...
                    S2cell{double(x)}, S2cell{double(y)}, S2uv)
                zeroCount = zeroCount + 1;
            end
        end
    end

    % 新定义：
    %
    %   flag = (C(n,2) - zeroCount) / C(n,2)
    %
    % 即 S2uv 内部所有节点对中，S2x ∩ S2y ~= S2uv 的比例。
    flagValue = (totalPairs - zeroCount) / totalPairs;
end

function S2 = buildS2set_sparse_uint(G, u)
    % 构造节点 u 的 S2 集合。
    %
    % 当前定义：
    %   S2(u) 包含：
    %       1) u 自身；
    %       2) u 的一阶邻居；
    %       3) 与 u 至少有 2 个共同邻居的节点。
    %
    % 即：
    %   shared = G * indicator(Nu)
    %   secondNodes = find(shared >= 2)
    %
    % 并排除已经在 {u} ∪ Nu 中的节点，最后取并集。

    n = size(G,1);

    Nu = find(G(:,u))';
    baseSet = unique([u, Nu]);

    if isempty(Nu)
        S2 = uint32(u);
        return;
    end

    nu = sparse(Nu, 1, 1, n, 1);
    shared = G * nu;

    secondNodes = find(shared >= 2)';

    if ~isempty(secondNodes)
        inBase = false(1,n);
        inBase(baseSet) = true;
        secondNodes = secondNodes(~inBase(secondNodes));
    end

    S2 = uint32(unique([baseSet, secondNodes]));
end

function c = intersect_sorted_uint(a, b)
    % 求两个升序 uint32 数组的交集。
    %
    % 输入：
    %   a, b: 升序 uint32 数组
    %
    % 输出：
    %   c = intersect(a,b)
    %
    % 说明：
    %   使用双指针，避免 MATLAB intersect 的额外开销。

    a = a(:)';
    b = b(:)';

    na = numel(a);
    nb = numel(b);

    if na == 0 || nb == 0
        c = uint32([]);
        return;
    end

    ia = 1;
    ib = 1;
    k = 0;

    c = zeros(1, min(na, nb), 'uint32');

    while ia <= na && ib <= nb
        if a(ia) == b(ib)
            k = k + 1;
            c(k) = a(ia);
            ia = ia + 1;
            ib = ib + 1;
        elseif a(ia) < b(ib)
            ia = ia + 1;
        else
            ib = ib + 1;
        end
    end

    c = c(1:k);
end

function tf = intersection_equals_target_uint(a, b, target)
    % 判断 intersect(a,b) 是否严格等于 target。
    %
    % 不显式生成完整 intersect 数组，降低内存和时间开销。
    %
    % 输入：
    %   a, b:
    %       升序 uint32 数组
    %
    %   target:
    %       升序 uint32 数组
    %
    % 输出：
    %   tf:
    %       true  表示 intersect(a,b) == target
    %       false 表示 intersect(a,b) ~= target
    %
    % 注意：
    %   这里要求完全相等：
    %       1) inter 中不能有 target 之外的元素；
    %       2) target 中也不能有 inter 没有的元素。

    a = a(:)';
    b = b(:)';
    target = target(:)';

    na = numel(a);
    nb = numel(b);
    nt = numel(target);

    ia = 1;
    ib = 1;
    it = 1;

    while ia <= na && ib <= nb

        if a(ia) == b(ib)

            val = a(ia);

            if it > nt
                tf = false;
                return;
            end

            if val ~= target(it)
                tf = false;
                return;
            end

            ia = ia + 1;
            ib = ib + 1;
            it = it + 1;

        elseif a(ia) < b(ib)
            ia = ia + 1;
        else
            ib = ib + 1;
        end
    end

    % 如果 target 没有被完整匹配完，则说明 inter 缺少 target 中的元素。
    tf = (it == nt + 1);
end

function updateProgressS2(~)
    % S2 预计算进度显示函数。
    %
    % 通过 parallel.pool.DataQueue 在 parfor 中回传进度。

    persistent cnt total tStart stepPrint

    if isempty(cnt)
        cnt = 0;
        total = evalin('base', 'n');
        tStart = tic;
        stepPrint = max(1, floor(total / 100));
    end

    cnt = cnt + 1;

    if mod(cnt, stepPrint) == 0 || cnt == total
        elapsed = toc(tStart);
        pct = 100 * cnt / total;
        speed = cnt / max(elapsed, eps);
        remain = (total - cnt) / max(speed, eps);

        fprintf('S2进度: %d/%d, %.2f%%, 用时 %.1fs, 剩余 %.1fs\n', ...
            cnt, total, pct, elapsed, remain);
    end

    if cnt == total
        cnt = [];
        total = [];
        tStart = [];
        stepPrint = [];
    end
end
