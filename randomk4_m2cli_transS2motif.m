clear; clc;

%% ============================================================
%% 用户参数
%% ============================================================

rngSeed = 20260429;
rng(rngSeed, 'twister');

% 基础图参数
N0 = 1000;          % 基础图原始节点数
baseDegree = 4;    % 随机正则基础图度数

% 每条基础边 e=(a,b) 随机生成 m_e 个 cd 单元
mMin = 3;
mMax = 8;

% ------------------------------------------------------------
% 转换比例：
% 从所有 cd 单元中随机选择 convertFrac 比例，
% 把 cd motif 转换为 1-6-2-3-4-5 motif
% ------------------------------------------------------------
convertFrac = 0;     % 例如 0.3 表示转换 30%

% 只输出转换后的边表文件
outEdgeFile_after = 'network_after_convert_0.txt';

fprintf('\n===== 参数 =====\n');
fprintf('基础图节点数 N0 = %d\n', N0);
fprintf('基础图度 baseDegree = %d\n', baseDegree);
fprintf('m_e 范围 = [%d, %d]\n', mMin, mMax);
fprintf('convertFrac = %.6f\n', convertFrac);
fprintf('输出文件 = %s\n', outEdgeFile_after);

%% ============================================================
%% 参数检查
%% ============================================================

if mod(N0 * baseDegree, 2) ~= 0
    error('N0 * baseDegree 必须为偶数。');
end

if baseDegree >= N0
    error('baseDegree 必须小于 N0。');
end

if mMin < 1
    error('mMin 必须 >= 1。');
end

if mMax < mMin
    error('mMax 必须 >= mMin。');
end

if convertFrac < 0 || convertFrac > 1
    error('convertFrac 必须在 [0,1]。');
end

%% ============================================================
%% 1) 生成随机 baseDegree-正则基础图
%% ============================================================

fprintf('\n开始生成随机 %d-正则基础图...\n', baseDegree);

baseEdges = generate_random_regular_graph(N0, baseDegree);

baseEdges = sort(baseEdges, 2);
baseEdges = unique(baseEdges, 'rows');

G0 = graph(baseEdges(:,1), baseEdges(:,2), [], N0);
deg0 = degree(G0);

fprintf('基础图生成完成。\n');
fprintf('基础图节点数 = %d\n', numnodes(G0));
fprintf('基础图边数 E0 = %d\n', numedges(G0));
fprintf('基础图最小度 = %d\n', min(deg0));
fprintf('基础图最大度 = %d\n', max(deg0));
fprintf('基础图平均度 = %.6f\n', mean(deg0));

if min(deg0) ~= baseDegree || max(deg0) ~= baseDegree
    error('基础图不是严格正则图。');
end

%% ============================================================
%% 2) 对每条基础边生成随机 m_e 个 cd motif
%%
%% 对基础边 e=(a,b):
%%   每个 cd 单元新增两个节点 c,d
%%   添加边：
%%      a-c
%%      a-d
%%      b-c
%%      b-d
%%      c-d
%%
%% 每个 cd 单元：
%%   新增节点数 = 2
%%   新增边数 = 5
%% ============================================================

fprintf('\n开始生成 cd motif 网络...\n');

E0 = size(baseEdges, 1);

% 每条基础边随机抽取 m_e
mList = randi([mMin, mMax], E0, 1);

% 最终节点数
N_before = N0 + 2 * sum(mList);

% 每个 cd 单元 5 条边
edgeCountPerMotif = 5 .* mList;
totalEdgesEstimate = sum(edgeCountPerMotif);

edges = zeros(totalEdgesEstimate, 2);

% motifInfo 每行：
% e, a, b, m_e, newStart, newEnd
%
% 对于第 e 条基础边：
% 第 t 个 cd 单元：
%   c_t = newStart + 2*(t-1)
%   d_t = newStart + 2*(t-1) + 1
motifInfo = zeros(E0, 6);

ptr = 0;
nodePtr = N0;

for e = 1:E0

    a = baseEdges(e, 1);
    b = baseEdges(e, 2);
    m = mList(e);

    newStart = nodePtr + 1;
    newEnd   = nodePtr + 2*m;

    motifInfo(e,:) = [e, a, b, m, newStart, newEnd];

    for t = 1:m

        c = nodePtr + 2*(t-1) + 1;
        d = nodePtr + 2*(t-1) + 2;

        % cd motif 的 5 条边
        ptr = ptr + 1;
        edges(ptr,:) = [a, c];

        ptr = ptr + 1;
        edges(ptr,:) = [a, d];

        ptr = ptr + 1;
        edges(ptr,:) = [b, c];

        ptr = ptr + 1;
        edges(ptr,:) = [b, d];

        ptr = ptr + 1;
        edges(ptr,:) = [c, d];
    end

    nodePtr = nodePtr + 2*m;
end

edges = edges(1:ptr, :);

if nodePtr ~= N_before
    error('节点计数错误。');
end

edges = sort(edges, 2);
edges = unique(edges, 'rows');

G_before = graph(edges(:,1), edges(:,2), [], N_before);
deg_before = degree(G_before);

fprintf('cd motif 网络生成完成。\n');
fprintf('转换前节点数 N = %d\n', numnodes(G_before));
fprintf('转换前边数 E = %d\n', numedges(G_before));
fprintf('预估边数 = %d\n', totalEdgesEstimate);
fprintf('实际边数 = %d\n', size(edges,1));

%% ============================================================
%% 3) 按比例把 cd motif 转换为 1-6-2-3-4-5 motif
%%
%% 原 cd 单元：
%%   a-c
%%   a-d
%%   b-c
%%   b-d
%%   c-d
%%
%% 转换后：
%%   令：
%%      1 = a
%%      2 = c
%%      3 = 新增节点 p3
%%      4 = 新增节点 p4
%%      5 = d
%%      6 = b
%%
%%   新 motif 边：
%%      1-2
%%      2-3
%%      3-6
%%      1-4
%%      2-5
%%      4-5
%%      5-6
%%      2-4
%%      2-6
%% ============================================================

fprintf('\n开始按比例转换 cd motif...\n');

[edges_after, N_after, convertInfo] = convert_cd_to_162345_motif( ...
    edges, motifInfo, N_before, convertFrac);

G_after = graph(edges_after(:,1), edges_after(:,2), [], N_after);
deg_after = degree(G_after);

fprintf('\n转换完成。\n');
fprintf('转换前节点数 = %d\n', N_before);
fprintf('转换后节点数 = %d\n', N_after);
fprintf('新增节点数 = %d\n', N_after - N_before);

fprintf('转换前边数 = %d\n', numedges(G_before));
fprintf('转换后边数 = %d\n', numedges(G_after));
fprintf('边数变化 = %d\n', numedges(G_after) - numedges(G_before));

fprintf('总 cd 单元数 = %d\n', convertInfo.totalCdUnits);
fprintf('目标转换数 = %d\n', convertInfo.numConvertTarget);
fprintf('实际转换数 = %d\n', convertInfo.numConverted);

%% ============================================================
%% 只输出转换后的网络边表
%% ============================================================

writematrix(edges_after, outEdgeFile_after, 'Delimiter', 'space');
fprintf('转换后边表已保存到: %s\n', outEdgeFile_after);

%% ============================================================
%% 4) 转换前后度统计
%% ============================================================

fprintf('\n===== 转换前度统计 =====\n');
print_degree_stats(deg_before, N0, '转换前');

fprintf('\n===== 转换后度统计 =====\n');
print_degree_stats(deg_after, N0, '转换后');

%% ============================================================
%% 5) motif 数量和理论统计
%% ============================================================

totalCdUnits = sum(mList);
numConverted = convertInfo.numConverted;
numRemainCd = totalCdUnits - numConverted;

fprintf('\n===== motif 数量统计 =====\n');
fprintf('原始 cd 单元总数 = %d\n', totalCdUnits);
fprintf('转换为 162345 motif 数 = %d\n', numConverted);
fprintf('剩余 cd 单元数 = %d\n', numRemainCd);
fprintf('实际转换比例 = %.6f\n', numConverted / totalCdUnits);

fprintf('\n===== 理论边数变化 =====\n');
fprintf('每个 cd motif 边数 = 5\n');
fprintf('每个 162345 motif 边数 = 9\n');
fprintf('但转换复用旧节点 c,d，并新增两个节点。\n');
fprintf('每转换一个单元：删除 5 条旧边，添加 9 条新边，净增加 4 条边。\n');
fprintf('理论边数增加 = 4 * numConverted = %d\n', 4*numConverted);

fprintf('\n===== 理论节点数变化 =====\n');
fprintf('每转换一个单元新增 2 个节点。\n');
fprintf('理论节点数增加 = 2 * numConverted = %d\n', 2*numConverted);

%% ============================================================
%% 6) 连通性检查
%% ============================================================

bins_before = conncomp(G_before);
numComp_before = max(bins_before);
compSizes_before = histcounts(bins_before, 1:(numComp_before+1));

bins_after = conncomp(G_after);
numComp_after = max(bins_after);
compSizes_after = histcounts(bins_after, 1:(numComp_after+1));

fprintf('\n===== 连通性检查 =====\n');
fprintf('转换前连通分量数 = %d\n', numComp_before);
fprintf('转换前最大连通分量节点数 = %d\n', max(compSizes_before));
fprintf('转换前最大连通分量占比 = %.6f\n', max(compSizes_before) / numnodes(G_before));

fprintf('转换后连通分量数 = %d\n', numComp_after);
fprintf('转换后最大连通分量节点数 = %d\n', max(compSizes_after));
fprintf('转换后最大连通分量占比 = %.6f\n', max(compSizes_after) / numnodes(G_after));

fprintf('\n全部完成。\n');

%% ============================================================
%% 7) 可选画图，小网络时开启
%% ============================================================

if N_after <= 300
    figure;

    subplot(1,2,1);
    plot(G_before);
    title('Before convert');

    subplot(1,2,2);
    plot(G_after);
    title('After convert');
end

%% ============================================================
%% 局部函数 1：生成随机 d-正则简单图
%% ============================================================

function edges = generate_random_regular_graph(N, d)

    maxTry = 10000;

    if mod(N*d, 2) ~= 0
        error('N*d 必须为偶数。');
    end

    if d >= N
        error('d 必须小于 N。');
    end

    for attempt = 1:maxTry

        stubs = repelem(1:N, d);
        stubs = stubs(randperm(numel(stubs)));

        pairs = reshape(stubs, 2, []).';

        % 检查自环
        if any(pairs(:,1) == pairs(:,2))
            continue;
        end

        pairs = sort(pairs, 2);

        % 检查多重边
        if size(unique(pairs, 'rows'), 1) ~= size(pairs, 1)
            continue;
        end

        edges = pairs;
        return;
    end

    error('随机正则图生成失败。请减小 d 或增大 N，或更换生成算法。');
end

%% ============================================================
%% 局部函数 2：按比例转换 cd motif 为 162345 motif
%% ============================================================

function [edgesOut, Nout, info] = convert_cd_to_162345_motif(edgesIn, motifInfo, Nin, convertFrac)

    % ------------------------------------------------------------
    % motifInfo 每行：
    %   e, a, b, m_e, newStart, newEnd
    %
    % 第 t 个 cd 单元：
    %   c = newStart + 2*(t-1)
    %   d = newStart + 2*(t-1) + 1
    %
    % 原 cd 单元边：
    %   a-c, a-d, b-c, b-d, c-d
    %
    % 转换后 162345 motif：
    %   1 = a
    %   2 = c
    %   3 = 新增节点 p3
    %   4 = 新增节点 p4
    %   5 = d
    %   6 = b
    %
    % 新边：
    %   a-c
    %   c-p3
    %   p3-b
    %   a-p4
    %   c-d
    %   p4-d
    %   d-b
    %   c-p4
    %   c-b
    % ------------------------------------------------------------

    E0 = size(motifInfo, 1);

    % 枚举所有 cd 单元
    % 每行：
    %   e, t, a, b, c, d
    cdUnits = zeros(sum(motifInfo(:,4)), 6);

    ptr = 0;

    for e = 1:E0

        a = motifInfo(e,2);
        b = motifInfo(e,3);
        m = motifInfo(e,4);
        newStart = motifInfo(e,5);

        for t = 1:m

            c = newStart + 2*(t-1);
            d = newStart + 2*(t-1) + 1;

            ptr = ptr + 1;
            cdUnits(ptr,:) = [e, t, a, b, c, d];
        end
    end

    cdUnits = cdUnits(1:ptr, :);

    totalCdUnits = size(cdUnits, 1);
    numConvertTarget = round(convertFrac * totalCdUnits);

    if numConvertTarget <= 0
        edgesOut = edgesIn;
        Nout = Nin;

        info.totalCdUnits = totalCdUnits;
        info.numConvertTarget = 0;
        info.numConverted = 0;
        info.convertedUnits = zeros(0,8);

        return;
    end

    idx = randperm(totalCdUnits, numConvertTarget);
    unitsToConvert = cdUnits(idx, :);

    % 用 sparse 邻接矩阵方便删边加边
    A = sparse(edgesIn(:,1), edgesIn(:,2), true, Nin + 2*numConvertTarget, Nin + 2*numConvertTarget);
    A = A | A';

    nodePtr = Nin;
    numConverted = 0;

    % convertedUnits 每行：
    %   e, t, a, b, c, d, p3, p4
    convertedUnits = zeros(numConvertTarget, 8);

    for ii = 1:numConvertTarget

        e = unitsToConvert(ii,1);
        t = unitsToConvert(ii,2);
        a = unitsToConvert(ii,3);
        b = unitsToConvert(ii,4);
        c = unitsToConvert(ii,5);
        d = unitsToConvert(ii,6);

        % 检查原 cd 单元的 5 条边是否存在
        oldEdgesExist = ...
            A(a,c) && A(a,d) && A(b,c) && A(b,d) && A(c,d);

        if ~oldEdgesExist
            % 如果该单元不完整，跳过
            continue;
        end

        % 新增两个节点，对应 motif 中的 3 和 4
        p3 = nodePtr + 1;
        p4 = nodePtr + 2;
        nodePtr = nodePtr + 2;

        % --------------------------------------------------------
        % 删除旧 cd 单元 5 条边
        % --------------------------------------------------------

        A(a,c) = false; A(c,a) = false;
        A(a,d) = false; A(d,a) = false;
        A(b,c) = false; A(c,b) = false;
        A(b,d) = false; A(d,b) = false;
        A(c,d) = false; A(d,c) = false;

        % --------------------------------------------------------
        % 添加新的 162345 motif 9 条边
        %
        % 映射：
        %   1 = a
        %   2 = c
        %   3 = p3
        %   4 = p4
        %   5 = d
        %   6 = b
        %
        % 用户给定边：
        %   1-2
        %   2-3
        %   3-6
        %   1-4
        %   2-5
        %   4-5
        %   5-6
        %   2-4
        %   2-6
        % --------------------------------------------------------

        newEdges = [
            a,  c;
            c,  p3;
            p3, b;
            a,  p4;
            c,  d;
            p4, d;
            d,  b;
            c,  p4;
            c,  b
        ];

        for rr = 1:size(newEdges,1)
            u = newEdges(rr,1);
            v = newEdges(rr,2);

            if u == v
                error('转换产生自环。');
            end

            A(u,v) = true;
            A(v,u) = true;
        end

        numConverted = numConverted + 1;
        convertedUnits(numConverted,:) = [e, t, a, b, c, d, p3, p4];
    end

    convertedUnits = convertedUnits(1:numConverted, :);

    Nout = nodePtr;

    % 如果有跳过的转换，矩阵中后面预留节点没有用到，需要截断
    A = A(1:Nout, 1:Nout);

    [ii, jj] = find(triu(A, 1));
    edgesOut = [ii, jj];

    info.totalCdUnits = totalCdUnits;
    info.numConvertTarget = numConvertTarget;
    info.numConverted = numConverted;
    info.convertedUnits = convertedUnits;

    fprintf('\n===== cd -> 162345 转换统计 =====\n');
    fprintf('cd 单元总数 = %d\n', totalCdUnits);
    fprintf('目标转换数 = %d\n', numConvertTarget);
    fprintf('实际转换数 = %d\n', numConverted);
    fprintf('转换比例 = %.6f\n', numConverted / totalCdUnits);
    fprintf('新增节点数 = %d\n', 2*numConverted);
    fprintf('理论边数净增加 = %d\n', 4*numConverted);
end

%% ============================================================
%% 局部函数 3：打印度统计
%% ============================================================

function print_degree_stats(deg, N0, tagName)

    origDeg = deg(1:N0);
    newDeg = deg(N0+1:end);

    fprintf('%s 全图平均度 = %.6f\n', tagName, mean(deg));
    fprintf('%s 全图最小度 = %d\n', tagName, min(deg));
    fprintf('%s 全图最大度 = %d\n', tagName, max(deg));
    fprintf('%s 全图度唯一值数量 = %d\n', tagName, numel(unique(deg)));

    fprintf('%s 原始节点平均度 = %.6f\n', tagName, mean(origDeg));
    fprintf('%s 原始节点最小度 = %d\n', tagName, min(origDeg));
    fprintf('%s 原始节点最大度 = %d\n', tagName, max(origDeg));
    fprintf('%s 原始节点度唯一值数量 = %d\n', tagName, numel(unique(origDeg)));

    fprintf('%s 新增节点平均度 = %.6f\n', tagName, mean(newDeg));
    fprintf('%s 新增节点最小度 = %d\n', tagName, min(newDeg));
    fprintf('%s 新增节点最大度 = %d\n', tagName, max(newDeg));
    fprintf('%s 新增节点度唯一值数量 = %d\n', tagName, numel(unique(newDeg)));

    fprintf('%s 新增节点度唯一值：\n', tagName);
    disp(unique(newDeg).');
end
