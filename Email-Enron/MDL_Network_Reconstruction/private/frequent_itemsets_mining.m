function [A,support,items] = frequent_itemsets_mining(X,minsup,maxOrder)
%FREQUENT_ITEMSETS_MINING 使用 Apriori 算法挖掘频繁项集
%  Copyright:该算法 Chuang Ma 提供思路的基础上由AI完成，因为频繁项集挖掘是一个成熟问题
% 功能：
%   从 item--transaction 关联矩阵 X 中挖掘一阶至 maxOrder 阶
%   的全部频繁项集。
%
%   本函数为自包含实现，内部包括：
%       1) 一阶频繁项集统计；
%       2) 分块计算二阶共现支持度；
%       3) 三阶及以上 Apriori 连接与子集剪枝；
%       4) 分批计算高阶候选支持度；
%       5) 项集编号矩阵到稀疏关联矩阵的转换。
%
%   因此，只需保留并调用本文件，不再依赖外部
%   apriori_generate_candidates.m 或 items_to_matrix.m。
%
% 输入：
%   X        : N × M item--transaction 关联矩阵
%              每一行表示一个 item，每一列表示一个 transaction。
%              所有正的非零元素均视为“该 item 在该事务中出现”，
%              函数内部会将 X 转换为稀疏二值矩阵。
%
%   minsup   : 最小支持度阈值
%              0 < minsup < 1 时，表示最小支持度比例；
%              minsup >= 1 时，表示最小支持次数。
%              若传入非整数支持次数，则向上取整。
%
%   maxOrder : 最高频繁项集阶数
%              maxOrder = 0 时表示不限制最高阶，实际最高阶不超过 N；
%              maxOrder >= 1 时，仅挖掘至指定阶数。
%
% 输出：
%   A        : N × L 稀疏二值关联矩阵
%              每一列表示一个频繁项集。
%
%   support  : 1 × L 行向量
%              support(j) 为 A 第 j 列对应频繁项集的支持次数。
%
%   items    : 1 × maxOrder 元胞数组
%              items{k} 为全部 k 阶频繁项集，每一行表示一个项集。
%              若某一阶不存在频繁项集，则 items{k} 为 0 × k 矩阵。
%
% 正确性前提：
%   1) X 中的元素应为有限非负数；
%   2) item 由 X 的行编号 1,...,N 唯一标识；
%   3) minsup 为正的有限标量；
%   4) maxOrder 为非负整数。
%
% 说明：
%   输出 support 始终为支持次数，而不是支持比例。

%% 输入检查与标准化

if ~(isnumeric(X) || islogical(X)) || ndims(X) ~= 2
    error('X 必须为二维数值矩阵或逻辑矩阵。');
end

xValue = nonzeros(X);
if any(~isfinite(xValue)) || any(xValue < 0)
    error('X 中的元素必须为有限非负数。');
end

if ~isscalar(minsup) || ~isfinite(minsup) || minsup <= 0
    error('minsup 必须为正的有限标量。');
end

if ~isscalar(maxOrder) || ~isfinite(maxOrder) || ...
        maxOrder < 0 || maxOrder ~= floor(maxOrder)
    error('maxOrder 必须为非负整数。');
end

% 频繁项集仅依赖 item 是否在事务中出现，因此转为稀疏二值矩阵
X = spones(sparse(X));

% item 数量和事务数量
[N,M] = size(X);

% maxOrder=0 表示不限制最高阶
if maxOrder == 0
    maxOrder = N;
else
    maxOrder = min(maxOrder,N);
end

% 空 item 集、空事务集或无有效阶数时直接返回
if N == 0 || M == 0 || maxOrder == 0
    A = sparse(N,0);
    support = zeros(1,0);
    items = cell(1,maxOrder);
    for k = 1:maxOrder
        items{k} = zeros(0,k);
    end
    return;
end

% 将支持度阈值转换为支持次数
if minsup < 1
    minsupCount = ceil(minsup*M);
else
    minsupCount = ceil(minsup);
end

% 控制矩阵乘法中间结果的目标最大元素数
% 该参数仅影响内存峰值和速度，不影响计算结果
maxIntermediateElements = 5e6;

%% 初始化分阶结果

A_order = cell(1,maxOrder);
support_order = cell(1,maxOrder);
items = cell(1,maxOrder);

for k = 1:maxOrder
    A_order{k} = sparse(N,0);
    support_order{k} = zeros(1,0);
    items{k} = zeros(0,k);
end

%% 一阶频繁项集

% 每个 item 出现的事务数量
support_1_all = full(sum(X,2));

% 满足最小支持次数的一阶 item
item_1 = find(support_1_all >= minsupCount);
numItem1 = numel(item_1);

% 一阶频繁项集关联矩阵
A_1 = sparse( ...
    item_1, ...
    (1:numItem1).', ...
    ones(numItem1,1), ...
    N,numItem1);

% 一阶频繁项集支持次数
support_1 = support_1_all(item_1).';

% 保存一阶结果
A_order{1} = A_1;
support_order{1} = support_1;
items{1} = item_1;

% 一阶频繁 item 不足两个时，不可能存在更高阶频繁项集
if maxOrder == 1 || numItem1 < 2
    A = [A_order{:}];
    support = [support_order{:}];
    return;
end

%% 二阶频繁项集

% 仅保留一阶频繁 item 对应的事务行
X_2 = X(item_1,:);
numFreqItems = numItem1;

% 分块行数，使每个共现矩阵分块的元素数不超过目标规模
pairBlockSize = max( ...
    1, ...
    min( ...
        numFreqItems, ...
        floor(maxIntermediateElements/max(numFreqItems,1))));

numPairBlocks = ceil(numFreqItems/pairBlockSize);

pairRowCell = cell(numPairBlocks,1);
pairColCell = cell(numPairBlocks,1);
pairSupportCell = cell(numPairBlocks,1);

for block = 1:numPairBlocks

    rowStart = (block-1)*pairBlockSize+1;
    rowEnd = min(block*pairBlockSize,numFreqItems);
    globalRows = (rowStart:rowEnd).';

    % 当前行块与全部一阶频繁 item 的共现次数
    S_block = X_2(globalRows,:)*X_2.';

    % 提取当前分块中的非零共现关系
    [localRow,colId,value] = find(S_block);
    globalRow = globalRows(localRow);

    % 只保留下三角中的频繁二阶项集
    % globalRow>colId 保证每个无序 item 对仅保留一次
    keep = globalRow > colId & value >= minsupCount;

    pairRowCell{block} = globalRow(keep);
    pairColCell{block} = colId(keep);
    pairSupportCell{block} = value(keep);
end

% 汇总二阶频繁项集
pairRow = vertcat(pairRowCell{:});
pairCol = vertcat(pairColCell{:});
pairSupport = vertcat(pairSupportCell{:});

if isempty(pairRow)
    items_2 = zeros(0,2);
    support_2 = zeros(1,0);
else
    % 恢复与 find(tril(S2,-1)) 一致的列优先顺序：先列、后行
    pairData = sortrows([pairCol,pairRow,pairSupport],[1,2]);
    pairCol = pairData(:,1);
    pairRow = pairData(:,2);
    pairSupport = pairData(:,3);

    % 保持原实现的二阶 item 排列方式
    items_2 = [item_1(pairRow),item_1(pairCol)];
    support_2 = pairSupport.';
end

A_2 = local_items_to_matrix(items_2,N);

A_order{2} = A_2;
support_order{2} = support_2;
items{2} = items_2;

% 不需要更高阶，或不存在二阶频繁项集时停止
if maxOrder == 2 || isempty(items_2)
    A = [A_order{:}];
    support = [support_order{:}];
    return;
end

%% 三阶及以上频繁项集

for k = 3:maxOrder

    % 上一阶频繁项集
    prevFreq = items{k-1};

    % 上一阶为空时，根据 Apriori 反单调性，更高阶也必为空
    if isempty(prevFreq)
        break;
    end

    % 使用标准 Apriori 连接与子集剪枝生成当前阶候选
    Ck = local_apriori_generate_candidates(prevFreq,k);

    % 当前阶没有候选时停止
    if isempty(Ck)
        break;
    end

    numCandidates = size(Ck,1);
    support_k_all = zeros(1,numCandidates);

    % 控制“候选数 × 事务数”中间矩阵的规模
    candidateBatchSize = max( ...
        1, ...
        min( ...
            numCandidates, ...
            floor(maxIntermediateElements/max(M,1))));

    % 分批计算候选支持次数
    for batchStart = 1:candidateBatchSize:numCandidates

        batchEnd = min( ...
            batchStart+candidateBatchSize-1, ...
            numCandidates);

        batchId = batchStart:batchEnd;

        % 当前批候选的稀疏关联矩阵
        C_batch_A = local_items_to_matrix(Ck(batchId,:),N);

        % G(c,t) 表示候选 c 中有多少个 item 出现在事务 t 中
        G = C_batch_A.'*X;

        % G(c,t)=k 表示该 k 阶候选的全部 item 均出现在事务 t
        support_k_all(batchId) = full(sum(G == k,2)).';
    end

    % 保留满足最小支持次数的当前阶候选
    id_k = find(support_k_all >= minsupCount);
    items_k = Ck(id_k,:);
    support_k = support_k_all(id_k);
    A_k = local_items_to_matrix(items_k,N);

    A_order{k} = A_k;
    support_order{k} = support_k;
    items{k} = items_k;

    % 当前阶没有频繁项集时，更高阶也不可能频繁
    if isempty(items_k)
        break;
    end
end

%% 汇总全部阶数结果

A = [A_order{:}];
support = [support_order{:}];
disp('频繁项集求解完成')

end


function Ck = local_apriori_generate_candidates(prevFreq,k)
%LOCAL_APRIORI_GENERATE_CANDIDATES
% 由全部 k-1 阶频繁项集生成 k 阶 Apriori 候选项集

%% 标准化上一阶频繁项集

% 每个项集内部升序排列，并去除重复项集
prevFreq = unique(sort(prevFreq,2),'rows');
numPrev = size(prevFreq,1);

% 上一阶频繁项集不足两个时无法连接
if numPrev < 2
    Ck = zeros(0,k);
    return;
end

%% 按连接前缀分组

prefixLength = k-2;
prefixes = prevFreq(:,1:prefixLength);

% prevFreq 已按字典序排列，相同前缀的项集连续出现
newGroupFlag = [true;any(diff(prefixes,1,1)~=0,2)];
groupStart = find(newGroupFlag);
groupEnd = [groupStart(2:end)-1;numPrev];
groupCounts = groupEnd-groupStart+1;

% 每个含 g 个项集的前缀组产生 g*(g-1)/2 个连接候选
numCandidates = sum(groupCounts.*(groupCounts-1)/2);

if numCandidates == 0
    Ck = zeros(0,k);
    return;
end

Ck = zeros(numCandidates,k);
candidatePos = 1;

%% Apriori 连接

for group = 1:numel(groupStart)

    rowStart = groupStart(group);
    rowEnd = groupEnd(group);
    numGroupItems = rowEnd-rowStart+1;

    if numGroupItems < 2
        continue;
    end

    prefix = prevFreq(rowStart,1:prefixLength);
    lastItems = prevFreq(rowStart:rowEnd,end);

    % 在同一前缀组内两两组合不同的最后一个 item
    for i = 1:numGroupItems-1

        numNew = numGroupItems-i;
        newIds = candidatePos:candidatePos+numNew-1;

        Ck(newIds,1:prefixLength) = repmat(prefix,numNew,1);
        Ck(newIds,prefixLength+1) = lastItems(i);
        Ck(newIds,prefixLength+2) = lastItems(i+1:end);

        candidatePos = candidatePos+numNew;
    end
end

% 保留实际生成的候选
Ck = Ck(1:candidatePos-1,:);

%% Apriori 子集剪枝

% 对候选 [prefix,a,b]：
%   删除最后一个 item 得到父项集 [prefix,a]；
%   删除倒数第二个 item 得到父项集 [prefix,b]。
% 这两个父项集必然属于 prevFreq，因此只需检查其余 k-2 个子集。
keepFlag = true(size(Ck,1),1);

for deletedPosition = 1:k-2

    activeId = find(keepFlag);

    if isempty(activeId)
        break;
    end

    subsetColumns = [ ...
        1:deletedPosition-1, ...
        deletedPosition+1:k];

    candidateSubsets = Ck(activeId,subsetColumns);

    keepFlag(activeId) = ismember( ...
        candidateSubsets,prevFreq,'rows');
end

Ck = Ck(keepFlag,:);

end


function A = local_items_to_matrix(items,N)
%LOCAL_ITEMS_TO_MATRIX
% 将每行一个项集的编号矩阵转换为 N × 项集数的稀疏二值关联矩阵

if isempty(items)
    A = sparse(N,0);
    return;
end

numItemsets = size(items,1);
itemsetOrder = size(items,2);

% items(:) 按列展开，因此项集列编号也按相同次序重复
columnId = repmat((1:numItemsets).',itemsetOrder,1);

A = sparse( ...
    items(:), ...
    columnId, ...
    ones(numItemsets*itemsetOrder,1), ...
    N,numItemsets);

% 若输入项集中意外存在重复 item，则仍将关联值统一为 1
A = spones(A);

end
