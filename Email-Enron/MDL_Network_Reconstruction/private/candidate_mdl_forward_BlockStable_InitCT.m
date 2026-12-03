function [CT,L0,CE_current] = candidate_mdl_forward_BlockStable_InitCT(CT,C,DIM,N,blockFactor,k_max)
%CANDIDATE_MDL_FORWARD_BLOCKSTABLE_INITCT
% 基于给定初始编码表的 MDL 正向顺序候选选择
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   从初始编码表 CT 出发，按照候选矩阵 C 的列顺序逐个检查
%   候选有向边或有向超边。
%
%   对于每个候选，只有同时满足以下条件时才将其加入编码表：
%
%       1) 加入候选后，全量数据上的总描述长度严格下降；
%
%       2) 若数据能够划分为至少两个数据块，则加入候选后还必须
%          在严格超过一半的数据块中降低描述长度。
%
% 加速机制：
%   1) 初始化时只调用一次 candidate_cover_mdl，得到当前编码表
%      在全量数据上的描述长度及各事务的最少编码项数量；
%
%   2) 测试新候选时调用 candidate_cover_add_one，仅重新求解
%      可能受新候选影响的事务；
%
%   3) 每个候选的事务覆盖结果只计算一次，各数据块直接使用
%      CE_new 中对应事务的结果计算块描述长度；
%
%   4) 候选被接受后，直接复用已经计算得到的 CE_new 和各块
%      描述长度，不重新求解整数规划；
%
%   5) 若连续 k_max 个候选未被接受，则停止当前候选矩阵的
%      正向选择。
%
% 输入：
%   CT          : N × q0 初始定向候选关联矩阵
%                 每一列表示一个已经保留的有向边或有向超边
%
%   C           : N × L 待筛选定向候选关联矩阵
%                 候选按照列顺序依次处理
%
%   DIM         : 2N × T 定向交互计数矩阵
%                 前 N 行表示源端节点出现次数
%                 后 N 行表示目标端节点出现次数
%
%   N           : 节点总数
%
%   blockFactor : 分块长度系数
%                 每个数据块的目标长度为 blockFactor*N
%
%   k_max       : 最大连续拒绝候选数量
%                 若连续 k_max 个候选均未加入 CT，则停止当前
%                 候选矩阵的正向选择
%
% 输出：
%   CT          : N × q 更新后的定向候选关联矩阵
%
%   L0          : 最终编码表在全量数据上的总描述长度
%
%   CE_current  : 1 × T 向量
%                 CE_current(t) 表示最终编码表下第 t 个事务所需的
%                 最少编码项数量

%min_CL=500;
%CT=sparse(N,0);
%正向加入
% 将候选矩阵和事务矩阵转换为稀疏矩阵
C = sparse(C);
DIM = sparse(DIM);
%% 初始化
C0 = C;          % 保存待处理候选矩阵
T = size(DIM,2); % 获取定向交互数据的事务数量
% 计算当前编码表的全量描述长度，并保存每个事务的最少编码项数
%
% CE_current(t) 表示当前 CT 下，第 t 个事务所需的最少编码项数量
[L0,CE_current] = candidate_cover_mdl(CT,DIM,N);%计算当前编码表的全量描述长度，并保存每个事务的最少编码项数

%% 构造分块
blockIdx = make_blocks_by_N(T,N,blockFactor);% 按照 blockFactor*N 的块长度划分事务序列
numBlocks = length(blockIdx);% 获取数据块数量

%% 计算初始模型在各数据块上的描述长度
if numBlocks >= 2
    % 记录当前模型在每个数据块上的描述长度
    L0_blocks = zeros(1,numBlocks);
    for b = 1:numBlocks
        idx = blockIdx{b};% 获取第 b 个数据块对应的事务编号
        L0_blocks(b) = candidate_mdl_from_cover(CT,CE_current(idx),N); % 直接使用全量计算得到的事务覆盖数计算当前数据块的 MDL
    end   
    majority_thr = numBlocks/2; % 严格多数数据块判断阈值
else
    % 只有一个数据块时不启用分块稳定性
    L0_blocks = [];
    majority_thr = [];
end
kk=0;% 连续未接受候选数量
%% 按列顺序执行正向候选选择
for i=1:size(C0,2)
    % 连续 k_max 个候选未被接受时停止
    if kk >= k_max
        break;
    end 
    valid_flag = 0;    % 每轮重新初始化候选有效性标记
    CT1 = C0(:,i); % 当前待检查候选
    [CT_new,CE_new] = candidate_cover_add_one(CT,CE_current,CT1,DIM,N); % 增量计算加入候选后的覆盖结果
    L_new_all=candidate_mdl_from_cover(CT_new,CE_new,N);  % 计算加入当前候选后的全量描述长度

    % 条件 1：必须降低全量描述长度
    if L_new_all >= L0 % 当前候选无效，继续检查下一个候选
        kk=kk+1;  % 当前候选未被接受
        continue;
    end
    % 若只有一个块，则不做分块稳定性检验，直接有效
    if numBlocks == 1
        valid_flag = 1;% 全量描述长度已经下降，因此直接接受当前候选
    else 
        % 条件 2：多数数据块中也必须降低描述长度
        L_new_blocks = zeros(1,numBlocks);% 加入当前候选后，各个数据块的描述长度
        positive_blocks = 0;  % 记录描述长度下降的数据块数量
        for b = 1:numBlocks
            idx = blockIdx{b};% 获取第 b 个数据块对应的事务列编号
            L_new_blocks(b) = candidate_mdl_from_cover(CT_new,CE_new(idx),N);% 计算加入当前候选后，第 b 个数据块上的描述长度
            if L_new_blocks(b)< L0_blocks(b)% 判断当前候选是否降低第 b 个数据块的描述长度
                positive_blocks = positive_blocks + 1;
            end
        end
        if positive_blocks > majority_thr % 当前候选必须在严格多数数据块中降低描述长度
            valid_flag = 1;
        end
    end
    if  valid_flag==1 %% 接受满足条件的候选并更新当前模型
        CT = CT_new; % 将当前候选正式加入编码表
        L0=L_new_all; % 更新当前全量描述长度
        CE_current = CE_new; % 更新每个事务的最少编码项数量        
        kk = 0;% 接受候选后，连续拒绝计数清零
        if numBlocks >= 2  % 若启用了分块稳定性，则重新计算当前编码表在各块上的描述长度
            L0_blocks = L_new_blocks;
        end
    else
         kk=kk+1;% 当前候选未通过分块稳定性检验
    end
end

end

