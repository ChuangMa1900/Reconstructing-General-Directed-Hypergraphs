function [CT,CT_Order,E_Order] = Reconstruct_Network_topk_by_order(S,N,maxOrder,minsup,M)
%RECONSTRUCT_NETWORK_TOPK_BY_ORDER
% 基于逐阶支持度 Top-K 的定向网络重构
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   根据低分辨率定向交互序列 S 生成频繁候选有向边和有向超边，
%   并在每个交互阶数内部独立执行支持度 Top-K 选择。
%
%   对于 k 阶候选，以真实 k 阶边数 M(k-1) 作为目标数量，从该阶
%   候选中选择支持次数最高的候选。
%
%   若第 M(k-1) 名候选与后续候选的支持次数相同，则保留该支持
%   次数下的全部并列候选。因此，某一阶最终选择的候选数量可能
%   大于对应的真实边数。
%
% 输入：
%   S           : 1 × T 或 T × 1 元胞数组
%                 S{t} 表示第 t 个时刻的低分辨率定向交互记录。
%
%                 S{t} 中：
%                     正整数表示源端节点编号；
%                     负整数表示目标端节点编号；
%                     重复编号表示节点在当前时刻以相应角色参与
%                     了多次交互。
%
%   N           : 节点总数
%
%   maxOrder    : 频繁项集挖掘考虑的最高交互阶数
%                 应为不小于 2 的整数。
%
%   minsup      : 最小支持度阈值
%
%                 0 < minsup < 1 时表示最小支持度比例；
%                 minsup >= 1 时表示最小支持次数。
%
%   M           : 1 × (maxOrder-1) 真实各阶边数向量
%
%                 M(1) 表示真实二阶边数；
%                 M(2) 表示真实三阶边数；
%                 ...
%                 M(k-1) 表示真实 k 阶边数。
%
% 输出：
%   CT          : N × q 最终选择的定向候选关联矩阵
%
%                 每一列表示一条有向边或有向超边：
%
%                      1 表示源端节点；
%                     -1 表示目标端节点；
%                      0 表示节点不属于该候选。
%
%   CT_Order    : 按实际交互阶数分组的候选关联矩阵元胞数组
%
%                 CT_Order{k-1} 保存最终选择的全部 k 阶候选。
%
%   E_Order     : 按实际交互阶数分组的有向边表示元胞数组
%
%                 E_Order{k-1} 保存最终选择的全部 k 阶有向边
%                 或有向超边，每一行表示一条定向交互。

% M 应包含二阶至 maxOrder 阶的真实边数
if numel(M) ~= maxOrder-1
    error(['M 的元素数量必须等于 maxOrder-1，即分别给出二阶至 ', ...
           'maxOrder 阶的真实边数。']);
end

%% 生成定向交互计数矩阵
[C_source,C_target] = Gener_Data_From_Directed_Interaction(S,N);% C_source 和 C_target 均为 N × T 稀疏计数矩阵
DIM = [C_source;C_target];% 构造 2N × T 定向交互计数矩阵,前 N 行为源端节点计数，后 N 行为目标端节点计数

%% 生成分阶定向候选矩阵

% 频繁项集挖掘只考虑节点是否出现，因此使用 spones 将计数矩阵
% 转换为二值事务矩阵
%
% C_order{i} 保存 i+1 阶定向候选
% support_order{i} 保存这些候选对应的支持次数
[~,~,C_order,support_order] =frequent_to_directed_candidate(spones(DIM),minsup,maxOrder);
%% 对不同阶数分别执行 Top-K 选择
% 初始化最终候选关联矩阵
CT = sparse(N,0);
for i = 1:numel(M)
    C_i = C_order{i};% 当前单元对应 i+1 阶候选
    support_i = support_order{i}; % 当前阶候选对应的支持次数，统一转换为行向量
    K = M(i); % 当前阶真实边数
    numCandidates = size(C_i,2);  % 当前阶频繁候选数量
    if K == 0 || numCandidates == 0
        CT_i = sparse(N,0);  % 当前阶真实边数为零或没有频繁候选时，不选择候选
    elseif K >= numCandidates
        CT_i = C_i;% 当前阶候选数量不超过真实边数时，保留该阶全部候选
    else
        supportSorted = sort(support_i,'descend'); % 将当前阶候选的支持次数按照降序排列
        supportThreshold = supportSorted(K);% 当前阶第 K 名候选的支持次数作为选择阈值
        CT_i = C_i(:,support_i >= supportThreshold);% 保留所有支持次数不低于阈值的当前阶候选,若第 K 名处存在支持次数并列，则将全部并列候选保留，因此最终选择数量可能大于 K
    end

    % 将当前阶选择结果加入最终候选矩阵
    CT = [CT,CT_i]; %#ok<AGROW>
end

%% 按实际交互阶数整理最终结果
[CT_Order,E_Order] =directed_incidence_to_order_groups(CT);% 将最终候选矩阵按照交互阶数分组，并转换为有向边或有向超边形式

end