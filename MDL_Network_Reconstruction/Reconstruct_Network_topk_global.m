function [CT,CT_Order,E_Order] = Reconstruct_Network_topk_global(S,N,maxOrder,minsup,M)
%RECONSTRUCT_NETWORK_TOPK_GLOBAL
% 基于全局频率 Top-K 的定向网络重构
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   首先从低分辨率定向交互序列中生成全部频繁定向候选，然后将
%   所有阶数的候选放在一起，根据支持次数进行全局排序。
%
%   全局目标候选数量为真实各阶边数之和：
%
%       K = sum(M)
%
%   选择支持次数最高的前 K 个候选。若第 K 名候选的支持次数
%   与后续候选并列，则保留所有具有相同支持次数的候选。因此，
%   最终选择数量可能大于 K。
%
% 输入：
%   S        : 低分辨率定向交互序列
%
%   N        : 节点总数
%
%   maxOrder : 频繁项集挖掘考虑的最高交互阶数
%
%   minsup   : 最小支持度阈值
%
%   M        : 1 × (maxOrder-1) 真实各阶边数向量
%
%              M(1) 表示真实二阶边数；
%              M(2) 表示真实三阶边数；
%              ...
%              M(k-1) 表示真实 k 阶边数。
%
% 输出：
%   CT       : N × q 最终选择的定向候选关联矩阵
%
%   CT_Order : 按交互阶数分组的定向候选关联矩阵
%
%   E_Order  : 按交互阶数分组的有向边或有向超边表示


%% 生成定向交互计数矩阵
[C_source,C_target] = Gener_Data_From_Directed_Interaction(S,N);% C_source 和 C_target 均为 N × T 稀疏计数矩阵
DIM = [C_source;C_target];% 构造 2N × T 定向交互计数矩阵,前 N 行为源端计数，后 N 行为目标端计数

% 频繁项集挖掘只考虑节点是否出现，因此先将计数矩阵二值化
[C,support,~,~] = frequent_to_directed_candidate(spones(DIM),minsup,maxOrder);% 频繁项集挖掘只考虑节点是否出现，因此先将计数矩阵二值化

%% 全局 Top-K 选择
K = sum(M);% 真实网络中的总边数
numCandidates = size(C,2);% 频繁候选总数
if K == 0 || numCandidates == 0 
    CT = sparse(N,0); % 真实边数为零或没有频繁候选时，返回 N × 0 稀疏矩阵
elseif K >= numCandidates   
    CT = C; % 候选数不超过真实边数时，保留全部频繁候选

else
    supportSorted = sort(support,'descend');% 按照支持次数降序排列
    supportThreshold = supportSorted(K);% 第 K 名候选的支持次数作为选择阈值
    CT = C(:,support >= supportThreshold);% 保留所有支持次数不低于阈值的候选,若第 K 名处存在并列，则将全部并列候选保留
end
[CT_Order,E_Order] = directed_incidence_to_order_groups(CT);%% 按实际交互阶数整理结果
end