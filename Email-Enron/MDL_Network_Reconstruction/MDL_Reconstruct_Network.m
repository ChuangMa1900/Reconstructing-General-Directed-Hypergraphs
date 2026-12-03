function [CT,L,CT_Order,E_Order] = MDL_Reconstruct_Network(S,N,maxOrder,minsup,blockFactor,k_max)
%MDL_RECONSTRUCT_NETWORK
% 基于频繁项集挖掘与最小描述长度的定向网络重构
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   根据低分辨率定向交互序列 S，重构潜在的有向边和有向超边。
%
%   本函数首先将低分辨率定向交互序列转换为源端和目标端计数矩阵，
%   再将计数矩阵二值化，用于挖掘不超过 maxOrder 阶的频繁候选。
%   随后按照候选矩阵 C 中的列顺序执行 MDL 顺序正向选择，并结合
%   分块稳定性准则判断候选是否应当加入当前编码表。
%
%   正向选择过程中，若连续 k_max 个候选均未被接受，则提前停止
%   当前候选序列中剩余候选的检查。全部候选的正向选择完成后，
%   在 candidate_mdl_selection_OrderBlockStable 中执行带永久冻结
%   机制的启发式反向删除，进一步尝试去除冗余候选。
%
%   最后，将最终候选矩阵 CT 按照实际交互阶数分组，并转换为
%   相应的有向边或有向超边表示。
%
% 输入：
%   S           : 1 × T 或 T × 1 元胞数组
%                 S{t} 表示第 t 个时刻的低分辨率定向交互记录。
%
%                 S{t} 中：
%                     正整数表示源端节点编号；
%                     负整数表示目标端节点编号；
%                     相同节点编号可以重复出现，表示该节点在当前
%                     时刻以相应角色参与了多次交互。
%
%   N           : 节点总数
%
%   maxOrder    : 频繁项集挖掘考虑的最高交互阶数
%
%                 maxOrder 应为不小于 2 的整数。
%
%                 例如：
%                     maxOrder = 4
%
%                 表示生成二阶、三阶和四阶候选有向交互。
%
%   minsup      : 最小支持度阈值
%
%                 0 < minsup < 1 时表示最小支持度比例；
%                 minsup >= 1 时表示最小支持次数。
%
%                 具体支持度计算方式由
%                 frequent_to_directed_candidate 及其调用的
%                 frequent_itemsets_mining 决定。
%
%   blockFactor : 分块长度系数
%
%                 每个数据块的目标长度为
%
%                     blockLen = blockFactor*N
%
%                 若全部事务不足以形成至少两个数据块，则不启用
%                 分块稳定性检验，只根据全量描述长度判断候选。
%
%   k_max       : 最大连续拒绝候选数量
%
%                 在按照 C 的列顺序执行正向选择时，若连续
%                 k_max 个候选均未被加入当前编码表，则停止检查
%                 C 中尚未处理的剩余候选。
%
% 输出：
%   CT          : N × q 最终重构的定向候选关联矩阵
%
%                 每一列表示一条有向边或有向超边，元素含义为：
%
%                      1 表示源端节点；
%                     -1 表示目标端节点；
%                      0 表示节点不属于该候选。
%
%   L           : 最终候选编码表在全部定向交互数据上的总描述长度
%
%   CT_Order    : 元胞数组
%
%                 CT_Order{k-1} 保存最终重构得到的全部 k 阶候选
%                 关联矩阵。
%
%                 例如：
%                     CT_Order{1} 保存二阶候选；
%                     CT_Order{2} 保存三阶候选；
%                     CT_Order{3} 保存四阶候选。
%
%                 元胞数组长度由最终候选中实际存在的最大交互
%                 阶数决定。若最终候选为空，则返回 1 × 0 元胞数组。
%
%   E_Order     : 元胞数组
%
%                 E_Order{k-1} 保存最终重构得到的全部 k 阶有向边
%                 或有向超边。每一行表示一条有向交互。
%
%                 元胞数组长度与 CT_Order 一致。
%
% 主要步骤：
%   1. 将低分辨率定向交互序列 S 转换为源端和目标端计数矩阵；
%   2. 将计数矩阵二值化，用于频繁项集挖掘；
%   3. 生成不超过 maxOrder 阶的候选有向边和有向超边；
%   4. 按照候选矩阵 C 的列顺序执行 MDL 正向选择和分块稳定性检验；
%   5. 对正向选择得到的候选执行带永久冻结机制的启发式反向删除；
%   6. 将最终候选按实际交互阶数分组，并转换为有向边形式。
%% 生成定向交互计数矩阵
[C_source,C_target] = Gener_Data_From_Directed_Interaction(S,N);%% 生成定向交互计数矩阵  C_source 和 C_target 均为 N × T 矩阵
DIM=[C_source;C_target]; % 构造 2N × T 定向交互计数矩阵, 前 N 行为源端节点计数，后 N 行为目标端节点计数

%% 生成定向候选矩阵  % 频繁项集挖掘仅关注节点是否出现，因此使用 spones 将原始计数矩阵转换为二值事务矩阵
[C,~,~,~] = frequent_to_directed_candidate(spones(DIM),minsup,maxOrder);% C_order{k} 保存对应阶数的候选有向边或有向超边

%% 执行 MDL 候选选择% 按照 C 的列顺序执行正向选择和分块稳定性检验，随后执行带永久冻结机制的启发式反向删除
[CT,L] = candidate_mdl_selection_OrderBlockStable(C,DIM,N,blockFactor,k_max);% 按候选阶数由低到高进行顺序正向选择，并应用分块稳定性准则。% 全部阶数处理完成后，再执行全局反向删除。
[CT_Order,E_Order] = directed_incidence_to_order_groups(CT);%% 将最终候选按阶数分组并转换为边形式
end