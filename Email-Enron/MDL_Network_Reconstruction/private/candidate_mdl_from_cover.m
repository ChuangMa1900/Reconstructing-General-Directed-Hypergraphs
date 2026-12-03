function L = candidate_mdl_from_cover(CT,CE_earch,N)
%CANDIDATE_MDL_FROM_COVER
% 根据候选编码表 CT 和各事务的最少编码项数量计算 MDL
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   在各事务的最少编码项数量 CE_earch 已知的情况下，直接计算
%   当前候选编码表的模型编码长度、数据编码长度和总描述长度，
%   不再重新求解事务覆盖整数规划。
%
% 输入：
%   CT        : N × q 定向候选矩阵
%               每一列表示一个非基础候选有向边或有向超边。
%
%               假定每个候选均同时包含源端节点和目标端节点，
%               因此候选阶数不小于 2。
%
%   CE_earch  : 1 × T 向量
%               CE_earch(t) 表示当前编码表下第 t 个事务所需的
%               最少编码项数量。
%
%   N         : 节点总数
%
% 输出：
%   L         : 当前候选编码表在给定事务覆盖结果下的总描述长度


T = length(CE_earch);% 事务数量
CE_sum = sum(CE_earch);% 全部事务所需的最少编码项总数

E_num = size(CT,2)+2*N;% 编码表中的编码项总数% 包括非基础候选和 2N 个基础编码项
CT_L = sum(abs(CT),1);% 每个非基础候选的阶数

%% 模型编码
L1_1 = (2*log2(N+1)+1)*2*N; % 2N 个基础编码项的编码长度
L1_2 = sum((CT_L+1)*log2(N+1)+ log2(2.^CT_L-2));  % 非基础候选项集编码长度
L1 = L1_1 + L1_2;
%% 数据编码
L2 = (T+CE_sum)*log2(E_num+1); % T 个事务边界和 CE_sum 个编码项索引的编码长度
%% 总描述长度
L = L1+L2;
end