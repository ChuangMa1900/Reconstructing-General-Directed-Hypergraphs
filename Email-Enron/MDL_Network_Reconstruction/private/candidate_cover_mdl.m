function [L,CE_earch] = candidate_cover_mdl(CT,DIM,N)
%CANDIDATE_COVER_MDL % 基于最小候选覆盖计算编码表在全部事务上的 MDL 描述长度
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   根据当前定向候选矩阵 CT 构造完整编码表。对于 DIM 中的每个
%   事务，求解能够精确表示该事务的最少编码项数量，并据此计算
%   模型编码长度、数据编码长度和总描述长度。
%
% 输入：
%   CT        : N × q 定向候选矩阵
%               每一列表示一个候选有向边或有向超边，元素含义为：
%
%                    1 表示源端节点；
%                   -1 表示目标端节点；
%                    0 表示节点不属于该候选。
%
%               假定 CT 中的非基础候选均同时包含源端节点和
%               目标端节点，因此候选阶数不小于 2。
%
%   DIM       : 2N × T 定向交互计数矩阵
%               每一列表示一个时刻的低分辨率定向交互事务。
%
%               前 N 行表示源端节点的出现次数；
%               后 N 行表示目标端节点的出现次数。
%
%               DIM 中的元素应为非负整数。
%
%   N         : 节点总数
%
% 输出：
%   L         : 当前编码表在全部事务上的总描述长度
%
%   CE_earch  : 1 × T 向量
%               CE_earch(i) 表示当前编码表下第 i 个事务所需的
%               最少编码项数量

A = sparse([CT > 0; CT < 0]);% 将定向候选矩阵转换为正负分块关联矩阵
A0 = speye(2*N);% 构造源端和目标端的基础项集
A = [A,A0];    % 构造由非基础候选和基础编码项组成的完整编码表
[~,T] = size(DIM);% 获取事务数量
CE_sum = 0;% 统计编码全部事务所需的最少编码项总数
CE_earch=zeros(1,T);% 记录每个事务所需的最少编码项数量
options = optimoptions('intlinprog','Display','off');% 创建整数规划求解选项，并在事务循环中重复使用
for i = 1:T
    Y = DIM(:,i);  % 提取第 i 个事务的定向交互计数向量
    [~,min_sum,~] = solve_min_nonnegative_integer(A,Y, options); % 求解 A*X=Y 下编码项数量最少的非负整数解
    CE_earch(i)=min_sum; %保存第 i 个事务的最少编码项数量
    CE_sum = CE_sum + min_sum;% 累加当前事务所需的最少编码项数量
end
%% 计算模型编码长度
E_num = size(A,2);% 编码表中的编码项总数
CT_L = sum(abs(CT),1);% 各非基础候选的交互阶数
% 模型编码
L1_1 = (2*log2(N+1)+1)*2*N; % 2N 个基础编码项的编码长度
L1_2 = sum((CT_L+1)*log2(N+1)+ log2(2.^CT_L-2));  % 所有非基础候选的编码长度
L1 = L1_1 + L1_2;
% 数据编码
L2 = (T+CE_sum)*log2(E_num+1);% T 个事务边界和 CE_sum 个编码项索引的编码长度
% 总描述长度
L = L1 + L2;
end