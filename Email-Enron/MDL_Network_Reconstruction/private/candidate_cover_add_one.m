function [CT,CE_earch] = candidate_cover_add_one(CT,CT_CE_earch,CT1,DIM,N)
%CANDIDATE_COVER_ADD_ONE
% 在当前候选编码表 CT 中加入新候选 CT1，并增量更新各事务的
% 最少编码项数量
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   将新候选 CT1 加入当前候选编码表 CT。由于只有完整包含 CT1
%   所有源端和目标端位置的事务才可能使用该候选，因此仅重新求解
%   这些可能受影响事务的最小候选覆盖问题，其余事务直接沿用原有
%   的最少编码项数量。
%
% 输入：
%   CT           : N × q 当前定向候选矩阵
%                  每一列表示一个已经保留的有向边或有向超边
%
%   CT_CE_earch  : 1 × T 向量
%                  CT_CE_earch(t) 表示当前 CT 下第 t 个事务所需的
%                  最少编码项数量
%
%   CT1          : N × 1 新加入的定向候选
%                  元素取值为 -1、0 或 1
%
%   DIM          : 2N × T 定向交互计数矩阵
%                  前 N 行表示源端节点出现次数
%                  后 N 行表示目标端节点出现次数
%
%   N            : 节点总数
%
% 输出：
%   CT           : N × (q+1) 加入 CT1 后的定向候选矩阵
%
%   CE_earch     : 1 × T 向量
%                  CE_earch(t) 表示加入 CT1 后第 t 个事务所需的
%                  最少编码项数量

% 转换为稀疏矩阵
CT=[CT,CT1];% 将新候选加入当前候选编码表
CT = sparse(CT); % 将候选矩阵和事务矩阵转换为稀疏矩阵
DIM = sparse(DIM);
A = sparse([CT > 0; CT < 0]);% 将定向候选矩阵转换为正负分块关联矩阵
A0 = speye(2*N);% 构造源端和目标端的基础项集
A = [A0,A];% 完整编码表
CE_earch=CT_CE_earch;% 默认所有事务的最优编码项数量保持不变
%% 找出可能受新候选影响的事务
aa=DIM-A(:,end); % 将每个事务减去新候选的分块关联向量,若事务未完整包含新候选，则对应位置会产生负值
aa(aa>0)=0;      % 将非负差值统一置零，仅保留未覆盖位置产生的负值
id=find(sum(aa,1)==0); % 差值列和为零表示该事务完整包含新候选的全部位置
options = optimoptions('intlinprog','Display','off');% 创建整数规划求解选项，并在当前事务循环中重复使用
%% 重新求解可能受新候选影响的事务
for i = 1:length(id)
    Y = DIM(:,id(i));  % 提取第 id(i) 个事务的定向交互计数向量
    [~,min_sum,~] = solve_min_nonnegative_integer(A,Y,options); % 求解加入新候选后的最小非负整数覆盖
    CE_earch(id(i)) =  min_sum; % 更新第 id(i) 个事务的最少编码项数量
end
end