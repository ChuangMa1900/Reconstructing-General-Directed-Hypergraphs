function [CT,CE_earch] = candidate_cover_delete_one(CT,CT_CE_earch,delete_id,DIM,N)
%CANDIDATE_COVER_DELETE_ONE
% 从当前候选编码表 CT 中删除指定候选，并增量更新各事务的
% 最少编码项数量
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   从当前候选编码表 CT 中删除第 delete_id 个候选。由于只有完整
%   包含该候选全部源端和目标端位置的事务才可能使用该候选，因此
%   仅重新求解这些可能受影响事务的最小候选覆盖问题，其余事务
%   直接沿用删除前的最少编码项数量。
%
% 输入：
%   CT           : N × q 当前定向候选矩阵
%                  每一列表示一个有向边或有向超边
%
%   CT_CE_earch  : 1 × T 向量
%                  CT_CE_earch(t) 表示当前 CT 下第 t 个事务所需的
%                  最少编码项数量
%
%   delete_id    : 待删除候选在 CT 中的列编号
%
%   DIM          : 2N × T 定向交互计数矩阵
%                  前 N 行表示源端节点出现次数
%                  后 N 行表示目标端节点出现次数
%
%   N            : 节点总数
%
% 输出：
%   CT           : N × (q-1) 删除指定候选后的定向候选矩阵
%
%   CE_earch     : 1 × T 向量
%                  CE_earch(t) 表示删除指定候选后第 t 个事务所需的
%                  最少编码项数量


% 转换为稀疏矩阵
CT = sparse(CT);
DIM = sparse(DIM);% 将候选矩阵和事务矩阵转换为稀疏矩阵
CT1 = CT(:,delete_id);% 保存待删除候选

%% 找出可能受删除候选影响的事务
A_delete = sparse([CT1 > 0; CT1 < 0]);% 将待删除候选转换为 2N 维正负分块关联向量

% 只有完整包含待删除候选全部位置的事务，才可能受到删除影响
aa = DIM-A_delete;        % 将各事务减去待删除候选的分块关联向量,若事务未完整包含该候选，则对应位置会产生负值
aa(aa > 0) = 0;           % 将非负差值统一置零，仅保留未包含位置产生的负值
id = find(sum(aa,1) == 0);% 差值列和为零表示该事务完整包含待删除候选的全部位置

%% 从编码表中删除指定候选
CT(:,delete_id) = [];       % 删除指定候选
A = sparse([CT > 0; CT < 0]);% 构造删除候选后的源端—目标端分块关联矩阵
A0 = speye(2*N);% 构造分别表示各源端位置和目标端位置的 2N 个基础编码项
A = [A0,A];     % 构造删除候选后的完整编码表
CE_earch = CT_CE_earch;% 默认所有事务的最优编码项数量保持不变
options = optimoptions('intlinprog','Display','off');% 整数规划配置只创建一次

%% 重新求解可能受删除影响的事务
for i = 1:length(id)
    Y = DIM(:,id(i)); % 提取第 id(i) 个事务的定向交互计数向量 
    [~,min_sum,~] = solve_min_nonnegative_integer(A,Y,options);% 在删除候选后的编码表下重新计算最少编码项数量    
    CE_earch(id(i)) = min_sum; % 更新第 id(i) 个事务的最少编码项数量
end

end