function [CT_Order,E_Order] = directed_incidence_to_order_groups(CT)
%DIRECTED_INCIDENCE_TO_ORDER_GROUPS
% 将有向关联矩阵按照候选阶数分组，并转换为对应的有向边形式
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   根据每个候选包含的节点数量，将定向候选关联矩阵 CT 按照
%   交互阶数分别存储，并将每个关联列转换为对应的有向边或
%   有向超边表示。
%
%   对于 k 阶候选：
%       CT_Order{k-1} 保存其定向候选关联矩阵；
%       E_Order{k-1}  保存其有向边或有向超边形式。
%
%   在有向边形式中：
%       正整数表示源端节点；
%       负整数表示目标端节点；
%       所有源端节点排列在所有目标端节点之前。
%
%   当前排序规则还会使源端节点编号按照降序排列，并使目标端
%   节点的绝对编号按照升序排列。
%
% 输入：
%   CT       : N × L 定向候选关联矩阵
%              每一列表示一条候选有向边或有向超边，元素含义为：
%
%                   1 表示节点属于源端；
%                  -1 表示节点属于目标端；
%                   0 表示节点不属于该候选。
%
%              假定每个候选至少包含一个源端节点和一个目标端
%              节点，因此候选阶数不小于 2。
%
% 输出：
%   CT_Order : 1 × (max_order-1) 元胞数组
%              CT_Order{k-1} 保存所有 k 阶候选的定向关联矩阵。
%
%              例如：
%                  CT_Order{1} 保存二阶候选；
%                  CT_Order{2} 保存三阶候选；
%                  CT_Order{3} 保存四阶候选。
%
%              若最终候选矩阵为空，则返回 1 × 0 元胞数组。
%
%   E_Order  : 1 × (max_order-1) 元胞数组
%              E_Order{k-1} 保存所有 k 阶候选的有向边或有向
%              超边形式，每一行对应一个候选。
%
%              输出元胞数组的长度由 CT 中实际存在的最大候选
%              阶数决定。

%% 处理空候选矩阵

if isempty(CT)
    CT_Order = cell(1,0);
    E_Order = cell(1,0);
    return;
end

edge_order = full(sum(abs(CT),1));% 每个候选的阶数等于该列非零元素的数量
max_order = max(edge_order);% 所有候选中的最大阶数

%% 初始化分阶存储单元  第 k 阶候选存储在第 k-1 个单元中
CT_Order = cell(1,max_order-1);
E_Order = cell(1,max_order-1);

%% 按阶数分组并转换为边形式
for order = 2:max_order
    CT_i = CT(:,edge_order == order);% 提取当前阶数的有向关联矩阵 
    CT_Order{order-1} = CT_i; % 保存当前阶数的有向关联矩阵
    num_edges = size(CT_i,2);% 获取当前阶数的候选数量
    E_i = zeros(num_edges,order);% 初始化当前阶数的边形式矩阵,每一行表示一条 order 阶有向边或有向超边
    % 将每个候选关联列转换为有向边形式
    for j = 1:num_edges
         id=find(CT_i(:,j)); % 获取当前候选中所有非零节点的位置
         E_i(j,:)= sort(id.*CT_i(id,j),'descend'); % 将源端节点表示为正编号，将目标端节点表示为负编号，并通过降序排列保证源端节点位于目标端节点之前
    end
   
    E_Order{order-1} = E_i;% 保存当前阶数的有向边形式
end

end