function [ERR_Order,F1_Order] = calculate_network_f1_by_order(edges_matrix,CT)
%CALCULATE_NETWORK_F1_BY_ORDER
% 计算不同阶数有向边或有向超边的 F1 和 ERR 指标
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   将真实网络和重构网络中的有向边或有向超边按照阶数分组，
%   并分别计算每一阶的 F1 和 ERR。
%
% 输入：
%   edges_matrix : N × M_true 真实有向关联矩阵
%                  每一列表示一条真实有向边或有向超边
%
%   CT           : N × M_pred 重构有向关联矩阵
%                  每一列表示一条重构有向边或有向超边
%
%   关联矩阵元素：
%        1 表示源端节点
%       -1 表示目标端节点
%        0 表示节点不属于该边
%
% 输出：
%   F1_Order  : 1 × (K-1) 数值向量
%               F1_Order(k-1) 表示 k 阶边的 F1
%
%               例如：
%                   F1_Order(1) 表示二阶边的 F1
%                   F1_Order(2) 表示三阶边的 F1
%                   F1_Order(3) 表示四阶边的 F1
%
%   ERR_Order : 1 × (K-1) 数值向量
%               ERR_Order(k-1) 表示 k 阶边的 ERR
%
% 特殊情况：
%   1) 某一阶真实边和重构边均为空：
%          该阶 F1 = 1，ERR = 0
%
%   2) 某一阶真实边和重构边中仅有一个为空：
%          该阶 F1 = 0，ERR = 1

%% 将真实网络和重构网络按阶数分组
[CT_Order,~] = directed_incidence_to_order_groups(CT);
[edges_matrix_Order,~] = directed_incidence_to_order_groups(edges_matrix);

max_order=max(length(CT_Order),length(edges_matrix_Order));% 需要评价的阶数组数

% 第 k 阶结果存放在第 k-1 个位置
F1_Order = zeros(1,max_order);
ERR_Order = zeros(1,max_order);
%% 逐阶计算 F1,ERR

for order = 1:max_order

    % 当前阶数的真实边；不存在该阶分组时使用空矩阵
    if order <= length(edges_matrix_Order)
        E_true = edges_matrix_Order{order};
    else
        E_true = [];
    end

    % 当前阶数的重构边；不存在该阶分组时使用空矩阵
    if order <= length(CT_Order)
        E_pred = CT_Order{order};
    else
        E_pred = [];
    end

    % 计算当前阶数的 ERR 和 F1
    [ERR_Order(order),F1_Order(order)] =calculate_network_reconstruction_metrics(E_true,E_pred);
end

end