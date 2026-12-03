function [ERR,F1] = calculate_network_reconstruction_metrics(edges_matrix,CT)
%CALCULATE_NETWORK_RECONSTRUCTION_METRICS
% 计算定向网络或定向高阶网络重构的 ERR 和 F1
% Copyright:Chuang Ma(chuang_m@126.com)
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
%   ERR : 边重构误差率
%
%             ERR = (FP+FN)/num_true
%
%   F1  : F1 指标
%
%             F1 = 2TP/(num_true+num_pred)
%
% 特殊情况：
%   1) 真实边集合和重构边集合均为空：
%          ERR = 0，F1 = 1
%
%   2) 两个边集合中仅有一个为空：
%          ERR = 1，F1 = 0

%% 转换为普通矩阵
E_true = full(edges_matrix);
E_pred = full(CT);

%% 去除重复边
% 每一列表示一条边，转置后按行去重
E_true = unique(E_true','rows')';
E_pred = unique(E_pred','rows')';

%% 统计真实边和重构边数量
num_true = size(E_true,2);
num_pred = size(E_pred,2);

%% 两个边集合均为空

if num_true == 0 && num_pred == 0
    ERR = 0;
    F1 = 1;
    return;
end

%% 仅有一个边集合为空

if num_true == 0 || num_pred == 0
    ERR = 1;
    F1 = 0;
    return;
end

%% 计算正确匹配的边数
% 只有关联列完全相同，才认为两条有向边或有向超边匹配
[~,~,id] = intersect(E_true',E_pred','rows');

TP = length(id);
FP = num_pred - TP;
FN = num_true - TP;

%% 计算 ERR 和 F1
ERR = (FP + FN) / num_true;
F1 = 2 * TP / (num_true + num_pred);

end