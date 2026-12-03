function [X,min_sum,exitflag] = solve_min_nonnegative_integer(A,Y,options)
% SOLVE_MIN_NONNEGATIVE_INTEGER 求 A*X=Y 的最小非负整数解
% Copyright:Chuang Ma(chuang_m@126.com)
% 优化模型：
%   min  sum(X)
%   s.t. A*X = Y
%        X >= 0
%        X 为整数
%
%   求解前，函数会删除在任一约束行上超过对应右端值、因而必定
%   只能取零的变量，并删除右端为零的冗余约束行，以缩小整数规划
%   的规模。
%
% 输入：
%   A        : m × n 非负系数矩阵，可为稀疏矩阵
%
%              在当前编码问题中，A 的每一列表示一个编码项，
%              每一行表示一个源端或目标端位置。A 的元素通常
%              为 0 或 1。
%
%   Y        : m × 1 非负整数列向量
%              表示当前事务中各源端和目标端位置的出现次数。
%
%   options  : intlinprog 求解选项
%
% 输出：
%   X        : 缩减整数规划对应的稀疏非负整数解
%
%              由于求解前可能删除必定取零的变量，X 仅与缩减后
%              的系数矩阵列一一对应，其长度可能小于原始 A 的
%              列数。
%
%   min_sum  : 最优解中所有变量之和，即表示当前事务所需的
%              最少编码项数量
%
%   exitflag : intlinprog 返回的求解状态
%              在当前算法中，应在求解器成功获得最优整数解时
%              使用 min_sum


A = sparse(A);% 将等式约束矩阵转换为稀疏矩阵
Y = full(Y);  % intlinprog 的等式右端向量不能为稀疏矩阵

%% 删除必定不能使用的变量
[~,id]=find(Y-A<0); % 若某个编码项在任一位置上的贡献超过该位置在事务中的计数，则该编码项在所有可行非负整数解中都只能取零
A(:,unique(id))=[]; % 删除所有必定取零的变量
%% 删除右端为零的冗余约束行
Y1=Y;
Y(Y1==0)=[];
A(Y1==0,:)=[];
%% 处理全零事务
if isempty(Y)
    X = sparse(size(A,2),1);
    min_sum = 0;
    exitflag = 1;
    return;
end
%% 构造并求解缩减整数规划
[~,n] = size(A); % 获取缩减后整数变量的数量
f = ones(n,1);% 目标函数：最小化 sum(X)
intcon = 1:n;% 所有变量均为整数
lb = zeros(n,1);% 非负约束 X >= 0
ub = [];% 不设置显式上界
[X,min_sum,exitflag] = intlinprog(f,intcon,[],[],A,Y,lb,ub,options);% 求解满足 A*X=Y 的最小非负整数解
X = sparse(round(X));% 将数值误差范围内的结果恢复为整数，并转为稀疏向量
min_sum = full(sum(X));% 根据整数化后的解重新计算最少编码项数量
end