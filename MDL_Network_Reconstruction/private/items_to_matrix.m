function A = items_to_matrix(items, N)
%ITEMS_TO_MATRIX
% 将项集编号矩阵转换为二值关联矩阵
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   将 items 中的每一行项集转换为一个 N 维二值关联向量，并将
%   各关联向量按列存储在稀疏矩阵 A 中。
%
% 输入：
%   items : n1 × n2 项集编号矩阵
%           每一行表示一个项集，每个元素表示一个 item 编号。
%
%           items 中的编号应为 1 到 N 之间的整数，不应包含用于
%           补位的零值。
%
%   N     : item 总数，即输出关联矩阵的行数
%
% 输出：
%   A     : N × n1 稀疏二值关联矩阵
%           A(:,i) 表示 items 第 i 行对应的项集关联向量。
%
%           若 item j 属于第 i 个项集，则 A(j,i)=1；
%           否则 A(j,i)=0。
%ITEMS_TO_MATRIX item 编号矩阵转为 0-1 关联矩阵
%
% items 每一行是一个项集，例如 [1 3 5]
% A 每一列是对应的 0-1 关联向量

% 输入项集为空时，返回 N × 0 稀疏矩阵
if isempty(items)
    A = sparse(N,0);
    return;
end
[n1,n2]=size(items); % n1 为项集数量，n2 为每个项集中的 item 数量
id=ones(n1,n2).*(1:n1)'; % 为 items 中的每个元素生成其所属项集编号 items 第 i 行的所有元素均对应输出矩阵 A 的第 i 列
A=sparse(items(:), id(:), ones(n1*n2,1),N,n1);  % 将每个 item 编号映射到对应项集列，构造稀疏关联矩阵
A=spones(A);   % 将可能由重复 item 累加产生的非零值统一转换为 
end

