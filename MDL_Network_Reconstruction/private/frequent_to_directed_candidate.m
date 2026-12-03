function [C,support,C_order,support_order] = frequent_to_directed_candidate(X,minsup,maxOrder)
%FREQUENT_TO_DIRECTED_CANDIDATE
% 将频繁项集转换为定向候选矩阵，并按交互阶数分组
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   从输入的源端—目标端分块二值事务矩阵 X 中挖掘频繁项集，
%   并将频繁项集转换为元素取值属于 {-1,0,1} 的定向候选矩阵。
%
%   转换完成后，删除以下无效候选：
%       1) 同一节点同时作为源端和目标端出现的候选；
%       2) 仅包含源端节点或仅包含目标端节点的候选。
%
%   最终候选首先按照支持度降序排列；支持度相同时，按照候选
%   交互阶数降序排列。随后再按交互阶数分别保存。
%
% 输入：
%   X             : 2n × M 二值事务矩阵
%
%                   前 n 行表示节点作为源端是否出现；
%                   后 n 行表示节点作为目标端是否出现；
%                   每一列表示一个事务。
%
%                   X 中非零元素应表示对应节点在该事务中出现。
%
%   minsup        : 最小支持度阈值
%
%                   0 < minsup < 1 时，表示最小支持度比例；
%                   minsup >= 1 时，表示最小支持次数。
%
%   maxOrder      : 最高候选交互阶数
%
%                   maxOrder 应为不小于 2 的整数。
%
%                   例如：
%                       maxOrder = 4
%
%                   表示生成二阶、三阶和四阶候选。
%
% 输出：
%   C             : n × L 定向候选矩阵
%
%                   每一列表示一个定向候选，元素含义为：
%
%                        1 表示节点作为源端参与该候选；
%                       -1 表示节点作为目标端参与该候选；
%                        0 表示节点不属于该候选。
%
%                   所有候选按照支持度降序排列；支持度相同时，
%                   按照候选交互阶数降序排列。
%
%   support       : 1 × L 向量
%                   保存 C 中各候选对应的支持度，顺序与 C 的列
%                   顺序一致。
%
%   C_order       : 1 × (maxOrder-1) 元胞数组
%
%                   C_order{k} 保存所有 k+1 阶定向候选矩阵。
%
%                   例如：
%                       C_order{1} 保存二阶候选；
%                       C_order{2} 保存三阶候选；
%                       C_order{3} 保存四阶候选。
%
%                   每个元胞内部按照支持度降序排列。若不存在
%                   对应阶数的候选，则该元胞为空矩阵。
%
%   support_order : 1 × (maxOrder-1) 元胞数组
%
%                   support_order{k} 保存 C_order{k} 中各候选对应
%                   的支持度，其元素顺序与 C_order{k} 的列顺序
%                   一致。

[A,support,~] = frequent_itemsets_mining(X,minsup,maxOrder);% 挖掘频繁项集
[N,~] = size(A); % 获取频繁项集关联矩阵的行数
% 检查 A 的行数是否为偶数
if mod(N,2) ~= 0 % 源端和目标端分别占据一半行，因此总行数必须为偶数
    error('A 的行数必须为偶数，因为需要前一半和后一半相减。');
end
n = N/2; % 节点数量
%% 删除同一节点同时作为源端和目标端出现的频繁项集
[~,id_2]=find(A(1:n,:) + A(n+1:end,:)==2);
id_2=unique(id_2);
A(:,id_2)=[];
support(id_2)=[];

%% 将频繁项集转换为定向候选
C = A(1:n,:) - A(n+1:end,:);% 前 n 行映射为 +1，后 n 行映射为 -1
id = find(sum(C == 1,1) > 0 & sum(C == -1,1) > 0);% 只保留同时包含至少一个源端节点和一个目标端节点的候选
C = C(:,id);
support = support(id);
%% 对候选进行排序
[~,id1]=sort(support+0.0000001*sum(abs(C),1),'descend');% % 按支持度与候选阶数的加权值降序排列，支持度为主要排序依据
support = support(id1);
C = C(:,id1);

%% 按交互阶数分别输出候选矩阵
C_order = cell(1,maxOrder-1);% C_order{k} 保存所有 k+1 阶候选
support_order = cell(1,maxOrder-1);

for k = 1:maxOrder-1

    id_k = find(sum(abs(C),1) == k+1); % 找出所有 k+1 阶候选

    if isempty(id_k)
        C_order{k} = [];   % 当前阶数不存在候选
        support_order{k} = [];
    else
        C_order{k} = C(:,id_k); % 保存当前阶数的候选及其支持度
        support_order{k} = support(id_k);
    end
end

end