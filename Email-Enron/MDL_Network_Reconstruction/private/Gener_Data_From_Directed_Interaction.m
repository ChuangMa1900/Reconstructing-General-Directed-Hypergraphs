function [C_source,C_target] = Gener_Data_From_Directed_Interaction(S,N)
%GENER_DATA_FROM_DIRECTED_INTERACTION
% 将低分辨率定向交互序列转换为源端和目标端计数矩阵
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   对每个时刻的低分辨率定向交互记录分别统计各节点作为源端和
%   目标端出现的次数，构造相应的源端计数矩阵和目标端计数矩阵。
%
% 输入：
%   S        : 1 × T 或 T × 1 元胞数组
%              S{t} 表示第 t 个时刻的低分辨率定向交互记录。
%
%              S{t} 中：
%                  正整数表示源端节点编号；
%                  负整数表示目标端节点编号；
%                  相同节点编号允许重复出现，重复次数表示该节点
%                  在当前时刻作为相应角色参与交互的次数；
%                  数值 0 不表示任何节点，将被忽略。
%
%              假定所有非零节点编号均为整数，且其绝对值位于
%              1 到 N 之间。
%
%   N        : 节点总数
%
% 输出：
%   C_source : N × T 稀疏矩阵
%              C_source(i,t) 表示节点 i 在第 t 个时刻作为源端
%              出现的次数。
%
%   C_target : N × T 稀疏矩阵
%              C_target(i,t) 表示节点 i 在第 t 个时刻作为目标端
%              出现的次数。

T = length(S);
C_source = sparse(N,T);% 初始化发送方计数矩阵
C_target = sparse(N,T);% 初始化接收方计数矩阵

for t = 1:T
    S_t = S{t}; % 提取第 t 个时刻的低分辨率定向交互数据
    source_id = S_t(S_t > 0); % 提取发送方节点编号
    C_source(:,t) = sparse(source_id,1,1,N,1);  % 统计各发送方节点的出现次数
    target_id = -S_t(S_t < 0); % 提取接收方节点编号，并恢复为正节点编号
    C_target(:,t) = sparse(target_id,1,1,N,1);% 统计各接收方节点的出现次数
end

end