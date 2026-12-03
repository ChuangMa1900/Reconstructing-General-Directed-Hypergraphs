function L = calculate_network_description_length(CT,S,N)
%calculate_network_description_length
% 计算重构定向网络在低分辨率交互数据上的最小描述长度
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   给定重构得到的定向候选关联矩阵 CT 和原始低分辨率定向交互
%   序列 S，构造源端和目标端计数矩阵，并调用 candidate_cover_mdl
%   计算该重构结果对应的总描述长度。
%
%   该指标同时考虑：
%       1) 重构网络本身的模型描述长度；
%       2) 使用重构网络编码全部观测数据的数据描述长度。
%
%   描述长度越小，表示重构结构对观测数据的编码越紧凑。
%
% 输入：
%   CT  : N × q 重构得到的定向候选关联矩阵
%
%         每一列表示一条有向边或有向超边，元素含义为：
%
%              1 表示源端节点；
%             -1 表示目标端节点；
%              0 表示节点不属于该候选。
%
%         若没有重构出任何候选，可传入空矩阵。
%
%   S   : 1 × T 或 T × 1 元胞数组
%         S{t} 表示第 t 个时刻的低分辨率定向交互记录。
%
%         S{t} 中：
%             正整数表示源端节点编号；
%             负整数表示目标端节点编号；
%             重复编号表示节点在当前时刻以相应角色参与多次交互。
%
%   N   : 节点总数
%
% 输出：
%   L   : 重构结果 CT 在全部观测数据上的总描述长度
%
%         L 越小，说明重构结果在当前 MDL 编码规则下越优。

%% 生成定向交互计数矩阵
[C_source,C_target] =Gener_Data_From_Directed_Interaction(S,N);% C_source 和 C_target 均为 N × T 稀疏计数矩阵
DIM = [C_source;C_target];% 构造 2N × T 定向交互计数矩阵
[L,~] = candidate_cover_mdl(CT,DIM,N);%% 计算重构结果的总描述长度
end