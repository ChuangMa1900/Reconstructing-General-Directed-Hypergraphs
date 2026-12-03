function S = generate_low_resolution_data_from_high_resolution_time(SS,timestamps,t)
%GENERATE_LOW_RESOLUTION_DATA_FROM_HIGH_RESOLUTION_TIME
% 高分辨率生成低分辨率数据（固定时间间隔）
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   根据每条高分辨率交互对应的时间戳 timestamps，按照固定的 t 小时
%   采样间隔，将同一时间窗口内的多条有向交互聚合为一个
%   低分辨率观测，生成低分辨率有向交互时间序列 S。
%
%   聚合后保留每个时间窗口内发送节点和接收节点的出现次数，
%   但不再保留不同节点分别属于哪一条原始高分辨率交互的信息。
%
% 输入：
%   SS    : N × T 高分辨率有向交互矩阵
%           N 为节点数量，T 为高分辨率交互数量。
%           每一列表示一次有向交互：
%               1  表示发送节点；
%              -1  表示接收节点；
%               0  表示节点未参与该次交互。
%
%   timestamps : T × 1 或 1 × T 时间戳向量
%           timestamps(i) 表示 SS(:,i) 对应交互的发生时间。
%           时间戳单位为毫秒。
%
%   t     : 采样时间间隔，单位为小时。
%
% 输出：
%   S     : 1 × T_low 元胞数组，表示低分辨率有向交互时间序列。
%           S{i} 表示第 i 个时间窗口内的聚合观测：
%               正编号表示发送节点；
%               负编号表示接收节点。
%
%           同一节点在一个时间窗口内的不同交互中重复出现时，
%           其编号在 S{i} 中重复保留，因此节点参与次数不会丢失。
%
% 说明：
%   时间窗口采用左闭右开区间：
%
%       [time_start,time_start+t)
%
% 没有发生交互的空时间窗口不予保留，
% S 中仅保存至少包含一条高分辨率交互的非空时间窗口。
%
% 示例：
%   S = generate_low_resolution_data_from_high_resolution_time( ...
%       SS,timestamps,1);

%% 初始化
S=cell(1,0);           % 初始化低分辨率数据元胞数组
timestamps=timestamps(:)';       % 将时间戳统一转换为行向量
% 一个小时对应 3600000 个时间戳单位
time_interval=t*3600000;
time_start=timestamps(1);% 第一个时间窗口的起始时间
time_end=timestamps(end);% 最后一条高分辨率交互的时间
i=1;% 当前低分辨率观测编号

%% 按固定时间间隔聚合高分辨率交互
while time_start<=time_end
    id=(timestamps>=time_start) & (timestamps<time_start+time_interval);% 找出当前时间窗口内的所有高分辨率交互  
    [b0,~]=find(SS(:,id)==1); % 提取当前时间窗口内所有交互中的发送节点 
    [b1,~]=find(SS(:,id)==-1);% 提取当前时间窗口内所有交互中的接收节点

    % 构造当前低分辨率观测
    % 发送节点使用正编号，接收节点使用负编号
    if length(b0)*length(b1)>0
        S{i}=[b0(:);-b1(:)]';
        i=i+1;
    end
    % 更新下一个时间窗口的起始时间
    time_start=time_start+time_interval;
    % 更新低分辨率观测编号
    
end

end