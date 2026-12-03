function S_noise=add_low_resolution_noise(S,N,rho)
%ADD_LOW_RESOLUTION_NOISE 向低分辨率交互数据中加入随机噪声
%
% 功能：
%   对每个时间步，根据当前观测数量的 rho 比例随机增加
%   正、负节点编号作为噪声。
%
%   当理论噪声数量不是整数时采用随机取整。
%
% 输入：
%   S       : 1 × T 元胞数组
%             S{i} 中正数表示发送节点，负数表示接收节点
%
%   N       : 网络节点数量
%
%   rho     : 噪声比例
%
% 输出：
%   S_noise : 加入噪声后的低分辨率数据

S_noise=S;
C=[-N:-1,1:N];% 所有可能的正、负节点编号
T=length(S);
for i=1:T
    S_i=S{i};
    num_noise=floor(rho*length(S_i)+rand);% 当前时间步需要增加的噪声数量% 采用随机取整
    a=C(randperm(2*N,num_noise));% 随机产生噪声节点  
    S_i=sort([S_i,a],'descend');% 加入噪声并排序
    S_noise{i}=S_i; % 写回当前时间步

end

end