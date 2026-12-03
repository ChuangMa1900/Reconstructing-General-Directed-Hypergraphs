function blockIdx = make_blocks_by_N(T,N,blockFactor)
% MAKE_BLOCKS_BY_N 根据节点数 N 构造连续数据块
% Copyright:Chuang Ma(chuang_m@126.com)
% 功能：
%   按照由节点数 N 和分块长度系数 blockFactor 确定的目标块长，
%   将事务索引 1:T 划分为若干连续数据块。
%
%   实际使用的整数块长为
%
%       blockLen = max(1,round(blockFactor*N))
%
% 分块规则：
%   1) 若事务总数 T 不超过 blockLen，则仅构造一个数据块，
%      该数据块包含全部事务；
%
%   2) 若 T 能被 blockLen 整除，则将事务序列划分为若干个
%      长度均为 blockLen 的连续无重叠数据块；
%
%   3) 若 T 不能被 blockLen 整除，则先从事务序列起点开始构造
%      若干个长度为 blockLen 的连续无重叠完整块，再从事务序列
%      末尾截取长度为 blockLen 的最后一个数据块。
%
%      因此，最后一个数据块会与其前一个完整数据块部分重叠，
%      从而保证最后一个数据块仍具有完整的 blockLen 长度，而
%      不单独生成长度较短的尾块。
%
%   采用重叠尾块时，位于重叠区域内的事务会同时属于最后两个
%   数据块，并分别参与这两个数据块上的稳定性判断。
%
% 输入：
%   T           : 事务总数
%
%   N           : 节点总数
%
%   blockFactor : 分块长度系数
%                 实际块长通过
%
%                     max(1,round(blockFactor*N))
%
%                 转换为不小于 1 的整数
%
% 输出：
%   blockIdx    : 1 × B 元胞数组
%                 blockIdx{b} 保存第 b 个数据块对应的事务列索引。
%
%                 每个数据块中的索引均连续且按升序排列。

% 根据节点数和分块长度系数计算目标块长
blockLen = blockFactor * N;
blockLen = max(1,round(blockLen)); % 将块长转换为不小于 1 的整数
% 若事务总数不足一个完整块，则仅返回包含全部事务的一个数据块
if T <= blockLen
    blockIdx = {1:T};
    return;
end

numFullBlocks = floor(T / blockLen); % 计算能够从序列起点构造的完整数据块数量
remainder = mod(T,blockLen); % 计算完整分块后剩余的事务数量
blockIdx = cell(1,0);  % 初始化数据块索引元胞数组
% 从序列起点开始构造连续且无重叠的完整数据块
for b = 1:numFullBlocks
    s = (b-1)*blockLen + 1;
    e = b*blockLen;
    blockIdx{end+1} = s:e; %#ok<AGROW>
end

% 若不能整除，则最后一块取末尾 blockLen 个事务
% 这样最后一块长度不变，但会与前一块重叠
if remainder > 0
    s = T - blockLen + 1;
    e = T;
    lastBlock = s:e;
    blockIdx{end+1} = lastBlock;
end
end