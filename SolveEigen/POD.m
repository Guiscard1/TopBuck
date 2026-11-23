function [POD_Basis,POD_Based_cut,Sigma1,energy_ratio] = POD(Snapshot, nb)
arguments
    Snapshot 
    nb =size(Snapshot,2)
end
% INPUTS
%   Snapshot: 快照矩阵 (m x n)
%   nb:       POD模态数 (0 表示能量截断，正整数表示固定模态数)

if size(Snapshot,2)<nb
    error("错误！快照数量不足");
end
% 基本尺寸
% [m, n] = size(Snapshot);
% 1) 去均值（向量化，R2016b+ 支持隐式扩展）
% 旧版本可改为：Dx = bsxfun(@minus, Snapshot, mean(Snapshot, 2));
% P_average = mean(Snapshot, 2);
% Dx = Snapshot - P_average;
 Dx = Snapshot ;
[POD_Basis, Sigma1] = svd(Dx, 'econ');  % 使用经济型SVD

% 计算累积能量比
Sigma = diag(Sigma1);  % 提取奇异值
total_energy = sum(Sigma.^2);
energy_ratio = cumsum(Sigma.^2) / total_energy;

POD_Based_cut = POD_Basis(:, 1:nb);

end
