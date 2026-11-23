function [POD_Basis, POD_Based_cut, Sigma1, energy_ratio] = POD2(Snapshot, K, tol)
arguments
    Snapshot        % m × n 快照矩阵
    K               % m × m 稀疏刚度矩阵
    tol = 1e-10     % 相对奇异值截断阈值
end
% --- 直接用快照，不去均值 ---
S = Snapshot;

% 1) 计算 K*快照（全尺寸稀疏 × 稠密，结构力学里 K 是稀疏的所以很快）
KS = K * S;

% 2) 构造 m × m 的 Gram 矩阵（m = 快照列数，通常 ≤20）
C = S' * KS;
C = (C + C') / 2;                          % 保证对称

% 3) 特征分解（小矩阵，极快）
[V, D] = eig(C);
[d, idx] = sort(diag(D), 'descend');

% 4) 按相对阈值截断
r = find(d / d(1) > tol, 1, 'last');       % 去掉近似线性相关的列

% 5) 构造 K-正交基：RB' * K * RB = I
POD_Basis = S * V(:, idx(1:r)) ./ sqrt(d(1:r))';

% 返回给旧接口兼容的变量
Sigma1 = diag(sqrt(d));                    % 奇异值的近似
energy_ratio = cumsum(d) / sum(d);         % 能量比
POD_Based_cut = POD_Basis;                 % 已经截断了
end