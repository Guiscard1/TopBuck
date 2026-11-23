function [mu_RB, phi_RB, res1, Relxres1, Relxres2] = RitzEigen(K, G, RB, nEig, flag)
arguments
    K 
    G 
    RB 
    nEig
    flag = 0
end

% 1. 投影到子空间 (形成小维度矩阵)
G_POD = RB' * G * RB;
K_POD = RB' * K * RB;

% 2. 保证对称性 (消除数值误差导致的非对称，这对 eig 很重要)
G_POD = (G_POD + G_POD') / 2;
K_POD = (K_POD + K_POD') / 2;

% 3. 【优化】对小维度稠密矩阵，使用 eig 而不是 eigs，速度呈数量级提升
[eivecs, De] = eig(G_POD, K_POD);
eigenvalues = diag(De);

% 提取前 nEig 个最大负特征值 (对应最小屈曲载荷)
[mu_RB_all, ii] = sort(-eigenvalues, 'descend');
mu_RB = mu_RB_all(1:nEig);
eivSort = eivecs(:, ii(1:nEig));


% 4. 【优化】利用 K_POD 在小空间内极速计算 K-归一化因子
% 避免了在全尺寸空间计算 phi_RB' * K * phi_RB (将 O(N*m^2) 降至 O(m^3))
norm_factors = sqrt(diag(eivSort' * K_POD * eivSort)');

% 归一化子空间特征向量，并映射回全尺寸空间
eivSort = eivSort ./ norm_factors;
phi_RB = RB * eivSort;

% 5. 【优化】预计算大型稀疏矩阵乘积，彻底消除重复计算
G_phi = G * phi_RB;
K_phi = K * phi_RB;

% 【优化】利用隐式扩展替代 diag(mu_RB) 矩阵乘法
K_phi_mu = K_phi .* mu_RB'; 

% 6. 计算残差向量的 2-范数
res1_vec = G_phi + K_phi_mu;
res1 = vecnorm(res1_vec, 2, 1);

res2 = vecnorm(G_phi, 2, 1);
res3 = vecnorm(K_phi_mu, 2, 1);
res4 = vecnorm(K_phi, 2, 1);

% 7. 计算相对残差
Relxres1 = res1 ./ (res2 + res3);
Relxres2 = res1 ./ res4;

mu_RB=reshape(mu_RB,[],1);

if flag
    lam_RB = 1 ./ mu_RB;
    fprintf("Ritz-λ:%.6f %.6f %.6f %.6f\n", lam_RB(1:min(4, nEig)));
    fprintf("Ritz 绝对残差:%.5f %.5f %.5f %.5f\n", res1(1:min(4, nEig)));
    % fprintf("Ritz 相对残差1:%.5f %.5f %.5f %.5f 平均值:%.5f 最大值:%.5f\n", ...
    %     Relxres1(1:min(4, nEig)), mean(Relxres1), max(Relxres1));
    fprintf("Ritz 相对残差2:%.5f %.5f %.5f %.5f 平均值:%.5f 最大值:%.5f\n", ...
        Relxres2(1:min(4, nEig)), mean(Relxres2), max(Relxres2));
end

end
