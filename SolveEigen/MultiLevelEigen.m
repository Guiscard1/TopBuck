function [mu_Coarse, phi_Coarse,Neigen, res1, Relxres1, Relxres2] = ...
    MultiLevelEigen(K_MutiGrid, G,Null, PP,nLevel,freedof,nDof, SmoothIt, nEig,soomthIter)
arguments
    K_MutiGrid 
    G 
    Null 
    PP 
    nLevel 
    freedof 
    nDof 
    SmoothIt 
    nEig 
    soomthIter =20;
end
% ----------- 2. 最粗网格直接求解 (粗网格通常很小，直接解效率最高) --------
G_MutiGrid = cell(nLevel,1);
G_MutiGrid{1,1} = G;
G_MutiGrid{1,1} = Null'*G_MutiGrid{1,1}*Null - (Null-speye(nDof,nDof));
for ilevel = 1:nLevel-1
    G_MutiGrid{ilevel+1,1} = PP{ilevel,1}'*(G_MutiGrid{ilevel,1}*PP{ilevel,1});
end
K_Coarse = K_MutiGrid{nLevel, 1};
G_Coarse = G_MutiGrid{nLevel, 1};
% 使用 chol 预分解加速 eigs 内部的算子应用
dK_coarse = decomposition(K_Coarse, 'chol', 'lower');
matFun2 = @(x) dK_coarse \ (G_Coarse * x);
% eigs 求解
[eivecs, De] = eigs(matFun2, size(G_Coarse, 1), nEig, 'sa');
[mu_De, ii] = sort(diag(-De), 'descend'); 
eivSort = eivecs(:, ii(1:nEig));
phi_Coarse = eivSort./sqrt(diag(eivSort'*K_Coarse*eivSort)');
% 初始正交化与 Ritz 投影
% [phi_Coarse, ~] = G_SchmidtM(phi_Coarse, K_Coarse);
[mu_Coarse, phi_Coarse, ~, ~, ~] =...
    RitzEigen(K_Coarse, G_Coarse, phi_Coarse, nEig,1);
phi_Coarse=phi_Coarse(:,mu_Coarse>0);
mu_Coarse=mu_Coarse(mu_Coarse>0);
lambda_Coarse = 1 ./ mu_Coarse;
Neigen=numel(mu_Coarse);
% --------------- 3. 逐层平滑上传 (核心优化区) -----------------------------
for inl = nLevel-1:-1:1
    % 算子插值：一次性处理所有特征向量 (向量化)
    phi_Coarse = PP{inl, 1} * phi_Coarse;
    
    Ki = K_MutiGrid{inl, 1};
    Gi = G_MutiGrid{inl, 1};
    
    % 预计算当前层的 shift 矩阵 A = K + λ1*G
    % 优化点：对于屈曲问题，通常使用主特征值 λ1 进行平滑
    Ai = Ki + lambda_Coarse(1) * Gi; 

    switch SmoothIt
        case 'DampedSmooth'
            % 彻底向量化：不再循环 nEig
            phi_Coarse = DampedSmooth_Vec(Ai, phi_Coarse, soomthIter); 
            
        case {'minres', 'gmres', 'kaczmarz'}
            % Krylov 方法难以完全避免循环，但可以优化内部调用
            for ip = 1:Neigen
                % 针对每个特征值微调 A (可选，若追求极速可统一使用 Ai)
                % A_ip = Ki + lambda_Coarse(ip) * Gi; 
                if strcmp(SmoothIt, 'minres')
                    phi_Coarse(:, ip) = phi_Coarse(:, ip) + minres_smooth(Ai, phi_Coarse(:, ip), soomthIter);
                else
                    phi_Coarse(:, ip) = phi_Coarse(:, ip) + gmres_smooth(Ai, phi_Coarse(:, ip), soomthIter);
                end
            end
    end
    
    % 每层平滑后进行 Ritz 精炼，保证基向量质量
    % [phi_Coarse, ~] = G_SchmidtM(phi_Coarse, Ki);
    phi_Coarse = phi_Coarse./sqrt(diag(phi_Coarse'*Ki*phi_Coarse)');
    [mu_Coarse, phi_Coarse, ~, ~, ~] = RitzEigen(Ki, Gi, phi_Coarse, Neigen,1);
    phi_Coarse=phi_Coarse(:,mu_Coarse>0);
    mu_Coarse=mu_Coarse(mu_Coarse>0);
    lambda_Coarse = 1 ./ mu_Coarse;
    Neigen=numel(mu_Coarse);
    
end

% --- 4. 最细网格 AGMG 精修 ---
% 提取 freedof 矩阵，避免在循环内重复索引
K_free = K_MutiGrid{1,1}(freedof, freedof);
G_free = G_MutiGrid{1,1}(freedof, freedof);
phi_free = phi_Coarse(freedof, :);
Gphi = G_free * phi_free;

% AGMG 参数设置
restart = 1; tol = 1e-4; maxit = 800; % 这里的 maxit 不宜过大，仅作精修

amgStart=tic;
for ip = 1:Neigen
    % 使用当前向量作为初始猜想
    [phi_free(:, ip), ~, ~, ~] = agmg(K_free, Gphi(:, ip), restart, tol, maxit, 0);
end
phi_Coarse(freedof, :) = phi_free;
amgEnd=toc(amgStart);
fprintf("amg平均时间:%.4f\n",amgEnd./Neigen);
% 最后一次 Ritz 投影得到最终结果
[mu_Coarse, phi_Coarse, res1, Relxres1, Relxres2] = ...
    RitzEigen(K_MutiGrid{1,1}, G_MutiGrid{1,1}, phi_Coarse, Neigen,1);
phi_Coarse=phi_Coarse(:,mu_Coarse>0);
mu_Coarse=mu_Coarse(mu_Coarse>0);
% lambda_Coarse = 1 ./ mu_Coarse;
Neigen=numel(mu_Coarse);

end

%% --- 向量化平滑器 ---
function X = DampedSmooth_Vec(A, X, nswp)
    % 向量化实现：同时平滑所有特征向量
    invD = 1 ./ full(diag(A)); % 提取对角线
    omega = 0.6;
    % 计算 B = -A*X_initial 实际上是在做修正步，
    % 这里简化为直接在原有 X 上迭代提升残差
    for i = 1:nswp
        % 整个矩阵乘法 A*X 是 BLAS3 优化，远快于循环 A*x
        R = -(A * X); 
        X = X + omega * (invD .* R); 
    end
end

function dx = minres_smooth(A, x, maxit)
    % 仅计算增量 delta_phi
    [dx, ~] = minres(A, -(A*x), 1e-6, maxit, diag(diag(A)));
end

function dx = gmres_smooth(A, x, maxit)
    [dx, ~] = gmres(A, -(A*x), 5, 1e-6, maxit, diag(diag(A)));
end
