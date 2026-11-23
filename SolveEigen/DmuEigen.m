function [dmu, adjV] = ...
    DmuEigen(FEM, OPT, K, dK, CMat, NDOF, dEG, dEK, EG, dZdu, ...
    phi, Z, KE, a1, a2, t2ind, mu, adjV, U, adjSolveMode)
% DmuEigen  特征值灵敏度（合并自 Dmu_dK 与 Dmu_amg）
%
%   统一实现屈曲特征值 mu 对设计变量的灵敏度 dmu/dx。
%   与 Dmu_dK / Dmu_amg 的差异仅在 adjoint 反解方式：
%     adjSolveMode = 'direct' : 3D 用 K 的 Cholesky 分解一次解多右端（原 Dmu_dK 3D 分支）
%     adjSolveMode = 'agmg'   : 用代数多重网格逐列反解（原 Dmu_dK 2D / Dmu_amg 全部分支）
%
%   输入：
%     FEM, OPT, K, dK, CMat, NDOF, dEG, dEK, EG, dZdu, phi, Z, KE,
%     a1, a2, t2ind, mu, RealnEig, adjV, U, adjSolveMode
%   输出：
%     dmu  : (NumElement x RealnEig) 特征值灵敏度
%     adjV : (nDof x RealnEig) 伴随解（作为初值复用）

if nargin < 21 || isempty(adjSolveMode)
    adjSolveMode = 'agmg';
end
% nphi=size(phi,2);
nphi=numel(mu);
[pDGp, pDKp, adj] = deal(zeros(FEM.NumElement, nphi));
pDGDUp = zeros(FEM.nDof, nphi);
dkeG = dEG .* Z;                    % x-derivative of Ge
dkeG(:, t2ind) = 2 * dkeG(:, t2ind);


if OPT.dim == 3
    for j = 1:nphi
        t = phi(:, j);
        % 1) 弹性刚度项 phi'*dK/dx*phi
        pDKp(:, j) = dEK .* sum((t(CMat)*KE) .* t(CMat), 2);
        % 2) 几何刚度项 phi'*dG/dx*phi
        p = t(a1).*t(a2) + t(a1+1).*t(a2+1) + t(a1+2).*t(a2+2);
        pDGp(:, j) = sum(dkeG .* p, 2);
        % 3) 构造伴随载荷
        tmp = zeros(NDOF, 1);
        for iU = 1:24
            tmp(CMat(:, iU)) = tmp(CMat(:, iU)) + (EG .* p) * dZdu(:, iU);
        end
        pDGDUp(:, j) = tmp;
    end
    clear tmp p

    % 伴随反解
    if strcmp(adjSolveMode, 'direct')
        adjV(FEM.free, 1:size(pDGDUp, 2)) = dK \ pDGDUp(FEM.free, :);
    else
        for jnEig = 1:nphi
            [adjV(FEM.free, jnEig), ~, ~, ~] = ...
                agmg(K(FEM.free, FEM.free), full(pDGDUp(FEM.free, jnEig)), ...
                1, 1e-6, 800, 0, adjV(FEM.free, jnEig));
        end
    end

    for jnEig = 1:nphi
        vv = adjV(:, jnEig);
        adj(:, jnEig) = dEK .* sum((U(CMat)*KE) .* vv(CMat), 2);
    end
    clear vv
    dmu = -(pDGp(:, 1:nphi) + mu(1:nphi)' .* pDKp(:, 1:nphi) - adj(:, 1:nphi));

else
    for j = 1:nphi
        t = phi(:, j);
        pDKp(:, j) = dEK .* sum((t(CMat)*KE) .* t(CMat), 2);
        p = t(a1).*t(a2) + t(a1+1).*t(a2+1);
        pDGp(:, j) = sum(dkeG .* p, 2);
        tmp = zeros(NDOF, 1);
        for iU = 1:8
            tmp(CMat(:, iU)) = tmp(CMat(:, iU)) + (EG .* p) * dZdu(:, iU);
        end
        pDGDUp(:, j) = tmp;
    end
    clear tmp p

    for jnEig = 1:nphi
        [adjV(FEM.free, jnEig), ~, ~, ~] = ...
            agmg(K(FEM.free, FEM.free), full(pDGDUp(FEM.free, jnEig)), ...
            1, 1e-6, 800, 0, adjV(FEM.free, jnEig));
    end

    for jnEig = 1:nphi
        vv = adjV(:, jnEig);
        adj(:, jnEig) = dEK .* sum((U(CMat)*KE) .* vv(CMat), 2);
    end
    clear vv
    dmu = -(pDGp(:, 1:nphi) + mu(1:nphi)' .* pDKp(:, 1:nphi) - adj(:, 1:nphi));
end

end
