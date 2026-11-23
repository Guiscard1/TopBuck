function [mu, phi, residual, info] = ritzEigen(K, G, RB, nEig)
%RITZEIGEN Stable symmetric Galerkin projection, using G*phi=-mu*K*phi.
    if size(K,1)~=size(K,2) || ~isequal(size(K),size(G)) || size(RB,1)~=size(K,1)
        error('tb:ritzEigen:Dimensions','Inconsistent K, G and basis dimensions.');
    end
    if nEig < 1 || nEig > size(RB,2)
        error('tb:ritzEigen:Modes','Requested modes exceed basis dimension.');
    end
    KR = K*RB; GR = G*RB;
    Kr = (RB'*KR); Kr = (Kr+Kr')/2;
    Gr = (RB'*GR); Gr = (Gr+Gr')/2;
    [~,p] = chol(Kr);
    if p~=0, error('tb:ritzEigen:SingularBasis','Projected K is not positive definite.'); end
    [V,D] = eig(full(Gr),full(Kr));
    eigValues = diag(D);
    eigG = real(eigValues);
    if any(~isfinite(eigValues)) || ...
            any(abs(imag(eigValues)) > 1e-9*max(1,abs(eigG)))
        error('tb:ritzEigen:InvalidEigenvalues','Reduced eigenvalues are not real and finite.');
    end
    [allMu,order] = sort(-eigG,'descend');
    mu = allMu(1:nEig);
    coeff = V(:,order(1:nEig));
    scale = real(diag(coeff'*Kr*coeff));
    if any(scale<=0) || any(~isfinite(scale))
        error('tb:ritzEigen:Normalization','Invalid stiffness norm.');
    end
    coeff = coeff ./ sqrt(scale)';
    phi = RB*coeff;
    Kphi = KR*coeff; Gphi = GR*coeff;
    res = vecnorm(Gphi + Kphi.*mu',2,1);
    denom = vecnorm(Gphi,2,1) + abs(mu').*vecnorm(Kphi,2,1);
    residual = res ./ max(denom,eps);
    info = struct('absoluteResidual',res,'KOrthogonalityError', ...
        norm(phi'*(K*phi)-eye(nEig),'fro'),'projectedCondition',cond(full(Kr)));
end
