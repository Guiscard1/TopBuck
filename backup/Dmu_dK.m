
function [dmu,adjV]=Dmu_dK(FEM,OPT,K,dK,CMat,NDOF,dEG,dEK,EG,dZdu,phi,Z,KE,a1,a2,t2ind,mu,RealnEig,adjV,U)

[pDGp,pDKp,adj]=deal(zeros(FEM.NumElement,RealnEig));
[pDGDUp]=deal(zeros(FEM.nDof,RealnEig));
dkeG = dEG.*Z;                                                           % x-derivative of Ge
dkeG(:,t2ind) = 2*dkeG(:,t2ind);

if OPT.dim==3
    for j = 1:RealnEig     % OPT.loop on the eigenvalues included in the optimization
        % 1) ------ Term due to the elastic stiffness matrix (phi'*dK/dx*phi)
        t = phi(:,j);
        pDKp(:,j) = dEK.*sum((t(CMat)*KE).*t(CMat),2);
        % 2) --------- (phi'*dG/dx*phi)--------------

        p = t(a1).*t(a2)+t(a1+1).*t(a2+1)+t(a1+2).*t(a2+2);
        pDGp(:,j) = sum(dkeG.*p,2);
        % 3) ----------------------------------------- Setup of adjoint loads
        tmp = zeros(NDOF,1);
        for iU=1:24
            tmp(CMat(:,iU)) = tmp(CMat(:,iU))+(EG.*p)*dZdu(:,iU);
        end
        pDGDUp(:,j) = tmp;
    end
    % clear tmp p
    adjV(FEM.free,1:size(pDGDUp,2)) = dK \ pDGDUp(FEM.free,:);
    % adjV(FEM.free,:) = R \ (R' \ ( pDGDUp(FEM.free,:)));
    % [~, ~, adjV] = block_mgcg(K_MutiGrid, pDGDUp, adjV, Pu, OPT.nl);
    for jnEig = 1 : RealnEig
        % [adjV(FEM.free,jnEig),~,~] = PCG(K(FEM.free,FEM.free),pDGDUp(FEM.free,jnEig));

        % [~,~,adjV(:,jnEig)] = mgcg(K_MutiGrid,pDGDUp(:,jnEig),adjV(:,jnEig),Pu,OPT.nl);

        % [adjV(FEM.free,jnEig), ~, ~, ~] = ...
        %     agmg(K(FEM.free,FEM.free), full(pDGDUp(FEM.free,jnEig)),  1, 1e-6, 800, 0);


        vv = adjV(:,jnEig);
        adj(:,jnEig) = dEK.*sum((U(CMat)*KE).*vv(CMat),2);
    end
    clear vv
    dmu = -(pDGp(:,1:RealnEig )+mu(1:RealnEig )'.*pDKp(:,1:RealnEig )-adj(:,1:RealnEig ));


else
    for j = 1:RealnEig     % OPT.loop on the eigenvalues included in the optimization
        % 1) ------ Term due to the elastic stiffness matrix (phi'*dK/dx*phi)
        t = phi(:,j);
        pDKp(:,j) = dEK.*sum((t(CMat)*KE).*t(CMat),2);
        % 2) --------- (phi'*dG/dx*phi)--------------

        p = t(a1).*t(a2)+t(a1+1).*t(a2+1);
        pDGp(:,j) = sum(dkeG.*p,2);
        % 3) ----------------------------------------- Setup of adjoint loads
        tmp = zeros(NDOF,1);
        for iU=1:8
            tmp(CMat(:,iU)) = tmp(CMat(:,iU))+(EG.*p)*dZdu(:,iU);
        end
        pDGDUp(:,j) = tmp;
    end
    clear tmp p
    % adjV(FEM.free,:) = dK \ pDGDUp(FEM.free,:);
    % adjV(FEM.free,:) = R \ (R' \ ( pDGDUp(FEM.free,:)));
    % [~, ~, adjV] = block_mgcg(K_MutiGrid, pDGDUp, adjV, Pu, OPT.nl);
    for jnEig = 1 : RealnEig
        % [adjV(FEM.free,jnEig),~,~] = PCG(K(FEM.free,FEM.free),pDGDUp(FEM.free,jnEig));
        % [~,~,adjV(:,jnEig)] = mgcg(K_MutiGrid,pDGDUp(:,jnEig),adjV(:,jnEig),Pu,OPT.nl);

        [adjV(FEM.free,jnEig), ~, ~, ~] = ...
            agmg(K(FEM.free,FEM.free), full(pDGDUp(FEM.free,jnEig)),  1, 1e-6, 800, 0, adjV(FEM.free,jnEig));

        vv = adjV(:,jnEig);
        adj(:,jnEig) = dEK.*sum((U(CMat)*KE).*vv(CMat),2);
    end
    clear vv
    dmu = -(pDGp(:,1:RealnEig )+mu(1:RealnEig )'.*pDKp(:,1:RealnEig )-adj(:,1:RealnEig ));

end

end
