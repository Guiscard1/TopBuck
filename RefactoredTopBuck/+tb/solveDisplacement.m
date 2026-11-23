function [U, state, dK, info] = solveDisplacement(cfg, FEM, K, F, U, x, xPhys, state, mg)
%SOLVEDISPLACEMENT Solve one displacement step with explicit persistent state.
%   [U,state,dK,info] = tb.solveDisplacement(cfg,FEM,K,F,U,x,xPhys,state,mg)
%   cfg: fields dispMethod ('cholesky'|'mgcg'|'agmg'), nl, EVoid,
%        ESolid, penalK; cfg.solver optionally supplies mgcgTolerance (1e-10),
%        mgcgMaxIterations (100), mgcgDesignCosThreshold (0.9996),
%        amgTolerance (1e-6), amgMaxIterations (800).
%   FEM: free DOF indices; K: assembled global stiffness; F: global load;
%   U: previous full global displacement (zeros initially); x: current design;
%   xPhys: current projected density. state: [] initially, then pass back
%   unchanged except through this function; state.xRefDisp, Kpre, Lfac,
%   Ufac, count, hasDisplacementPreconditioner are maintained explicitly.
%   mg (required only for 'mgcg'): Pu (interpolation cell), Null (diagonal
%   free-DOF projector), KE (element stiffness), edofMat (FEM.cMat).
%   dK is a decomposition only for 'cholesky', [] otherwise. info records
%   design cosine, angle, whether MGCG rebuilt, CG steps/residual and time.
%   First MGCG call ALWAYS rebuilds the hierarchy regardless of xRefDisp.
%
%   Example: state = struct(); U = zeros(FEM.nDof,1);
%     mg = struct('Pu',{Pu},'Null',Null,'KE',KE,'edofMat',FEM.cMat);
%     [U,state,dK,info] = tb.solveDisplacement(cfg,FEM,K,F,U,x,xPhys,state,mg);
%     % On the next iteration pass the returned U and state as inputs.

    if nargin < 8 || isempty(state), state = struct(); end
    if nargin < 9, mg = struct(); end
    if ~isfield(state,'xRefDisp'), state.xRefDisp = []; end
    if ~isfield(state,'Kpre'), state.Kpre = []; end
    if ~isfield(state,'Lfac'), state.Lfac = []; end
    if ~isfield(state,'Ufac'), state.Ufac = []; end
    if ~isfield(state,'count'), state.count = 49; end
    if ~isfield(state,'hasDisplacementPreconditioner')
        state.hasDisplacementPreconditioner = false;
    end

    % Legacy cosine is computed before each solve, against the last detailed
    % MGCG solve (or the preceding direct/AGMG solve), not the last iteration.
    cosVD = NaN;
    if ~isempty(state.xRefDisp)
        cosVD = (state.xRefDisp(:)' * x(:)) / ...
            (norm(state.xRefDisp(:)) * norm(x(:)));
    end
    info = struct('cosVD',cosVD,'angleVD',acos(cosVD), ...
        'rebuilt',false,'iterations',[],'relres',[],'elapsed',[]);
    dK = [];
    started = tic;
    switch lower(char(cfg.dispMethod))
        case 'cholesky'
            dK = decomposition(K(FEM.free,FEM.free),'chol','lower');
            U(FEM.free) = dK \ F(FEM.free,1);
            state.xRefDisp = x;

        case 'mgcg'
            nl = cfg.nl;
            Pu = mg.Pu;
            Null = mg.Null;
            if isfield(cfg,'solver'), solver = cfg.solver; else, solver = struct(); end
            if isfield(solver,'mgcgDesignCosThreshold')
                cosThreshold = solver.mgcgDesignCosThreshold;
            else
                cosThreshold = 0.9996;
            end
            if isfield(solver,'mgcgTolerance')
                cgTol = solver.mgcgTolerance;
            else
                cgTol = 1e-10;
            end
            if isfield(solver,'mgcgMaxIterations')
                cgMax = solver.mgcgMaxIterations;
            else
                cgMax = 100;
            end
            fprintf('U-AngleVD:%.4f AngleVDTh:%.4f ',info.angleVD,acos(cosThreshold));
            % No random xPre is required: the first solve must build Kpre.
            rebuild = ~state.hasDisplacementPreconditioner || ...
                isempty(state.Kpre) || isempty(state.Lfac) || ...
                isempty(state.Ufac) || cosVD < cosThreshold;
            if rebuild
                fprintf('详细计算\n');
                state.Kpre = cell(nl,1);
                state.Kpre{1,1} = K;
                nDof = size(K,1);
                state.Kpre{1,1} = Null' * state.Kpre{1,1} * Null - ...
                    (Null - speye(nDof,nDof));
                for l = 1:nl-1
                    state.Kpre{l+1,1} = Pu{l,1}' * (state.Kpre{l,1} * Pu{l,1});
                end
                state.Lfac = chol(state.Kpre{nl,1},'lower');
                state.Ufac = state.Lfac';
                [info.iterations,info.relres,U] = mgcg(state.Kpre{1,1},F,U, ...
                    state.Kpre,state.Lfac,state.Ufac,Pu,nl,1,cgTol,cgMax);
                state.count = 0;
                state.xRefDisp = x;
                state.hasDisplacementPreconditioner = true;
                info.rebuilt = true;
            else
                fprintf('简略计算\n');
                [info.iterations,info.relres,U] = mgcgMatrixFree(F,U, ...
                    state.Kpre,state.Lfac,state.Ufac,Pu,nl,1,1e-3,5, ...
                    mg.KE,mg.edofMat,cfg.EVoid,cfg.ESolid,xPhys,cfg.penalK,Null);
                state.count = state.count + 1;
            end

        case 'agmg'
            if isfield(cfg,'solver'), solver = cfg.solver; else, solver = struct(); end
            if isfield(solver,'amgTolerance'), amgTol = solver.amgTolerance;
            else, amgTol = 1e-6; end
            if isfield(solver,'amgMaxIterations'), amgMax = solver.amgMaxIterations;
            else, amgMax = 800; end
            [U(FEM.free),~,~,~] = agmg(K(FEM.free,FEM.free), ...
                full(F(FEM.free)),1,amgTol,amgMax,0,U(FEM.free));
            state.xRefDisp = x;

        otherwise
            error('TopBuck:InvalidDispMethod','Unknown displacement method: %s',cfg.dispMethod);
    end
    info.elapsed = toc(started);
end

function [i,relres,u] = mgcgMatrixFree(b,u,Apre,Lfac,Ufac,Pu,nl,nswp,tol,maxiter, ...
    KE,edofMat,Emin,E0,xPhys,penal,Null)
    xPhys24 = repmat(xPhys(:),1,size(edofMat,2));
    Evals = Emin + xPhys24.^penal * (E0-Emin);
    Auvals = u(edofMat) * KE;
    Auvals = Evals .* Auvals;
    Au = Null * sparse(edofMat,1,Auvals);
    r = b - Au;
    res0 = norm(b);
    if res0 == 0
        i = 0; relres = 0; u(:) = 0;
        return
    end
    if norm(r) <= tol*res0
        i = 0; relres = norm(r)/res0;
        return
    end
    omega = 0.6;
    invD = cell(nl-1,1);
    for l = 1:nl-1
        invD{l,1} = 1 ./ spdiags(Apre{l,1},0);
    end
    for i = 1:1e6
        z = VCycle(Apre,r,Lfac,Ufac,Pu,1,nl,invD,omega,nswp);
        rz = r' * z;
        if i == 1
            p = z;
        else
            beta = rz / rzold;
            p = beta * p + z;
        end
        Apvals = p(edofMat) * KE;
        Apvals = Evals .* Apvals;
        Ap = Null * sparse(edofMat,1,Apvals);
        pAp = p' * Ap;
        if ~isfinite(pAp) || pAp <= 0
            error('TopBuck:MGCGCurvature','MGCG detected nonpositive or invalid curvature.');
        end
        alpha = rz / pAp;
        u = u + alpha * p;
        r = r - alpha * Ap;
        rzold = rz;
        relres = norm(r) / res0;
        if (relres < tol || i >= maxiter)
            break
        end
    end
end

function z = VCycle(A,r,Lfac,Ufac,Pu,l,nl,invD,omega,nswp)
    z = 0 * r;
    if (l == nl)
        z = Ufac \ (Lfac \ r);
    else
        z = smthdmpjac(z,A{l,1},r,invD{l,1},omega,nswp);
        Az = A{l,1} * z;
        d = r - Az;
        dh2 = Pu{l,1}' * d;
        vh2 = VCycle(A,dh2,Lfac,Ufac,Pu,l+1,nl,invD,omega,nswp);
        v = Pu{l,1} * vh2;
        z = z + v;
        z = smthdmpjac(z,A{l,1},r,invD{l,1},omega,nswp);
    end
end

function u = smthdmpjac(u,A,b,invD,omega,nswp)
    for i = 1:nswp
        Au = A * u;
        r = b - Au;
        u = u + omega * (invD .* r);
    end
end

function [i,relres,u] = mgcg(A,b,u,Apre,Lfac,Ufac,Pu,nl,nswp,tol,maxiter)
    r = b - A * u;
    res0 = norm(b);
    if res0 == 0
        i = 0; relres = 0; u(:) = 0;
        return
    end
    if norm(r) <= tol*res0
        i = 0; relres = norm(r)/res0;
        return
    end
    omega = 0.6;
    invD = cell(nl-1,1);
    for l = 1:nl-1
        invD{l,1} = 1 ./ spdiags(Apre{l,1},0);
    end
    for i = 1:1e6
        z = VCycle(Apre,r,Lfac,Ufac,Pu,1,nl,invD,omega,nswp);
        rz = r' * z;
        if i == 1
            p = z;
        else
            beta = rz / rzold;
            p = beta * p + z;
        end
        Ap = A * p;
        pAp = p' * Ap;
        if ~isfinite(pAp) || pAp <= 0
            error('TopBuck:MGCGCurvature','MGCG detected nonpositive or invalid curvature.');
        end
        alpha = rz / pAp;
        u = u + alpha * p;
        r = r - alpha * Ap;
        rzold = rz;
        relres = norm(r) / res0;
        if (relres < tol || i >= maxiter)
            break
        end
    end
end
