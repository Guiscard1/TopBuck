function [out,state] = solveBuckling(cfg,FEM,K,G,Pu,Null,state,x)
%SOLVEBUCKLING Solve G*phi = -mu*K*phi on free degrees of freedom.
%   [out,state] = tb.solveBuckling(cfg,FEM,K,G,Pu,Null,state,xPhys)
%   out.mu contains positive inverse buckling factors (descending), out.phi
%   contains corresponding full-DOF K-normalized modes. out.residual is the
%   relative residual per mode; realCount is min(nEig,number of positive modes).
%   POD rebuilds from deterministic multilevel/full eigenmodes, never random
%   snapshots; rebuild only on first use, design change or penalization change.
%   A large Ritz residual falls back to full modes for the current call only.
    if nargin < 7 || isempty(state), state = struct(); end
    if nargin < 8, x = []; end
    if ~isfield(state,'rbNeedsRebuild'), state.rbNeedsRebuild = true; end
    if ~isfield(state,'xRefRB'), state.xRefRB = []; end
    if ~isfield(state,'prevPhiFree'), state.prevPhiFree = []; end
    if ~isfield(state,'RBFree'), state.RBFree = []; end
    if isfield(cfg,'solver') && ~isempty(cfg.solver), solver = cfg.solver;
    else, solver = struct(); end
    cosThreshold = setting(solver,'podDesignCosThreshold',0.9996);
    resThreshold = setting(solver,'podResidualThreshold',1e-3);
    energyThreshold = setting(solver,'podEnergyThreshold',0.9999);
    relTol = setting(solver,'podRelativeTolerance',1e-10);
    free = FEM.free(:);
    nDof = size(K,1);
    Kf = K(free,free);
    Gf = G(free,free);
    nRequested = min(cfg.TestEigen,numel(free));
    if nRequested < 1 || cfg.nEig < 1
        error('tb:solveBuckling:Modes','At least one eigenmode is required.');
    end
    rebuilt = false;
    switch lower(char(cfg.eigMethod))
        case 'full'
            [mu,phiFree,residual] = fullModes(Kf,Gf,nRequested);
        case 'multilevel'
            [mu,phiFree,residual] = multilevelModes(cfg,FEM,K,G,Pu,Null,Kf,Gf,nRequested);
        case 'pod'
            if isempty(x) || (isfield(FEM,'NumElement') && numel(x) ~= FEM.NumElement)
                error('tb:solveBuckling:Design','POD requires the current physical design.');
            end
            if any(~isfinite(x(:))) || ~isreal(x)
                error('tb:solveBuckling:Design','Physical design must be real and finite.');
            end
            ref = state.xRefRB;
            hasReference = ~isempty(ref) && numel(ref)==numel(x) && ...
                isreal(ref) && all(isfinite(ref(:)));
            hasBasis = ~isempty(state.RBFree) && size(state.RBFree,1)==numel(free);
            designChanged = false;
            if hasReference && hasBasis
                refNorm = norm(ref(:));
                currentNorm = norm(x(:));
                if refNorm == 0 || currentNorm == 0
                    designChanged = refNorm ~= currentNorm;
                else
                    designCos = (ref(:)'*x(:))/(refNorm*currentNorm);
                    designChanged = designCos < cosThreshold;
                end
            end
            rebuild = state.rbNeedsRebuild || ~hasReference || ~hasBasis || designChanged;

            if rebuild
                rebuilt = true;
                try
                    [~,source,~] = multilevelModes(cfg,FEM,K,G,Pu,Null,Kf,Gf,nRequested);
                    if size(source,2) < min(cfg.nEig,nRequested)
                        error('tb:solveBuckling:InsufficientModes','Too few positive multilevel modes.');
                    end
                catch ME
                    warning('tb:solveBuckling:FullFallback', ...
                        'Multilevel snapshot generation failed (%s); using full modes.',ME.message);
                    [~,source,~] = fullModes(Kf,Gf,nRequested);
                end
                snapshots = source;
                if ~isempty(state.prevPhiFree) && size(state.prevPhiFree,1)==numel(free)
                    snapshots = [snapshots,state.prevPhiFree];
                end
                minBasis = min(cfg.nEig,nRequested);
                try
                    [state.RBFree,~] = tb.podKInner(snapshots,Kf,minBasis,energyThreshold,relTol);
                catch ME
                    % Stale/linearly dependent snapshots must not prevent a solve.
                    warning('tb:solveBuckling:SnapshotFallback', ...
                        'POD snapshots failed (%s); using full modes.',ME.message);
                    [~,source,~] = fullModes(Kf,Gf,nRequested);
                    [state.RBFree,~] = tb.podKInner(source,Kf,minBasis,energyThreshold,relTol);
                end
                state.xRefRB = x;
                state.rbNeedsRebuild = false;
            else
                % Inverse iteration on the *current* operator, then K-inner
                % orthogonalize before symmetric Ritz projection.
                GRB = Gf*state.RBFree;
                if setting(solver,'podUseAgmg',false)
                    if ~ismember(exist('agmg','file'),[2,3])
                        error('tb:solveBuckling:AgmgUnavailable','POD inverse iteration requires agmg.');
                    end
                    updated = zeros(size(GRB));
                    for j=1:size(GRB,2)
                        [updated(:,j),~,~,~] = agmg(Kf,full(GRB(:,j)),1, ...
                            setting(solver,'amgTolerance',1e-6), ...
                            setting(solver,'amgMaxIterations',800),0);
                    end
                else
                    dK = decomposition(Kf,'chol','lower');
                    updated = dK \ GRB;
                end
                try
                    [state.RBFree,~] = tb.podKInner(updated,Kf, ...
                        min(cfg.nEig,size(updated,2)),1,relTol);
                catch
                    [mu,phiFree,residual] = fullModes(Kf,Gf,nRequested);
                    out = package(mu,phiFree,residual,free,nDof,cfg.nEig,false);
                    state.prevPhiFree = phiFree;
                    if numel(mu) < min(cfg.nEig,nRequested)
                        error('tb:solveBuckling:InsufficientModes','POD fallback found too few positive modes.');
                    end
                    return
                end
            end
            [mu,phiFree,residual] = tb.ritzEigen(Kf,Gf,state.RBFree, ...
                min(nRequested,size(state.RBFree,2)));
            positive = isfinite(mu) & mu > 0;
            mu = mu(positive);
            phiFree = phiFree(:,positive);
            residual = residual(positive);
            state.prevPhiFree = phiFree;
            if numel(mu) < min(cfg.nEig,nRequested) || ...
                    any(~isfinite(residual)) || ...
                    any(residual(1:min(cfg.nEig,numel(residual))) > resThreshold)
                warning('tb:solveBuckling:ResidualFallback', ...
                    'POD residual exceeds threshold; using full modes this iteration.');
                [mu,phiFree,residual] = fullModes(Kf,Gf,nRequested);
                state.prevPhiFree = phiFree;
            end
        otherwise
            error('tb:solveBuckling:Method','Unknown eigenmethod: %s',char(cfg.eigMethod));
    end
    if numel(mu) < min(cfg.nEig,nRequested)
        error('tb:solveBuckling:InsufficientModes', ...
            'Require %d positive modes, but only %d were found.',min(cfg.nEig,nRequested),numel(mu));
    end
    out = package(mu,phiFree,residual,free,nDof,cfg.nEig,rebuilt);
end

function value = setting(s,name,default)
    if isfield(s,name) && ~isempty(s.(name)), value = s.(name);
    else, value = default; end
end

function out = package(mu,phiFree,residual,free,nDof,nEig,rebuilt)
    out.mu = mu(:);
    out.phi = zeros(nDof,numel(mu));
    out.phi(free,:) = phiFree;
    out.realCount = min(nEig,numel(mu));
    out.residual = residual(:);
    out.rebuilt = rebuilt;
end

function [mu,phi,residual] = fullModes(Kf,Gf,k)
    n = size(Kf,1);
    if k >= n-1
        [V,D] = eig(full((Gf+Gf')/2),full((Kf+Kf')/2));
    else
        try
            [V,D] = eigs(Gf,Kf,k,'smallestreal');
        catch
            % Operator form retains compatibility with MATLAB eigs variants.
            dK = decomposition(Kf,'chol','lower');
            [V,D] = eigs(@(v)dK\(Gf*v),n,k,'sa');
        end
    end
    eigvals = diag(D);
    valid = isfinite(eigvals) & abs(imag(eigvals)) <= 1e-9*max(1,abs(real(eigvals)));
    eigvals = real(eigvals(valid)); V = real(V(:,valid));
    [mu,idx] = sort(-eigvals,'descend');
    positive = mu > 0;
    mu = mu(positive); idx = idx(positive);
    count = min(k,numel(mu));
    mu = mu(1:count); phi = V(:,idx(1:count));
    if count > 0
        knorm = sqrt(real(sum(conj(phi).*(Kf*phi),1)));
        phi = phi./knorm;
    end
    residual = modeResidual(Kf,Gf,mu,phi);
end

function [mu,phi,residual] = multilevelModes(cfg,FEM,K,G,Pu,Null,Kf,Gf,k)
    nl = cfg.nl;
    hierarchy = cell(nl,1);
    hierarchy{1} = Null'*K*Null - (Null-speye(size(K,1)));
    for level=1:nl-1
        hierarchy{level+1} = Pu{level}'*(hierarchy{level}*Pu{level});
    end
    if isfield(cfg,'CoarseSmooth'), smooth = cfg.CoarseSmooth;
    else, smooth = 'gmres'; end
    if isfield(cfg,'soomthIter'), iterations = cfg.soomthIter;
    else, iterations = 20; end
    [mu,phiFull] = MultiLevelEigen(hierarchy,G,Null,Pu,nl,FEM.free, ...
        size(K,1),smooth,k,iterations);
    mu = mu(:);
    good = isfinite(mu) & isreal(mu) & mu>0;
    mu = real(mu(good));
    phi = phiFull(FEM.free,good);
    [mu,order] = sort(mu,'descend'); phi = phi(:,order);
    if ~isempty(mu)
        knorm = sqrt(real(sum(conj(phi).*(Kf*phi),1)));
        phi = phi./knorm;
    end
    residual = modeResidual(Kf,Gf,mu,phi);
end

function residual = modeResidual(Kf,Gf,mu,phi)
    if isempty(mu), residual = zeros(0,1); return; end
    kp = Kf*phi; gp = Gf*phi;
    numerator = vecnorm(gp+kp.*mu',2,1);
    denominator = vecnorm(gp,2,1)+abs(mu').*vecnorm(kp,2,1);
    residual = (numerator./max(denominator,eps))';
end
