function [RB, info] = podKInner(S, K, minModes, energyThreshold, relTol)
%PODKINNER Form a stiffness-orthonormal basis from displacement snapshots.
% K must be SPD on exactly the same (usually free) degrees of freedom as S.
    if nargin < 3, minModes = 1; end
    if nargin < 4, energyThreshold = .9999; end
    if nargin < 5, relTol = 1e-10; end
    if isempty(S) || size(K,1) ~= size(S,1) || size(K,2) ~= size(S,1)
        error('tb:podKInner:Dimension','Snapshot and K dimensions disagree.');
    end
    if any(~isfinite(S(:))) || ~isreal(S)
        error('tb:podKInner:Snapshot','Snapshot must be real and finite.');
    end
    C = S' * (K*S); C = (C+C')/2;
    [V,D] = eig(full(C));
    [d,order] = sort(real(diag(D)), 'descend');
    if isempty(d) || d(1) <= 0 || ~isfinite(d(1))
        error('tb:podKInner:Rank','Snapshot has no positive stiffness energy.');
    end
    positive = d > max(relTol*d(1), eps(d(1))*size(C,1));
    rankS = nnz(positive);
    if rankS < minModes
        error('tb:podKInner:Rank','Only %d independent directions; require %d.',rankS,minModes);
    end
    ratio = cumsum(max(d(1:rankS),0))/sum(d(1:rankS));
    r = max(minModes, find(ratio >= energyThreshold,1,'first'));
    Vr = V(:,order(1:r));
    RB = S * (Vr ./ sqrt(d(1:r))');
    info = struct('rank',rankS,'selected',r,'energyRatio',ratio, ...
        'orthogonalityError',norm(RB'*(K*RB)-eye(r),'fro'));
end
