function testRefactorSmoke()
%TESTREFACTORSMOKE Lightweight algebraic regression; no full FEM run.
    root = fileparts(mfilename('fullpath'));
    addpath(root);
    K = diag(2:7);
    G = -K*diag([5,4,3,2,1,0.5]);
    [basis,podInfo] = tb.podKInner(eye(6),K,2,0.9999,1e-10);
    assert(podInfo.orthogonalityError < 1e-10);
    [mu,~,res] = tb.ritzEigen(K,G,basis,2);
    assert(norm(mu-[5;4]) < 1e-9 && max(res) < 1e-10);

    fem.free = (1:6)';
    cfg = struct('eigMethod','pod','TestEigen',5,'nEig',2,'nl',1, ...
        'solver',struct('podUseAgmg',false,'podResidualThreshold',1e-8));
    [out,state] = tb.solveBuckling(cfg,fem,K,G,{},speye(6),struct(),ones(3,1));
    assert(out.rebuilt && norm(out.mu(1:2)-[5;4])<1e-9);
    [out,state] = tb.solveBuckling(cfg,fem,K,G,{},speye(6),state,ones(3,1)); %#ok<ASGLU>
    assert(~out.rebuilt && norm(out.mu(1:2)-[5;4])<1e-9);

    cfg.dispMethod = 'cholesky';
    F = ones(6,1);
    [U,~,~,~] = tb.solveDisplacement(cfg,fem,K,F,zeros(6,1), ...
        ones(3,1),ones(3,1),struct());
    assert(norm(K*U-F)<1e-12);

    cfg.dispMethod = 'mgcg'; cfg.nl = 2;
    cfg.EVoid = 0; cfg.ESolid = 1; cfg.penalK = 1;
    km = diag([2,3,2,3]); fm = ones(4,1);
    fem4.free = (1:4)';
    mg = struct('Pu',{{speye(4)}},'Null',speye(4), ...
        'KE',diag([2,3]),'edofMat',[1,2;3,4]);
    [u,st,~,info] = tb.solveDisplacement(cfg,fem4,km,fm,zeros(4,1), ...
        ones(2,1),ones(2,1),struct(),mg);
    assert(info.rebuilt && norm(km*u-fm)<1e-8);
    [~,st,~,info] = tb.solveDisplacement(cfg,fem4,km,fm,u, ...
        ones(2,1),ones(2,1),st,mg);
    assert(~info.rebuilt);
    [~,~,~,info] = tb.solveDisplacement(cfg,fem4,km,fm,u, ...
        [.1;1],ones(2,1),st,mg);
    assert(info.rebuilt);
    disp('REFACTOR_SMOKE_PASS');
end
