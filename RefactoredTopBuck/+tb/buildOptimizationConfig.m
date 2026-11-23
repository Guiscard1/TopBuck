function [OPT,GcMMA] = buildOptimizationConfig(cfg)
%BUILDOPTIMIZATIONCONFIG Assemble case and continuation settings in one place.
    OPT = struct();
    OPT.AggregationFunction = 'Pnorm';
    OPT.PNpAgg = 8; OPT.maxPNpAgg = 24;
    OPT.LowDensityLocalModeFlat = false;
    OPT.CoarseSmooth = 'gmres';
    OPT.Geometry = cfg.caseName;
    OPT.dim = cfg.dim;
    OPT.nelx = cfg.nelx; OPT.nely = cfg.nely; OPT.nelz = cfg.nelz;
    OPT.nl = cfg.nl;
    OPT.nEig = cfg.nEig; OPT.TestEigen = cfg.TestEigen;
    switch cfg.caseName
        case 'CB'
            [OPT.Lx,OPT.Ly,OPT.Lz,OPT.ESolid,OPT.nu,OPT.FNumber] = ...
                deal(1,2,OPT.nelz,1,.3,1e-3);
            OPT.c0 = 0;
            OPT.volfrac = .3; OPT.cFactor = 3; OPT.BLF = 0;
        case 'MBB4'
            [OPT.Lx,OPT.Ly,OPT.Lz,OPT.ESolid,OPT.nu,OPT.FNumber] = ...
                deal(OPT.nelx,OPT.nely,OPT.nelz,1,.3,1);
            OPT.c0 = 2;
            OPT.volfrac = .1; OPT.cFactor = 4; OPT.BLF = 4;
        otherwise
            error('TopBuck:InvalidCase','Unsupported case.');
    end
    OPT.EVoid = OPT.ESolid * 1e-6;
    OPT.opt = cfg.optType;
    if cfg.hasBuckling
        OPT.beta = 2; OPT.penalK = 2;
        OPT.maxit = 750; OPT.LoopJudgeIter = 200;
        OPT.soomthIter = 100;
    else
        OPT.beta = 6; OPT.penalK = 3;
        OPT.maxit = 350; OPT.LoopJudgeIter = 100;
        OPT.soomthIter = 100;
    end
    OPT.penalG = OPT.penalK;
    OPT.maxKG = 6;
    OPT.rmin = 4 * OPT.Lx/OPT.nelx;
    OPT.rminEl = ceil(OPT.rmin*OPT.nelx/OPT.Lx);
    OPT.eta = .5;
    OPT.betaStart = 50; OPT.betaFactor = 2;
    OPT.betaloop = 50; OPT.maxbeta = 8;
    GcMMA = struct('move', .2);
end
