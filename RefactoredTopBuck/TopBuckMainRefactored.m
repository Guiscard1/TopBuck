function TopBuckMainRefactored(dispMethod, eigMethod, caseName, optType, Xinitial, runTag)
%TOPBUCKMAINREFACTORED Isolated, validated optimization entry point.
if nargin < 1 || isempty(dispMethod), dispMethod = 'cholesky'; end
if nargin < 2 || isempty(eigMethod), eigMethod = 'full'; end
if nargin < 3 || isempty(caseName), caseName = 'CB'; end
if nargin < 4 || isempty(optType), optType = 'BCV'; end
if nargin < 5, error('TopBuck:MissingInitialDesign','必须传入 Xinitial。'); end
if nargin < 6 || isempty(runTag), runTag = char(datetime('now','Format','yyyyMMdd_HHmmss')); end
args = tb.validateInput(dispMethod,eigMethod,caseName,optType,Xinitial,runTag);
cfg = tb.configure(args);
dispMethod = cfg.dispMethod; eigMethod = cfg.eigMethod;
caseName = cfg.caseName; optType = cfg.optType;
Xinitial = cfg.Xinitial; runTag = cfg.runTag;
rootDir = fileparts(fileparts(mfilename('fullpath')));
addpath(rootDir,fullfile(rootDir,'MMA&OC'),fullfile(rootDir,'Fem&An'), ...
    fullfile(rootDir,'SolveEigen'),fullfile(rootDir,'MGCG'), ...
    fullfile(rootDir,'agmg','Matlab'));

%% ========== 模型与求解参数 ==========
[OPT,GcMMA] = tb.buildOptimizationConfig(cfg);
expectedElements = OPT.nelx*OPT.nely*OPT.nelz;
if numel(Xinitial) ~= expectedElements
    error('TopBuck:InitialDesignSize','Xinitial 长度应为 %d，实际为 %d。', ...
        expectedElements,numel(Xinitial));
end
String = [optType, '_', caseName, '_', dispMethod, '_', eigMethod];

%% ========== 4. 文件路径与图形目录 ==========
OPT.PATH = fullfile(fileparts(mfilename('fullpath')),'RunFile', ...
    [caseName,'_',optType,'_',dispMethod,'_',eigMethod,'_',runTag]);
OPT.PATH_STL=fullfile(OPT.PATH, 'STL');
mkdir(OPT.PATH_STL);
currentTime_Start = datetime('now', 'Format', 'yyyy_MMdd_HH_mm_ss');
Path = OPT.PATH;

figureFolder = fullfile(Path, 'figure');
mkdir(figureFolder);
fig202 = figure(202);
set(fig202, 'Visible', 'off');
OPT.StressfigureFolder = fullfile(Path, 'Stressfigure');
mkdir(OPT.StressfigureFolder);

IteraionFileName = fullfile(Path, 'IterationInfo.txt');
fprintf('Path路径长度:%d\n', length(Path));

%% ========== 5. 聚合函数和投影函数设置 ==========
AggragateAPrjFunction;

%% ========== 6. 有限元分析 (FEM) ==========
FEMStartTime = tic;
if OPT.dim == 3
    [FEM, F, KeLowSys, KE, IkG, ~, ~, Iar, a1, a2] = FEAnalysis3D(OPT);
    t2ind = [2,3,4,5,6,7,8,10,11,12,13,14,15,17,18,19,20,21,23,24, ...
        25,26,28,29,30,32,33,35];
    indM2 = [1,4,7,10,13,16,19,22,76,79,82,85,88,91,94,151,154,...
        157,160,163,166,226,229,232,235,238,301,304,307,310,376,379,382,...
        451,454,526];
else
    [FEM, F, KeLowSys, KE, IkG, ~, ~, Iar, a1, a2] = FEAnalysis2D(OPT);
    t2ind = [2,3,4,6,7,9];
    indM2 = [1,3,5,7,19,21,23,37,39,55];
end
if numel(Xinitial) ~= FEM.NumElement
    error('TopBuck:InitialDesignSize','Xinitial 长度应为 %d，实际为 %d。', FEM.NumElement, numel(Xinitial));
end
if ~isempty(intersect(FEM.pasS,FEM.pasV))
    error('TopBuck:PassiveConflict','实体/空洞固定元素集合不能重叠。');
end
CMat = FEM.cMat;
NDOF = FEM.nDof;
FEMEndTime = toc(FEMStartTime);
disp("FEM Time")
disp(FEMEndTime)

%% ========== 7. 多重网格准备 ==========
Pu = cell(OPT.nl-1, 1);
needsMG = strcmp(dispMethod,'mgcg') || ...
    (any(OPT.opt=='B') && ~strcmp(eigMethod,'full'));
if needsMG && OPT.dim == 3
    for l = 1:OPT.nl-1
        Pu{l,1} = prepcoarse3D(OPT.nelz/2^(l-1), OPT.nely/2^(l-1), OPT.nelx/2^(l-1));
    end
elseif needsMG
    for l = 1:OPT.nl-1
        Pu{l,1} = prepcoarse2D(OPT.nelx/2^(l-1), OPT.nely/2^(l-1));
    end
end
N = ones(NDOF,1); N(FEM.fixed) = 0;
Null = spdiags(N, 0, NDOF, NDOF);

%% ========== 8. dGdU 矩阵计算（如需屈曲） ==========
if any(OPT.opt=='B')
    DGDUStartTime = tic;
    if OPT.dim == 3
        [dZdu, ~] = dGdUMartix3D(OPT, FEM, indM2, t2ind);
    else
        [dZdu, ~] = dGdUMartix2D(OPT, FEM, indM2, t2ind);
    end
    fprintf('DGDU Time: %.3f s\n',toc(DGDUStartTime));
end

%% ========== 9. 密度过滤设置 ==========
if OPT.dim == 3
    [H] = DenFilter(OPT.rmin, FEM.ElementCenXYZ);
else
    [H] = DenFilter(OPT.rmin, FEM.ElementCenXY);
end
% KEnum = numel(KE);

%% ========== 10. 初始化参数 ==========
[dEK, dEG, dV] = deal(zeros(FEM.NumElement,1));
[OPT.loop, ch] = deal(0, 1);
dV(FEM.act, 1) = 1 / FEM.NumElement;
U = zeros(FEM.nDof, 1);
adjV = zeros(FEM.nDof, OPT.TestEigen);
muVec = NaN(OPT.maxit, OPT.TestEigen);

%% ========== 11. 保存设置（预分配历史数组） ==========
TotallxPhy = zeros(FEM.NumElement, OPT.maxit);
TotallObjAConFunction = cell(OPT.maxit, 1);
TotallVaribleDiff = zeros(OPT.maxit, 1);
Totallbin01 = zeros(OPT.maxit, 1);

if any(OPT.opt=='B')
    OPT.np = 2;
    TotallLocalMode = cell(3, OPT.maxit);
    TotallRes1F = NaN(OPT.maxit, OPT.TestEigen);
    TotallminNumBasis = zeros(OPT.maxit, 1);
    if strcmp(eigMethod,'pod'), RB = []; end
end

solverState = cfg.state;
solverState.rbNeedsRebuild = true;
solverState.prevPhiFree = [];

%% ========== 12. 时间记录数组 ==========
IteraionInfoTime = zeros(OPT.maxit, 4);
iTime = 0;

%% ========== 13. 初始设计变量 ==========
x = Xinitial;
x(FEM.pasS) = 1;
x(FEM.pasV) = 0;
xPhys = x;

% 独立维护位移预条件器与 POD 基参考状态。
OPT.runTag = runTag;

%% ========== 14. 主优化循环 ==========
while OPT.loop < OPT.maxit && ch > 1e-6
    Loop_startTime = tic;
    OPT.loop = OPT.loop + 1;

    %% ===== 14.1 参数增长（PK, PG, Beta, PNpAgg） =====
    if OPT.loop >= 25 && mod(OPT.loop, 25) == 0
        oldPenalK = OPT.penalK;
        oldPenalG = OPT.penalG;
        OPT.penalK = min(OPT.maxKG, 0.25 + OPT.penalK);
        OPT.penalG = min(OPT.maxKG, 0.25 + OPT.penalG);
        solverState.rbNeedsRebuild = solverState.rbNeedsRebuild || ...
            OPT.penalK ~= oldPenalK || OPT.penalG ~= oldPenalG;
    end
    
    if (OPT.loop >= OPT.betaStart) && (mod(OPT.loop, OPT.betaloop) == 0) && (any(OPT.opt ~= 'B'))
        OPT.beta = min(OPT.maxbeta, OPT.betaFactor * OPT.beta);
    elseif (OPT.loop >= OPT.betaStart) && (mod(OPT.loop, OPT.betaloop) == 0) && (any(OPT.opt == 'B'))
        OPT.beta = min(OPT.maxbeta, 2 + OPT.beta);
    end

    fprintf("pK:%.2f pG:%.2f beta:%d\n", OPT.penalK, OPT.penalG, OPT.beta);
    if OPT.loop >= 30 && mod(OPT.loop, 20) == 0
        OPT.PNpAgg = min(OPT.maxPNpAgg, 0.5 + OPT.PNpAgg);
    end

    %% ===== 14.2 密度过滤和投影 =====
    xTilde = H' * x;
    xPhys(FEM.act) = xTilde(FEM.act);
    dxPhysdxTilde = reshape(dprj(xTilde(:), OPT.eta, OPT.beta), FEM.NumElement, 1);
    xPhys = prj(xPhys(:), OPT.eta, OPT.beta);
    TotallxPhy(:, OPT.loop) = xPhys(:);
    % 余弦指标在位移求解器内部对 xRefDisp 计算；POD 单独维护 xRefRB。

    %% ===== 14.3 杨氏模量插值（PK, PG） =====
    EK = OPT.EVoid + xPhys.^OPT.penalK * (OPT.ESolid - OPT.EVoid);
    dEK(FEM.act) = OPT.penalK .* xPhys(FEM.act).^(OPT.penalK-1) * (OPT.ESolid - OPT.EVoid);
    sK = reshape(KeLowSys(:) * EK', numel(KeLowSys) * FEM.NumElement, 1);

    EG = OPT.ESolid * xPhys.^OPT.penalG;
    dEG(FEM.act) = OPT.penalG * OPT.ESolid * xPhys(FEM.act).^(OPT.penalG-1);

    %% ===== 14.4 组装全局刚度矩阵 K =====
    K = fsparse(Iar(:,1), Iar(:,2), sK, [FEM.nDof, FEM.nDof]);
    K = K + K' - diag(diag(K));

    %% ===== 14.5 位移求解（按位移方法 dispMethod） =====
    mg = struct('Pu',{Pu},'Null',Null,'KE',KE,'edofMat',CMat);
    cfg.penalK = OPT.penalK; cfg.EVoid = OPT.EVoid; cfg.ESolid = OPT.ESolid;
    [U,solverState,dK,dispInfo] = tb.solveDisplacement( ...
        cfg,FEM,K,F,U,x,xPhys,solverState,mg);
    TotallVaribleDiff(OPT.loop,1) = dispInfo.cosVD;
    UTimeEnd = dispInfo.elapsed;
    fprintf('U时间：%f\n', UTimeEnd);

    %% ===== 14.6 计算应力 =====
    if OPT.dim == 3
        Stress = CentralStress3D(OPT, FEM, U);
    else
        Stress = CentralStress2D(OPT, FEM, U);
    end

    %% ===== 14.7 灵敏度分析 =====
    % 柔度
    if OPT.loop == 1 && OPT.c0 == 0, OPT.c0 = (F)' * U; end
    c = (F)' * U;
    gc = c ./ OPT.c0;
    dc = -dEK .* sum((U(FEM.cMat) * KE) .* U(FEM.cMat), 2);
    dgc = H' * (dxPhysdxTilde .* dc);
    dgc = dgc(:) ./ OPT.c0;

    % 屈曲部分（如需）
    if any(OPT.opt == 'B')
        %% 组装 G 矩阵
        GTime1 = tic;
        if OPT.dim == 3
            [Z, G] = GMatrix3D(FEM, EG, Stress, IkG);
        else
            [Z, G] = GMatrix2D(FEM, EG, Stress, IkG);
        end
        GTime = toc(GTime1);
        fprintf("G矩阵组装时间：%f\n", GTime);

        %% 求解特征值问题（按特征值方法 eigMethod）
        Eigenvalue_startTime = tic;
        cfg.nEig = OPT.nEig; cfg.TestEigen = OPT.TestEigen;
        cfg.nl = OPT.nl; cfg.CoarseSmooth = OPT.CoarseSmooth;
        cfg.soomthIter = OPT.soomthIter;
        [eigenResult,solverState] = tb.solveBuckling(cfg,FEM,K,G,Pu,Null,solverState,x);
        mu = eigenResult.mu;
        phi = eigenResult.phi;
        RealnEig = eigenResult.realCount;
        if strcmp(eigMethod,'pod')
            RB = zeros(FEM.nDof,size(solverState.RBFree,2));
            RB(FEM.free,:) = solverState.RBFree;
            TotallminNumBasis(OPT.loop,1) = size(RB,2);
        end
        nResidual = min(numel(eigenResult.residual),OPT.TestEigen);
        TotallRes1F(OPT.loop,1:nResidual) = eigenResult.residual(1:nResidual);
        if RealnEig < 1
            error('TopBuck:NoPositiveEigenvalue','当前迭代没有可用于屈曲约束的正特征值。');
        end
        fprintf('Eigen-λ:'); fprintf(' %.4f',1./mu(1:min(4,numel(mu)))); fprintf('\n');
        EigenvalueTime = toc(Eigenvalue_startTime);
        iTime = iTime + 1;
        IteraionInfoTime(OPT.loop, iTime) = EigenvalueTime;
        fprintf('特征值问题求解时间： %f 秒 \n', EigenvalueTime);
    
        %% 局部模态检测
        [~, LowDensityMode, SolidLocalMode, SIADLocalMode] = LocalModeTest(OPT, FEM, KE, phi, mu, EK, xPhys);
        if OPT.LowDensityLocalModeFlat && OPT.loop > 3
            RealModeIndice = setdiff(1:numel(mu), LowDensityMode);
            mu = mu(RealModeIndice);
            phi = phi(:, RealModeIndice);
            RealnEig = min(OPT.nEig, numel(RealModeIndice));
        end
        TotallLocalMode{1, OPT.loop} = LowDensityMode;
        TotallLocalMode{2, OPT.loop} = SolidLocalMode;
        TotallLocalMode{3, OPT.loop} = SIADLocalMode;
        fprintf("LowDensityMode个数:%d SolidLocalMode:%d SIADLocalMode:%d\n", ...
            numel(LowDensityMode), numel(SolidLocalMode), numel(SIADLocalMode));

        %% 特征值灵敏度（按特征值方法 eigMethod）
        % 局部模态判定后，仅计算实际进入聚合的模态灵敏度。
        if RealnEig < 1
            error('TopBuck:NoValidMode','局部模态过滤后没有有效屈曲模态。');
        end
        phiSensitivity = phi(:,1:RealnEig);
        muSensitivity = mu(1:RealnEig);
        Sensitivity_startTime = tic;
        switch eigMethod
            case 'full'
                if isempty(dK), dK = decomposition(K(FEM.free,FEM.free),'chol','lower'); end
                [dmu, adjV] = DmuEigen(FEM, OPT, K, dK, CMat, NDOF, dEG, dEK, EG, dZdu,...
                    phiSensitivity, Z, KE, a1, a2, t2ind, muSensitivity, adjV, U, 'direct');
            case {'multilevel', 'pod'}
                [dmu, adjV] = DmuEigen(FEM, OPT, K, [], CMat, NDOF, dEG, dEK, EG, dZdu,...
                    phiSensitivity, Z, KE, a1, a2, t2ind, muSensitivity, adjV, U, 'agmg');
        end
        BLFSensitivityTime = toc(Sensitivity_startTime);
        iTime = iTime + 1;
        IteraionInfoTime(OPT.loop, iTime) = BLFSensitivityTime;
        fprintf('特征值灵敏度求解时间： %f 秒 \n', BLFSensitivityTime);
        clear K G Stress

        %% 聚合特征值
        switch OPT.AggregationFunction
            case 'KS1'
                muAgg = fKS(OPT.KS1pAgg, mu(1:RealnEig));
                dmuAgg = dKS(OPT.KS1pAgg, mu(1:RealnEig), dmu(:,1:RealnEig));
            case 'Pnorm'
                muAgg = fPNormN(OPT.PNpAgg, mu(1:RealnEig));
                dmuAgg = dfPNormN(OPT.PNpAgg, mu(1:RealnEig), dmu(:,1:RealnEig));
        end
        muVec(OPT.loop, 1:min(numel(mu),OPT.TestEigen)) = mu(1:min(numel(mu),OPT.TestEigen))';
        if OPT.opt(1) == 'B'
            dgmu = H' * (dxPhysdxTilde .* (dmuAgg));
            dgmu = dgmu(:);
        elseif OPT.opt(2) == 'B' && OPT.opt(3) ~= 'B'
            gmuBLF = OPT.BLF * muAgg - 1;
            fprintf("muAgg:%.3e gmuBLF:%.3f\n", muAgg, gmuBLF);
            dgmuBLF = H' * (dxPhysdxTilde .* (dmuAgg * OPT.BLF));
            dgmuBLF = dgmuBLF(:);
        elseif OPT.opt(2) == 'B' && OPT.opt(3) == 'B'
            if RealnEig < 2
                error('TopBuck:InsufficientModes','双屈曲约束至少需要两阶有效模态。');
            end
            aa = (1.01.^(1-(1:numel(mu))))';
            mu = mu .* aa;
            muAgg1 = mu(1);
            dmuAgg1 = dmu(:,1);
            gmuBLF1 = OPT.BLF * muAgg1 - 1;
            dgmuBLF1 = H' * (dxPhysdxTilde .* (dmuAgg1 * OPT.BLF));
            dgmuBLF1 = dgmuBLF1(:);
            switch OPT.AggregationFunction
                case 'KS1'
                    muAgg2 = fKS(OPT.KS1pAgg, mu(2:RealnEig));
                    dmuAgg2 = dKS(OPT.KS1pAgg, mu(2:RealnEig), dmu(:,2:RealnEig));
                case 'Pnorm'
                    muAgg2 = fPNormN(OPT.PNpAgg, mu(2:RealnEig));
                    dmuAgg2 = dfPNormN(OPT.PNpAgg, mu(2:RealnEig), dmu(:,2:RealnEig));
            end
            gmuBLF2 = OPT.BLF * muAgg2 - 1;
            dgmuBLF2 = H' * (dxPhysdxTilde .* (dmuAgg2 * OPT.BLF));
            dgmuBLF2 = dgmuBLF2(:);
            fprintf("muAgg1:%.5f gmuBLF1:%.5f\nmuAgg2:%.5f gmuBLF2:%.5f\n", ...
                muAgg1, gmuBLF1, muAgg2, gmuBLF2);
        end
    end

    %% ===== 14.8 体积约束 =====
    gV = mean(xPhys(:)) / OPT.volfrac - 1;
    dgV = H' * (dxPhysdxTilde .* (dV / OPT.volfrac));
    dgV = dgV(:);

    %% ===== 14.9 目标与约束 =====
    problemData = struct('gc',gc,'dgc',dgc(:),'gV',gV,'dgV',dgV(:), ...
        'volume',mean(xPhys(:)), ...
        'dVolume',H'*(dxPhysdxTilde.*dV));
    if any(OPT.opt=='B')
        problemData.muAgg = muAgg;
        if ismember(OPT.opt,{'BCV','BV'})
            problemData.dgmu = dgmu(:);
        elseif ismember(OPT.opt,{'VBC','CBV'})
            problemData.gmuBLF = gmuBLF;
            problemData.dgmuBLF = dgmuBLF(:);
        else
            problemData.gmuBLF1 = gmuBLF1;
            problemData.dgmuBLF1 = dgmuBLF1(:);
            problemData.gmuBLF2 = gmuBLF2;
            problemData.dgmuBLF2 = dgmuBLF2(:);
        end
    end
    [g0,dg0,g1,dg1] = tb.assembleOptimizationProblem(OPT,problemData);
    TotallObjAConFunction{OPT.loop, 1} = [g0, g1'];

    %% ===== 14.10 对称性处理 =====
    [dg0,dg1,xPhys] = tb.applySymmetry(OPT,xPhys,dg0,dg1);

    %% ===== 14.11 更新设计变量（GCMMA） =====
    UpdateVaribel_startTime = tic;
    GcMMA.m = numel(g1);
    [x, GcMMA] = updateDesignGcMMA(OPT.loop, x, FEM.act, g0, dg0, g1, dg1, GcMMA);
    ch = GcMMA.ch;
    UpdateVaribelTime = toc(UpdateVaribel_startTime);
    iTime = iTime + 1;
    IteraionInfoTime(OPT.loop, iTime) = UpdateVaribelTime;
    fprintf('更新变量时间： %f 秒 \n', UpdateVaribelTime);

    %% ===== 14.12 打印迭代信息 =====
    if any(OPT.opt=='B'), lambda1 = 1/mu(1); else, lambda1 = NaN; end
    tb.logIteration(IteraionFileName,OPT,c,gc,lambda1,mean(xPhys),ch);

    %% ===== 14.13 绘图 =====
    % picTS = tic;
    if OPT.loop==1 || mod(OPT.loop ,10)==0
        set(0, 'CurrentFigure', fig202);
        clf(fig202);
        if OPT.dim == 3
            isovals = shiftdim(reshape(xPhys, OPT.nely, OPT.nelx, OPT.nelz), 2);
            isovals = smooth3(isovals, 'box', 1);
            patch(isosurface(isovals, 0.8), 'FaceColor', [0 0 1], 'EdgeColor', 'none');
            patch(isocaps(isovals, 0.8), 'FaceColor', [1 0 0], 'EdgeColor', 'none');
            view(3);
            view([19.8 -27.8])
            axis equal tight off; camlight;
        else
            x_plot = reshape(xPhys, OPT.nely, OPT.nelx);
            contourf(flipud(real(x_plot)), [0.5, 0.5]);
            colormap([0,0,0]); set(gcf, 'color', 'w');
            axis equal; axis off;
            rectangle('Position', [0.5, 0.5, OPT.nelx, OPT.nely], ...
                'EdgeColor', 'k', 'LineWidth', 1.5, 'LineStyle', '-');
            drawnow;
        end
        if isgraphics(fig202)
            if any(OPT.opt == 'B')
                imageFileName = sprintf('it-%i_c_%.3e_cf_%.3f_lam1_%.6f', OPT.loop, c, gc, 1./mu(1));
            else
                imageFileName = sprintf('it-%i_c_%.3e_cf_%.3f', OPT.loop, c, gc);
            end
            figurefilename = strcat(imageFileName, '.png');
            fullPath = fullfile(figureFolder, figurefilename);
            print(fig202, fullPath, '-dpng', '-r300');
        else
            error('图形句柄无效，无法保存');
        end

    end
    % picT = toc(picTS);
    % fprintf("画图时间:%f 秒\n", picT);
    %% ===== 14.14 循环计时与内存监控 =====
    LoopTime = toc(Loop_startTime);
    iTime = iTime + 1;
    IteraionInfoTime(OPT.loop, iTime) = LoopTime;
    fprintf("循环求解时间:%f 秒\n", LoopTime);
    iTime = 0;
    [usr, sys] = memory;
    fprintf('可用内存: %.2f MB\n', sys.PhysicalMemory.Available/1e6);
    fprintf('MATLAB 已用内存: %.2f MB\n', usr.MemUsedMATLAB/1e6);

    %% ===== 14.15 收敛判断 =====
    fprintf("pK:%.2f pG:%.2f beta:%d\n", OPT.penalK, OPT.penalG, OPT.beta);
    if OPT.loop == 1
        bin01Old = 0;
    else
        bin01Old = bin01;
    end
    bin01 = (4./FEM.NumElement) * (sum(x(:).*(1-x(:))));
    fprintf("ch:%.2e ,abs(bin01Old-bin01)/bin01:%.2e\n", ch, abs(bin01Old-bin01)/max(bin01,eps));
    Totallbin01(OPT.loop, 1) = bin01;
    if (OPT.loop > OPT.LoopJudgeIter) && (ch < 1e-2)
        fprintf("ch:%.5f\n", ch);
        break;
    end
    fprintf("----------------------------------\n");
end

%% ========== 15. 保存最终数据 ==========
currentTime_End = datetime('now', 'Format', 'yyyy_MMdd_HH_mm_ss');
TotallTime = currentTime_End - currentTime_Start;
TotallTime.Format = 'hh:mm:ss';
disp('总共用时:');
disp(TotallTime);

fileName = [String, '.mat'];
DateFileName = fullfile(Path, fileName);
disp(['Attempting to save to: ' fileName]);
disp([DateFileName '路径长度:' num2str(length(fileName))]);
disp('保存数据中');

nSaved = OPT.loop;
TotallxPhy = TotallxPhy(:,1:nSaved);
TotallObjAConFunction = TotallObjAConFunction(1:nSaved);
Totallbin01 = Totallbin01(1:nSaved);
IteraionInfoTime = IteraionInfoTime(1:nSaved,:);
if any(OPT.opt=='B')
    muVec = muVec(1:nSaved,:);
    TotallRes1F = TotallRes1F(1:nSaved,:);
    TotallminNumBasis = TotallminNumBasis(1:nSaved);
    TotallVaribleDiff = TotallVaribleDiff(1:nSaved);
end
if any(OPT.opt=='B')
    Lambda = 1 ./ muVec;
    if strcmp(eigMethod,'pod')
        save(DateFileName, 'OPT', 'TotallxPhy', 'TotallObjAConFunction', ...
            'muVec','TotallRes1F','RB','TotallminNumBasis', ...
            'Totallbin01','TotallVaribleDiff','Lambda','IteraionInfoTime');
    else
        save(DateFileName, 'OPT', 'TotallxPhy', 'TotallObjAConFunction', ...
            'muVec','TotallRes1F','TotallminNumBasis', ...
            'Totallbin01','TotallVaribleDiff','Lambda','IteraionInfoTime');
    end
else
    
    save(DateFileName, 'OPT', ...
        'TotallxPhy', ...
        'TotallObjAConFunction', ...
        'Totallbin01', ...
        'IteraionInfoTime');
end
disp('保存数据完成');
disp('STL文件');
xPhysXYZ = reshape(xPhys, OPT.nely, OPT.nelx, OPT.nelz);
STLFileName = sprintf('%s.stl', String);
fullPath = fullfile(OPT.PATH_STL, STLFileName);
Top3dSTL2(fullPath, xPhysXYZ);
disp('STL文件 完成');

end

