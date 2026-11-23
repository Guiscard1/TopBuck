clear;clc;

%% ========== 1. 添加文件路径 ==========
addpath('MMA&OC')
addpath('Fem&An')
addpath('SolveEigen')
addpath('MGCG')
addpath('agmg\Matlab\')
OPT = struct();

%% ========== 2. 几何与材料参数设置 ==========
% --屈曲优化设置
OPT.AggregationFunction = 'Pnorm'; OPT.PNpAgg = 8; OPT.maxPNpAgg = 24;
% OPT.AggregationFunction='KS1'; OPT.KS1pAgg=30; OPT.maxPNpAgg=30;
OPT.LowDensityLocalModeFlat = 0;
OPT.CoarseSmooth = 'gmres';   % 'minres'   DampedSmooth  gmres

%---MBB5--------
% OPT.opt=['C','B','V'];String='CB5V_local1_POD';
% OPT.opt=['C','V'];String='CV_mbb5';
% OPT.opt=['V','B','C'];String='VBC';
OPT.opt=['B','C','V'];String='BCV_mbb5';
OPT.Geometry='MBB5';OPT.dim=3;
[OPT.nelx,OPT.nely,OPT.nelz]...
    =deal(96,60,24);OPT.nl=3; 
[OPT.Lx,OPT.Ly,OPT.Lz,OPT.ESolid,OPT.nu,OPT.FNumber]...
    =deal(OPT.nelx,OPT.nely,OPT.nelz,1e3,0.3,36e3);
OPT.EVoid=OPT.ESolid*1e-6;
OPT.c0=649511.218;
OPT.volfrac=0.3;
OPT.cFactor=3;
OPT.BLF=5;
OPT.nEig=5;
OPT.TestEigen=10;
Xinitial=1.*ones(OPT.nelx*OPT.nely*OPT.nelz,1);
% Xinitial=Xinitial_it75;

%---MBB4--------
% OPT.opt=['C','B','V'];String='CB5V_local1_POD';
% OPT.opt=['C','V'];String='CV';
% OPT.opt=['V','B','C'];String='VB5C_local1_POD';
% OPT.Geometry='MBB4';OPT.dim=3;
% [OPT.nelx,OPT.nely,OPT.nelz]...
%     =deal(36,48,36);OPT.nl=3;
% [OPT.Lx,OPT.Ly,OPT.Lz,OPT.ESolid,OPT.nu,OPT.FNumber]...
%     =deal(OPT.nelx,OPT.nely,OPT.nelz,1,0.3,1);
% OPT.EVoid=OPT.ESolid*1e-6;
% OPT.c0=2;
% OPT.volfrac=0.1;
% OPT.cFactor=3;
% OPT.BLF=5;
% OPT.nEig=5;
% OPT.TestEigen=10;
% Xinitial=1.*ones(OPT.nelx*OPT.nely*OPT.nelz,1);
% Xinitial=Xinitial_it75;
% --- CB 问题---
OPT.opt = ['B','C','V']; String = 'BCV';
% OPT.opt=['C','V'];String='CV';

OPT.Geometry = 'CB'; OPT.dim = 2;
[OPT.nelx, OPT.nely, OPT.nelz] = deal(240, 480, 1); OPT.nl = 5;
[OPT.Lx, OPT.Ly, OPT.Lz, OPT.ESolid, OPT.nu, OPT.FNumber] =...
    deal(1, 2, OPT.nelz, 1, 0.3, 1e-3);
OPT.EVoid = OPT.ESolid * 1e-6;
OPT.c0 = 7.693e-06;
OPT.volfrac = 0.3;
OPT.cFactor = 3;
OPT.BLF = 0;
OPT.nEig = 5;
OPT.TestEigen = 10;
% Xinitial = 1.*ones(OPT.nelx*OPT.nely*OPT.nelz,1);
load CB240480CV.mat; Xinitial = CB240480CV;


%-----------------------------
if any(OPT.opt=='B')
    OPT.maxit = 600;
    OPT.LoopJudgeIter = 200;
    OPT.soomthIter = 50;
    OPT.penalK = 2;
    OPT.penalG = OPT.penalK;
    OPT.maxKG = 6;
else
    OPT.maxit = 350;
    OPT.LoopJudgeIter = 100;
    OPT.soomthIter = 20;
    OPT.penalK = 3;
    OPT.penalG = OPT.penalK;
    OPT.maxKG = 6;
end
%% ========== 3. 优化相关设置 ==========

% --- GCMMA 设置 ---
GcMMA = struct();
GcMMA.move = 0.2;

% --- 过滤与投影 ---
OPT.rmin = 4 * OPT.Lx ./ OPT.nelx;
OPT.rminEl = ceil(OPT.rmin * OPT.nelx / OPT.Lx);
OPT.eta = 0.5;
OPT.beta = 6;
OPT.betaStart = 50;
OPT.betaFactor = 2;
OPT.betaloop = 50;
OPT.maxbeta = 8;



% --- AMG 设置 ---
restart = 1;       % 默认内部加速器 (对称矩阵用CG)
tol = 1e-6;        % 相对残差要求
maxit = 800;       % 最大迭代次数
disp_amg = 0;

%% ========== 4. 文件路径与图形目录 ==========
OPT.PATH = 'RunFile\POD';
OPT.PATH_STL = 'RunFile\POD\STL';

currentTime_Start = datetime('now', 'Format', 'yyyy_MMdd_HH_mm_ss');
Path = [String, '_', OPT.opt, '_', OPT.Geometry, '/'];
Path = fullfile(OPT.PATH, Path);
mkdir(Path);

% 图片文件和路径
figureFolder = fullfile(Path, 'figure');
mkdir(figureFolder);
fig202 = figure(202);
set(fig202, 'Visible', 'off');
figureLocalVFolder = fullfile(Path, 'figureLocal');
mkdir(figureLocalVFolder);
cmap = [1 1 1; 0 0 0; 0.5 0.5 0.5; 1 0 0; 0 0 1];
fig1010 = figure(1010);
set(fig1010, 'Visible', 'off');

% 应力文件和路径
OPT.StressfigureFolder = fullfile(Path, 'Stressfigure');
mkdir(OPT.StressfigureFolder);
fig101 = figure(101);
set(fig101, 'Visible', 'off');

% 打印文件
IteraionFileName = fullfile(Path, 'IterationInfo.txt');
fprintf('Path路径长度:%d\n', length(Path));

%% ========== 5. 聚合函数和投影函数设置 ==========
AggragateAPrjFunction;
%% ========== 6. 有限元分析 (FEM) ==========
FEMStartTime = tic;
if OPT.dim == 3
    [FEM, F, KeLowSys, KE, IkG, iK, jK, Iar, a1, a2] = FEAnalysis3D(OPT);
    [indM, t2ind] = deal([1,4,7,10,13,16,19,22,70,73,76,79,82,85,88,130,133,...
        136,139,142,145,181,184,187,190,193,223,226,229,232,256,259,262,...
        280,283,295], [2,3,4,5,6,7,8,10,11,12,13,14,15,17,18,19,20,21,23,24, ...
        25,26,28,29,30,32,33,35]);
    indM2 = [1,4,7,10,13,16,19,22,76,79,82,85,88,91,94,151,154,...
        157,160,163,166,226,229,232,235,238,301,304,307,310,376,379,382,...
        451,454,526];
else
    [FEM, F, KeLowSys, KE, IkG, iK, jK, Iar, a1, a2] = FEAnalysis2D(OPT);
    indM = [1,3,5,7,16,18,20,27,29,34];
    t2ind = [2,3,4,6,7,9];
    indM2 = [1,3,5,7,19,21,23,37,39,55];
end
CMat = FEM.cMat;
NDOF = FEM.nDof;
nact = numel(FEM.act);
nelem = FEM.NumElement;
FEMEndTime = toc(FEMStartTime);
disp("FEM Time")
disp(FEMEndTime)

%% ========== 7. 多重网格准备 ==========
Pu = cell(OPT.nl-1, 1);
if OPT.dim == 3
    for l = 1:OPT.nl-1
        Pu{l,1} = prepcoarse3D(OPT.nelz/2^(l-1), OPT.nely/2^(l-1), OPT.nelx/2^(l-1));
    end
else
    for l = 1:OPT.nl-1
        Pu{l,1} = prepcoarse2D(OPT.nelx/2^(l-1), OPT.nely/2^(l-1));
    end
end
N = ones(FEM.nDof,1); N(FEM.fixed) = 0; Null = spdiags(N, 0, FEM.nDof, FEM.nDof);

%% ========== 8. dGdU 矩阵计算（如需屈曲） ==========
DGDUStartTime = tic;
if any(OPT.opt=='B') && OPT.dim == 3
    [dZdu, ~] = dGdUMartix3D(OPT, FEM, indM2, t2ind);
elseif any(OPT.opt=='B') && OPT.dim == 2
    [dZdu, ~] = dGdUMartix2D(OPT, FEM, indM2, t2ind);
end
DGDUEndTime = toc(DGDUStartTime);
disp("DGDU Time")
disp(DGDUEndTime)

%% ========== 9. 密度过滤设置 ==========
if OPT.dim == 3
    [H] = DenFilter(OPT.rmin, FEM.ElementCenXYZ);
else
    [H] = DenFilter(OPT.rmin, FEM.ElementCenXY);
end
KEnum = numel(KE);

%% ========== 10. 初始化参数 ==========
[dEK, dEG, dV] = deal(zeros(FEM.NumElement,1));
[OPT.loop, ch] = deal(0, 1);
dV(FEM.act, 1) = 1 / FEM.NumElement;
[U] = deal(zeros(FEM.nDof, 1));
[adjV] = deal(zeros(FEM.nDof, OPT.TestEigen));
phi_full = zeros(FEM.nDof,OPT.TestEigen);
% 预分配矩阵
muVec = NaN(OPT.maxit, OPT.nEig);
muAggVec = zeros(OPT.maxit, 1);

%% ========== 11. 保存设置（预分配历史数组） ==========
TotallxPhy = zeros(FEM.NumElement, OPT.maxit);
TotallCompliance = zeros(OPT.maxit, 1);
TotallObjAConFunction = cell(OPT.maxit, 1);
TotallVaribleDiff = zeros(OPT.maxit, 1);
Totallbin01 = zeros(OPT.maxit, 1);

if any(OPT.opt=='B')
    OPT.np = 2;
    FullRecord = zeros(1, OPT.maxit);
    TotallLocalMode = cell(3, OPT.maxit);
    TotallRes2F = zeros(OPT.maxit, OPT.TestEigen);
    TotallRes1F = zeros(OPT.maxit, OPT.TestEigen);
    TotallminNumBasis = zeros(OPT.maxit, 1);
    phi = randn(FEM.nDof, OPT.TestEigen);
end

%% ========== 12. 时间记录数组 ==========
IteraionInfoTime = zeros(OPT.maxit, 4);
iTime = 0;

%% ========== 13. 初始设计变量 ==========
x = Xinitial;
x(FEM.pasS) = 1;
x(FEM.pasV) = 0;
xPhys = x;
xPre = randn(size(x));

% CA 设置
count = 49;
cgtol = 1e-10;
cgmax = 100;
AngleVDTh = acos(0.9996);
COSTh = 0.9996;

%% ========== 14. 主优化循环 ==========
while OPT.loop < OPT.maxit && ch > 1e-6
    java.lang.Runtime.getRuntime.gc(); % 强制垃圾回收
    Loop_startTime = tic;
    OPT.loop = OPT.loop + 1;
    %% ===== 14.1 参数增长（PK, PG, Beta, PNpAgg） =====
    penalKGOld = OPT.penalK;
    if OPT.loop >= 25 && mod(OPT.loop, 25) == 0
        OPT.penalK = min(OPT.maxKG, 0.25 + OPT.penalK);
        OPT.penalG = min(OPT.maxKG, 0.25 + OPT.penalG);
        RBFlat2 = 1;
    end
    betaOld = OPT.beta;
    if (OPT.loop >= OPT.betaStart) && (mod(OPT.loop, OPT.betaloop) == 0) && (any(OPT.opt ~= 'B'))
        OPT.beta = min(OPT.maxbeta, OPT.betaFactor * OPT.beta); RBFlat2 = 1;
    elseif (OPT.loop >= OPT.betaStart) && (mod(OPT.loop, OPT.betaloop) == 0) && (any(OPT.opt == 'B'))
        OPT.beta = min(OPT.maxbeta, 2 + OPT.beta); RBFlat2 = 1;
    end
    if (OPT.beta - betaOld ~= 0 || OPT.penalK - penalKGOld ~= 0)
        restartAs = 1;
    else
        restartAs = 0;
    end
    fprintf("pK:%.2f pG:%.2f beta:%d\n", OPT.penalK, OPT.penalG, OPT.beta);
    if OPT.loop >= 30 && mod(OPT.loop, 20) == 0
        OPT.PNpAgg = min(OPT.maxPNpAgg, 0.5 + OPT.PNpAgg); RBFlat2 = 1;
    end

    %% ===== 14.2 密度过滤和投影 =====
    xTilde = H' * x;
    xPhys(FEM.act) = xTilde(FEM.act);
    dxPhysdxTilde = reshape(dprj(xTilde(:), OPT.eta, OPT.beta), FEM.NumElement, 1);
    xPhys = prj(xPhys(:), OPT.eta, OPT.beta);
    TotallxPhy(:, OPT.loop) = xPhys(:);
    cosVD = (xPre' * x) / (norm(xPre) * norm(x));
    TotallVaribleDiff(OPT.loop, 1) = cosVD;

    %% ===== 14.3 杨氏模量插值（PK, PG） =====
    EK = OPT.EVoid + xPhys.^OPT.penalK * (OPT.ESolid - OPT.EVoid);
    dEK(FEM.act) = OPT.penalK .* xPhys(FEM.act).^(OPT.penalK-1) * (OPT.ESolid - OPT.EVoid);
    sK = reshape(KeLowSys(:) * EK', numel(KeLowSys) * FEM.NumElement, 1);

    EG = OPT.ESolid * xPhys.^OPT.penalG;
    dEG(FEM.act) = OPT.penalG * OPT.ESolid * xPhys(FEM.act).^(OPT.penalG-1);

    %% ===== 14.4 组装全局刚度矩阵 K =====
    K = fsparse(Iar(:,1), Iar(:,2), sK, [FEM.nDof, FEM.nDof]);
    K = K + K' - diag(diag(K));
    %% ===== 14.5 位移求解（使用多重网格） =====
    UTimeStart = tic;
    %---------------------------
    AngleVD = acos(cosVD);
    % fprintf('U-AngleVD:%.4f AngleVDTh:%.4f ', AngleVD, AngleVDTh);
    % if cosVD < COSTh   % 详细计算
    %     fprintf('详细计算\n');
    %     Kpre = cell(OPT.nl, 1);
    %     Kpre{1,1} = K;
    %     Kpre{1,1} = Null' * Kpre{1,1} * Null - (Null - speye(NDOF, NDOF));
    %     for l = 1:OPT.nl-1
    %         Kpre{l+1,1} = Pu{l,1}' * (Kpre{l,1} * Pu{l,1});
    %     end
    %     Lfac = chol(Kpre{OPT.nl,1}, 'lower'); Ufac = Lfac';
    %     [mgcgi, mgcgr, U] = mgcg(Kpre{1,1}, F, U, Kpre, Lfac, Ufac, Pu, OPT.nl, 1, cgtol, cgmax);
    %     count = 0;
    %     xPre = x;
    %     K_MutiGrid = Kpre;
    %     K = K_MutiGrid{1,1};
    % else               % 简略计算
    %     fprintf('简略计算\n');
    %     [mgcgi, mgcgr, U] = mgcgMatrixFree(F, U, Kpre, Lfac, Ufac, Pu, OPT.nl, 1, 1e-3, 5, ...
    %         KE, CMat, OPT.EVoid, OPT.ESolid, xPhys, OPT.penalK, Null);
    %     count = count + 1;
    %     K_MutiGrid = cell(OPT.nl, 1);
    %     K_MutiGrid{1,1} = K;
    %     t1 = Null' * K_MutiGrid{1,1} * Null;
    %     t1 = t1 - (Null - speye(FEM.nDof, FEM.nDof));
    %     K_MutiGrid{1,1} = t1;
    %     clear t1
    %     for l = 1:OPT.nl-1
    %         K_MutiGrid{l+1,1} = Pu{l,1}' * (K_MutiGrid{l,1} * Pu{l,1});
    %     end
    % end
    %--------------------
    fprintf('详细计算\n');
    Kpre = cell(OPT.nl, 1);
    Kpre{1,1} = K;
    Kpre{1,1} = Null' * Kpre{1,1} * Null - (Null - speye(NDOF, NDOF));
    for l = 1:OPT.nl-1
        Kpre{l+1,1} = Pu{l,1}' * (Kpre{l,1} * Pu{l,1});
    end
    Lfac = chol(Kpre{OPT.nl,1}, 'lower'); Ufac = Lfac';
    [mgcgi, mgcgr, U] = mgcg(Kpre{1,1}, F, U, Kpre, Lfac, Ufac, Pu, OPT.nl, 1, cgtol, cgmax);
    count = 0;
    xPre = x;
    K_MutiGrid = Kpre;
    K = K_MutiGrid{1,1};
    %-------------------------
    UTimeEnd = toc(UTimeStart);
    fprintf("U时间：%f\n", UTimeEnd);
    %% ===== 14.6 计算应力 =====
    if OPT.dim == 3
        Stress = CentralStress3D(OPT, FEM, U);
    else
        Stress = CentralStress2D(OPT, FEM, U);
    end

    %% ===== 14.7 灵敏度分析 =====
    % 柔度
    if OPT.loop == 1 && OPT.c0 == 0, OPT.c0 = (F)' * U; end
    c = (F)' * U; TotallCompliance(OPT.loop,:) = c;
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

        %% 求解特征值问题
        Eigenvalue_startTime = tic;
        %------------------
        if cosVD < COSTh   % 详细计算

            [mu_Coarse, phi_Coarse, RealnEig, ~, Relxres1, Relxres2] = ...
                MutiLevelEigen(K_MutiGrid, G, Null, Pu, OPT.nl, FEM.free, FEM.nDof, ...
                OPT.CoarseSmooth, OPT.TestEigen, OPT.soomthIter);
            TotallRes1F(OPT.loop, 1:numel(Relxres1)) = Relxres1;
            TotallRes2F(OPT.loop, 1:numel(Relxres2)) = Relxres2;
            snapshot=[phi_Coarse,phi];

            if numel(mu_Coarse)<OPT.nEig
                % G_free=G(FEM.free,FEM.free);
                % matFun = @(x) dK\(G_free*x);
                % matFun = @(x) mgcgMatrixFreeGX(OPT , G*x,Kpre, Lfac, Ufac, Pu,...
                %     KE, CMat, xPhys, Null);
                dK = decomposition(K(FEM.free,FEM.free),'chol','lower');
                G_free=G(FEM.free,FEM.free);
                matFun = @(x) dK\(G_free*x);
                [eivecs,De] = eigs(matFun,numel(FEM.free),OPT.TestEigen,'sa');
                [mu_full,ii] = sort(diag(-De),'descend');
                fprintf("FullModel-λ:%.4f %.4f %.4f %.4f\n",1./mu(1:4));
                eivSort = eivecs(:,ii(1:OPT.TestEigen));
                phi_full(FEM.free,:) = eivSort./sqrt(diag(eivSort'*K(FEM.free,FEM.free)*eivSort)');

                mu_Coarse=mu_full;
                phi_Coarse=phi_full;
                snapshot=[phi_full,phi];
            end
            
            [RB_all,~,~,energy_ratio] = POD( snapshot );
            minNumBasis=find(energy_ratio>0.9999, 1 );
            fprintf("minNumBasis:%d\n",minNumBasis);
            TotallminNumBasis(OPT.loop,1)=minNumBasis;
            RB=RB_all(:,1:max(OPT.TestEigen,minNumBasis));
            % RB=RB_all;
            [mu_RB, phi_RB, res1, Relxres1, Relxres2] = RitzEigen(K, G, RB, size(RB,2), 0);
            fprintf("POD-λ:%.4f %.4f %.4f %.4f\n",1./mu_RB(1:4));

            mu=mu_Coarse;
            phi=phi_Coarse;
        else
            fprintf("---POD---\n");
            [mu_RB, phi_RB, res1, Relxres1, Relxres2] = RitzEigen(K, G, RB, size(RB,2), 0);
            phi_RB=phi_RB(:,mu_RB>0);
            mu_RB=mu_RB(mu_RB>0);
            RealnEig = min(OPT.nEig, numel(mu_RB));
            TotallRes1F(OPT.loop,1:numel(Relxres1))=Relxres1;
            TotallRes2F(OPT.loop,1:numel(Relxres2))=Relxres2;

            mu=mu_RB;
            phi=phi_RB;
        end
        %--------------------
        EigenvalueTime = toc(Eigenvalue_startTime);
        iTime = iTime + 1;
        IteraionInfoTime(OPT.loop, iTime) = EigenvalueTime;
        fprintf('特征值问题求解时间： %f 秒 \n', EigenvalueTime);
        java.lang.Runtime.getRuntime.gc();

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

        %% 特征值灵敏度
        Sensitivity_startTime = tic;
        [dmu, adjV] = Dmu_amg(FEM, OPT, K, CMat, NDOF, dEG, dEK, EG, dZdu, phi, Z, KE, a1, a2, t2ind, mu, RealnEig, adjV, U);
        BLFSensitivityTime = toc(Sensitivity_startTime);
        iTime = iTime + 1;
        IteraionInfoTime(OPT.loop, iTime) = BLFSensitivityTime;
        fprintf('特征值灵敏度求解时间： %f 秒 \n', BLFSensitivityTime);
        clear K_MutiGrid K G Stress

        %% 聚合特征值
        switch OPT.AggregationFunction
            case 'KS1'
                muAgg = fKS(OPT.KS1pAgg, mu(1:RealnEig));
                dmuAgg = dKS(OPT.KS1pAgg, mu(1:RealnEig), dmu(:,1:RealnEig));
            case 'Pnorm'
                muAgg = fPNormN(OPT.PNpAgg, mu(1:RealnEig));
                dmuAgg = dfPNormN(OPT.PNpAgg, mu(1:RealnEig), dmu(:,1:RealnEig));
        end
        muVec(OPT.loop, 1:numel(mu)) = mu';
        muAggVec(OPT.loop, 1) = muAgg;

        if OPT.opt(1) == 'B'
            dgmu = H' * (dxPhysdxTilde .* (dmuAgg));
            dgmu = dgmu(:);
        elseif OPT.opt(2) == 'B' && OPT.opt(3) ~= 'B'
            gmuBLF = OPT.BLF * muAgg - 1;
            fprintf("muAgg:%.3e gmuBLF:%.3f\n", muAgg, gmuBLF);
            dgmuBLF = H' * (dxPhysdxTilde .* (dmuAgg * OPT.BLF));
            dgmuBLF = dgmuBLF(:);
        elseif OPT.opt(2) == 'B' && OPT.opt(3) == 'B'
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

    %% ===========================优化问题==================================
    clear K_MutiGrid K
    pck;
    switch OPT.opt                   % select optimization problem to solve
        case ['C','V']           % minimize compliance with volume constraint
            mu(1)=1;
            g0 = gc;
            dg0 = dgc(:);
            g1 = gV;
            dg1 = dgV(:);
        case ['B','C','V']% maximize BLF with compliance & volume constraints (Eq. 13 paper)
            g0=muAgg;
            dg0=dgmu(:);
            g1 =[gc./OPT.cFactor-1;gV];
            dg1 = [dgc(:)./OPT.cFactor,dgV(:)];
        case ['B','V']% maximize BLF with compliance & volume constraints (Eq. 13 paper)
            g0=muAgg2;
            dg0=dgmu;
            % -- Constraint function: KS aggregation of compliance and volume
            g1Vec = [gV];              % set of constraints ['C','V']
            dg1V = dgV;       % back-filter volume derivative
            g1 = fKS(mupAgg,g1Vec);                                            % aggregate the two constraints
            dg1 = dKS(mupAgg,g1Vec,[dg1V(:)]);
        case ['V','B','C']    % min volume with compliance & BLF constraints (Eq. 14 paper)
            g0=mean(xPhys(:));
            dg0=H'*(dxPhysdxTilde.*(dV));
            dg0=dg0(:);
            %--Constraint function: KS aggregation of BLFs and compliance
            g1 = [gmuBLF;gc./OPT.cFactor-1];
            % aggregate the two constraints
            dg1 = [dgmuBLF(:),dgc(:)./OPT.cFactor];                         % sensitivity of the KS constraint
        case ['V','BB','C']    % min volume with compliance & BLF constraints (Eq. 14 paper)
            g0=mean(xPhys(:));
            dg0=H'*(dxPhysdxTilde.*(dV));
            dg0=dg0(:);
            %--Constraint function: KS aggregation of BLFs and compliance
            g1 = [gmuBLF1;gmuBLF2;gc./OPT.cFactor-1];
            % aggregate the two constraints
            dg1 = [dgmuBLF1,dgmuBLF2,dgc(:)./OPT.cFactor];
            m=size(g1,1);
        case ['C','B','V']    % min volume with compliance & BLF constraints (Eq. 14 paper)
            g0 = gc;
            dg0 = dgc(:);
            g1Vec = [gmuBLF;gV];
            g1=g1Vec;
            dg1=[dgmuBLF(:) dgV(:)];
        case ['C','BB','V']
            g0 = gc;
            dg0 = dgc(:);
            g1= [gmuBLF1;gmuBLF2;gV];
            dg1=[dgmuBLF1,dgmuBLF2,dgV(:)];
    end
    m=size(g1,1);
    TotallObjAConFunction{OPT.loop,1}=[g0,g1'];
    %% ===== 14.10 对称性处理（根据几何） =====
    switch OPT.Geometry
        case {'MBB4','MBB5'}
            xPhysPreF = reshape(xPhys, OPT.nely, OPT.nelx, OPT.nelz);
            xPhysPreF2 = xPhysPreF(:,:,end:-1:1);
            xPhys = reshape(0.5*(xPhysPreF + xPhysPreF2), FEM.NumElement, 1);
            dg0PreF = reshape(dg0, OPT.nely, OPT.nelx, OPT.nelz);
            dg0PreF2 = dg0PreF(:,:,end:-1:1);
            dg0 = reshape(0.5*(dg0PreF + dg0PreF2), FEM.NumElement, 1);
            for iS = 1:m
                dg1PreF = reshape(dg1(:,iS), OPT.nely, OPT.nelx, OPT.nelz);
                dg1PreF2 = dg1PreF(:,:,end:-1:1);
                dg1(:,iS) = reshape(0.5*(dg1PreF + dg1PreF2), FEM.NumElement, 1);
            end
        case {'CompressedBar','CompressedBar2','Arch'}
            xPhysPreF = reshape(xPhys, OPT.nely, OPT.nelx);
            xPhysAftF = fliplr(xPhysPreF);
            xPhys = reshape(0.5*(xPhysPreF + xPhysAftF), FEM.NumElement, 1);
            dg0PreF = reshape(dg0, OPT.nely, OPT.nelx);
            dg0AftF = fliplr(dg0PreF);
            dg0 = reshape(0.5*(dg0PreF + dg0AftF), FEM.NumElement, 1);
            for iS = 1:m
                dg1PreF = reshape(dg1(:,iS), OPT.nely, OPT.nelx);
                dg1AftF = fliplr(dg1PreF);
                dg1(:,iS) = reshape(0.5*(dg1PreF + dg1AftF), FEM.NumElement, 1);
            end
        case 'CantileverBeam2'
            xPhysPreF = reshape(xPhys, nely, nelx);
            xPhysAftF = flipud(xPhysPreF);
            xPhys = reshape(0.5*(xPhysPreF + xPhysAftF), nelx*nely, 1);
            dg0PreF = reshape(dg0, nely, nelx);
            dg0AftF = flipud(dg0PreF);
            dg0 = reshape(0.5*(dg0PreF + dg0AftF), nelx*nely, 1);
            for iS = 1:m
                dg1PreF = reshape(dg1(:,iS), nely, nelx);
                dg1AftF = flipud(dg1PreF);
                dg1(:,iS) = reshape(0.5*(dg1PreF + dg1AftF), nelx*nely, 1);
            end
        case 'MBB2'
            xPhysPreF = reshape(xPhys, OPT.nely, OPT.nelx);
            xPhysAftF = flipud(xPhysPreF);
            xPhys = reshape(0.5*(xPhysPreF + xPhysAftF), FEM.NumElement, 1);
            dg0PreF = reshape(dg0, OPT.nely, OPT.nelx);
            dg0AftF = flipud(dg0PreF);
            dg0 = reshape(0.5*(dg0PreF + dg0AftF), FEM.NumElement, 1);
            for iS = 1:m
                dg1PreF = reshape(dg1(:,iS), OPT.nely, OPT.nelx);
                dg1AftF = flipud(dg1PreF);
                dg1(:,iS) = reshape(0.5*(dg1PreF + dg1AftF), FEM.NumElement, 1);
            end
    end

    %% ===== 14.11 更新设计变量（GCMMA） =====
    UpdateVaribel_startTime = tic;
    % g0 = gc; dg0 = dgc;
    % g1 = [gV]; dg1 = [dgV];
    GcMMA.m = numel(g1);
    [x, GcMMA] = updateDesignGcMMA(OPT.loop, x, FEM.act, g0, dg0, g1, dg1, GcMMA);
    ch = GcMMA.ch;
    UpdateVaribelTime = toc(UpdateVaribel_startTime);
    iTime = iTime + 1;
    IteraionInfoTime(OPT.loop, iTime) = UpdateVaribelTime;
    fprintf('更新变量时间： %f 秒 \n', UpdateVaribelTime);

    %% ===== 14.12 打印迭代信息 =====
    currentTime = datetime('now', 'Format', 'yyyyMMdd_HHmmss');
    ItTimeString = char(currentTime);
    if any(OPT.opt == 'B')
        fprintf('It.:%2i | c:%.3e c/c0:%3f | 1/mu1:%.3f  | V:%4f | ch:%.4f | %s | \n', ...
            OPT.loop, c, gc, 1/mu(1), mean(xPhys), ch, ItTimeString);
        fid = fopen(IteraionFileName, 'a');
        textDate = sprintf('It.:%2i | c:%.3e c/c0:%3f | 1/mu1:%.3f  | V:%4f | ch:%.4f | %s | \n', ...
            OPT.loop, c, gc, 1/mu(1), mean(xPhys), ch, ItTimeString);
        fprintf(fid, '%s', textDate);
        fclose(fid);
    else
        fprintf('It.:%2i c:%.3f c/c0:%.3f v:%.3f ch:%.4f | %s |\n', ...
            OPT.loop, c, gc, mean(xPhys(:)), ch, ItTimeString);
        fid = fopen(IteraionFileName, 'a');
        textDate = sprintf('It.:%2i c:%.3f c/c0:%.3f v:%.3f ch:%.4f | %s |\n', ...
            OPT.loop, c, gc, mean(xPhys(:)), ch, ItTimeString);
        fprintf(fid, '%s', textDate);
        fclose(fid);
    end

    %% ===== 14.13 绘图 =====
    picTS = tic;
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
    picT = toc(picTS);
    fprintf("画图时间:%f 秒\n", picT);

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
    fprintf("ch:%.2e ,abs(bin01Old-bin01)/bin01:%.2e\n", ch, abs(bin01Old-bin01)/bin01);
    Totallbin01(OPT.loop,1) = bin01;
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

Lambda = 1 ./ muVec;
if any(OPT.opt == 'B')
    save(DateFileName, 'OPT', 'TotallxPhy', 'TotallObjAConFunction', ...
        'muVec', 'TotallRes2F', 'TotallRes1F', 'RB', 'TotallminNumBasis', ...
        'FullRecord', 'Totallbin01', 'TotallVaribleDiff', ...
        'Lambda', 'IteraionInfoTime');
else
    RB = 0;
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

%%
function y=mgcgMatrixFreeGX(OPT ,F,Kpre, Lfac, Ufac, Pu,KE, CMat, xPhys, Null)
[~, ~, y] = mgcgMatrixFree(F, F.*0, Kpre, Lfac, Ufac, Pu, OPT.nl, 1, 1e-6, 100, ...
    KE, CMat, OPT.EVoid, OPT.ESolid, xPhys, OPT.penalK, Null);
end
%% ========== 16. 函数定义 ==========
function [i, relres, u] = mgcgMatrixFree(b, u, Apre, Lfac, Ufac, Pu, nl, nswp, tol, maxiter, ...
    KE, edofMat, Emin, E0, xPhys, penal, Null)
xPhys24 = repmat(xPhys(:), 1, size(edofMat,2));
Evals = Emin + xPhys24.^penal * (E0 - Emin);
Auvals = u(edofMat) * KE;
Auvals = Evals .* Auvals;
Au = Null * sparse(edofMat, 1, Auvals);
r = b - Au;
res0 = norm(b);
omega = 0.6;
invD = cell(nl-1,1);
for l = 1:nl-1
    invD{l,1} = 1 ./ spdiags(Apre{l,1}, 0);
end
for i = 1:1e6
    z = VCycle(Apre, r, Lfac, Ufac, Pu, 1, nl, invD, omega, nswp);
    rz = r' * z;
    if i == 1
        p = z;
    else
        beta = rz / rzold;
        p = beta * p + z;
    end
    Apvals = p(edofMat) * KE;
    Apvals = Evals .* Apvals;
    Ap = Null * sparse(edofMat, 1, Apvals);
    pAp = p' * Ap;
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

function z = VCycle(A, r, Lfac, Ufac, Pu, l, nl, invD, omega, nswp)
z = 0 * r;
if (l == nl)
    z = Ufac \ (Lfac \ r);
else
    z = smthdmpjac(z, A{l,1}, r, invD{l,1}, omega, nswp);
    Az = A{l,1} * z;
    d = r - Az;
    dh2 = Pu{l,1}' * d;
    vh2 = VCycle(A, dh2, Lfac, Ufac, Pu, l+1, nl, invD, omega, nswp);
    v = Pu{l,1} * vh2;
    z = z + v;
    z = smthdmpjac(z, A{l,1}, r, invD{l,1}, omega, nswp);
end
end

function [u] = smthdmpjac(u, A, b, invD, omega, nswp)
for i = 1:nswp
    Au = A * u;
    r = b - Au;
    u = u + omega * (invD .* r);
end
end

function [i, relres, u] = mgcg(A, b, u, Apre, Lfac, Ufac, Pu, nl, nswp, tol, maxiter)
r = b - A * u;
res0 = norm(b);
omega = 0.6;
invD = cell(nl-1,1);
for l = 1:nl-1
    invD{l,1} = 1 ./ spdiags(Apre{l,1}, 0);
end
for i = 1:1e6
    z = VCycle(Apre, r, Lfac, Ufac, Pu, 1, nl, invD, omega, nswp);
    rz = r' * z;
    if i == 1
        p = z;
    else
        beta = rz / rzold;
        p = beta * p + z;
    end
    Ap = A * p;
    pAp = p' * Ap;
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
