# 屈曲拓扑优化研究代码

本项目使用 MATLAB 研究屈曲拓扑优化中的全阶、多层和 POD 特征求解方法，用于测试和对比降阶模型与全阶模型在屈曲拓扑优化特征值问题上的效果。

## 独立重构版本（与原入口并存）

`RefactoredTopBuck/` 提供另一套入口 `TopBuckMainRefactored`，不覆盖上文介绍的 `TopBuckMain.m`。它通过 MATLAB 包 `+tb/` 拆分输入与算例配置、位移求解、特征求解、优化约束组装等模块，仍复用原工程中的 FEM、灵敏度和 GCMMA 函数；输出保存在 `RefactoredTopBuck/RunFile/`。

```matlab
addpath('RefactoredTopBuck');  % 加包的父目录，不是 +tb 文件夹
X0 = 0.3*ones(120*240,1);
TopBuckMainRefactored('mgcg','pod','CB','BCV',X0,'trial01');
```

独立重构版本的 POD 基重建由**首次/缺少有效基、原始设计变量 `x` 相对建基时设计的余弦低于阈值、`penalK` 或 `penalG` 变化**触发；`beta` 不单独触发。残差超限时本轮全阶回退，不强制下一轮重建。请勿将此规则套用于原入口 `TopBuckMain.m`；完整调用约定与验证边界见 `RefactoredTopBuck/README.md` 和 `doc/refactor-plan.md`。

## 主脚本

| 脚本 | 说明 | 特征求解方式 | 位移求解 |
| --- | --- | --- | --- |
| `TopBuckMain.m` | **参数化主脚本**（合并 3 个旧主脚本） | 按 `eigMethod` 切换 3 种组合 | 按 `dispMethod` 切换 |
| `TopBuck_Full.m` | 全阶特征求解（历史保留） | `eigs`（Cholesky 分解 + 算子） | Cholesky `decomposition` |
| `TopBuck_MultiLevel.m` | 多层特征求解（历史保留） | `MutiLevelEigen`（Ritz + AGMG） | 多重网格 mgcg |
| `TopBuck_POD.m` | POD 降阶 + 多层切换（历史保留） | `MutiLevelEigen` + `POD` + `RitzEigen` | 多重网格 mgcg |

### 推荐用法：`TopBuckMain.m`

`TopBuckMain.m` 用两个独立变量 `dispMethod`（位移求解）与 `eigMethod`（特征值求解）分别控制两种求解方法，可任意组合；第 5 个参数 `Xinitial` 传入初始密度向量（脚本内不再自动加载/生成）。支持两个算例（`CB` 2D、`MBB4` 3D）：

```matlab
X0_CB   = ...;               % CB 2D 初始密度（120×240 网格，长度 120*240）
X0_MBB4 = ones(36*48*36, 1); % MBB4 3D 初始密度（全 1）

TopBuckMain('cholesky', 'full',       'CB',   'BCV', X0_CB)   % Cholesky 位移 + 全阶 eigs
TopBuckMain('mgcg',     'multilevel', 'MBB4', 'BCV', X0_MBB4) % mgcg 位移 + 多层特征求解
TopBuckMain('mgcg',     'pod',        'CB',   'BCV', X0_CB)   % mgcg 位移 + POD 降阶
TopBuckMain('agmg',     'full',       'CB',   'BCV', X0_CB)   % agmg 位移 + 全阶 eigs
```

**位移求解方法（`dispMethod`）**

| 方法 | 说明 |
| --- | --- |
| `cholesky` | Cholesky 直接分解（同时产出 `dK` 供 full 特征值/灵敏度用） |
| `mgcg` | 多重网格预条件 CG（详细/简略自适应） |
| `agmg` | 代数多重网格 `agmg` 迭代求解 |

**特征值求解方法（`eigMethod`）**

| 方法 | 特征值求解 | 特征值灵敏度 |
| --- | --- | --- |
| `full` | `eigs`（Cholesky 分解 + 算子） | `DmuEigen`（direct） |
| `multilevel` | `MutiLevelEigen` | `DmuEigen`（agmg） |
| `pod` | `MutiLevelEigen` + `POD` + `RitzEigen` | `DmuEigen`（agmg） |

参数说明：

- `dispMethod`：`'cholesky'` / `'mgcg'` / `'agmg'`（默认 `'cholesky'`）
- `eigMethod`：`'full'` / `'multilevel'` / `'pod'`（默认 `'full'`）
- `caseName`：`'CB'`（2D 120×240）/ `'MBB4'`（3D 36×48×36）（默认 `'CB'`）
- `optType`：优化问题定义，如 `'BCV'`（含屈曲）/ `'CV'`（不含屈曲）（默认 `'BCV'`）
- `Xinitial`：初始密度（设计变量）列向量，长度 = `nelx × nely × nelz`；**必填、无默认值**，脚本内不再加载/生成，须由调用方传入

## 目录

- `TopBuckMain.m`：参数化主脚本（合并 3 个旧主脚本，含 `mgcg` 族局部函数）。
- `Fem&An/`：有限元分析（`FEAnalysis2D/3D`）、应力（`CentralStress2D/3D`）、几何刚度（`GMatrix2D/3D`、`dGdUMartix2D/3D`）、过滤（`DenFilter`）、聚合/投影函数（`AggragateAPrjFunction`）、稀疏装配（`fsparse`）。
- `SolveEigen/`：多层特征求解（`MutiLevelEigen`）、POD 降阶（`POD`）、Ritz 投影（`RitzEigen`）、局部模态检测（`LocalModeTest`）、特征值灵敏度（`DmuEigen`）。
- `MGCG/`：多重网格粗化算子（`prepcoarse2D/3D`）。
- `MMA&OC/`：GCMMA 优化器（`updateDesignGcMMA`、`gcmmasub`、`subsolv`、`asymp`）。
- `agmg/Matlab/`：代数多重网格求解器（`agmg` 及 MEX `dmtlagmg.mexw64`）。
- `backup/`：已备份、不再使用的文件（`TOPCA.m`、`Dmu_dK.m`、`Dmu_amg.m`）。
- `RefactoredTopBuck/`：独立重构入口、`+tb/` MATLAB 包、独立运行结果和使用说明；不覆盖原入口。
- `doc/`：需求文档（`proposal.md`）、原主脚本概要设计（`design.md`）、独立重构说明（`refactor-plan.md`）、历史任务分解（`tasks/`）。

## 运行

在 MATLAB R2025a 中把当前文件夹切到项目根目录，准备初始密度后运行：

```matlab
X0_CB   = ...;               % CB 2D 初始密度（120×240 网格，长度 120*240，由调用方准备）
X0_MBB4 = ones(36*48*36, 1); % MBB4 3D 初始密度（全 1）

TopBuckMain('cholesky', 'full',       'CB',   'BCV', X0_CB)
TopBuckMain('mgcg',     'multilevel', 'MBB4', 'BCV', X0_MBB4)
TopBuckMain('mgcg',     'pod',        'CB',   'BCV', X0_CB)
TopBuckMain('agmg',     'full',       'CB',   'BCV', X0_CB)
```

依赖外部数据：

- `CB` 算例的初始密度由调用方经第 5 个参数 `Xinitial` 传入（脚本内不再内置 `load CB240480CV.mat`；若沿用原 240×480 的 `CB240480CV.mat`，需自行缩放/插值到 120×240 网格长度）。
- `agmg` 需要 `agmg/Matlab/dmtlagmg.mexw64`（Windows 已编译 MEX）。

> 说明：旧 3 个主脚本（`TopBuck_Full.m`、`TopBuck_MultiLevel.m`、`TopBuck_POD.m`）原样保留作历史参考，但因其依赖的 `Dmu_dK`/`Dmu_amg` 已移入 `backup/`，直接运行会报缺函数错误。请使用 `TopBuckMain.m`。

## 版本控制

本目录已初始化为 Git 仓库（分支 `master`）。`.gitignore` 排除 MATLAB 自动保存（`*.asv`）、运行时矩阵导出（`*.mtx`）及多 MB 级结果数据。用 `git log` 查看提交历史，用 `git status` 查看未提交变更。

## 文档

需求、原主入口概要设计、独立重构说明与历史任务记录见 `doc/`：

- `doc/proposal.md` — 原参数化主入口的需求文档
- `doc/design.md` — 原参数化主入口的概要设计，不代表 `+tb/` 结构
- `doc/refactor-plan.md` — 独立重构版本的架构、POD 重建策略与验证边界
- `doc/tasks/` — 原主入口模块级任务清单与总体进度
