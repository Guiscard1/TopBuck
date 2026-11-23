# 屈曲拓扑优化特征值求解代码与算法优化 — 概要设计文档

- 文档编号：design
- 版本：v1.3
- 依据：`doc/proposal.md`（v1.2）
- 状态：本文描述原参数化入口 `TopBuckMain.m` 的历史设计；v1.2 起位移求解与特征值求解解耦为两个独立变量 `dispMethod` / `eigMethod`；v1.3 起主入口新增第 5 个参数 `Xinitial`，CB 算例网格改为 120×240。独立重构入口及 `+tb/` 的现行实现以 `doc/refactor-plan.md` 为准，不适用本文的内联分支、`xPre` 等描述。

---

## 1. 概述

### 1.1 目的

依据需求文档 `proposal.md`，将 3 个高度重复的主脚本（`TopBuck_Full` / `TopBuck_MultiLevel` / `TopBuck_POD`）合并为 1 个参数化主脚本，用**两个独立变量**分别控制位移求解方法与特征值求解方法；在特征值求解、位移求解、整体性能三个层面做算法优化。`TOPCA.m` 已移出合并范围，迁移至 `backup/`。

### 1.2 两个方法维度

| 维度 | 变量 | 取值 | 说明 |
| --- | --- | --- | --- |
| 位移求解 | `dispMethod` | `cholesky` / `mgcg` / `agmg` | 求解平衡方程 K·U = F |
| 特征值求解 | `eigMethod` | `full` / `multilevel` / `pod` | 求解屈曲特征值问题 |

**位移求解方法（`dispMethod`）**

| 方法 | 说明 |
| --- | --- |
| `cholesky` | Cholesky 直接分解，同时产出 `dK` 供 full 特征值/灵敏度复用 |
| `mgcg` | 多重网格预条件 CG，详细/简略自适应（按 `cosVD` 阈值） |
| `agmg` | 代数多重网格 `agmg` 迭代求解 |

**特征值求解方法（`eigMethod`）**

| 方法 | 特征值求解 | 特征值灵敏度 |
| --- | --- | --- |
| `full` | `eigs`（Cholesky 分解 + 算子） | `DmuEigen`（`direct`） |
| `multilevel` | `MutiLevelEigen` | `DmuEigen`（`agmg`） |
| `pod` | `MutiLevelEigen` + `POD` + `RitzEigen` | `DmuEigen`（`agmg`） |

### 1.3 设计原则

1. **单一主流程**：参数配置、FEM、多重网格、灵敏度聚合、优化循环、输出只实现一份。
2. **两个独立变量**：位移求解由 `dispMethod` 控制，特征值求解由 `eigMethod` 控制，二者互不绑定，可任意组合。
3. **策略内联分支**：位移、特征值、灵敏度三处分别通过 `switch dispMethod` / `switch eigMethod` 内联切换差异，不额外抽象策略层（避免交叉引用的复杂化与风险）。
4. **依赖自洽**：`K_MutiGrid` 由 multilevel/pod 特征值分支内部构建；`dK` 由 cholesky 位移分支产出，full 特征值分支内兜底创建。
5. **旧脚本不动**：3 个旧主脚本原样保留；`TOPCA.m`、`Dmu_dK.m`、`Dmu_amg.m` 迁至 `backup/`。

---

## 2. 模块划分

系统划分为 10 个模块，按「主控 → 求解策略 → 支撑 → 输出」分层。

| 模块 | 职责 | 关键文件/函数 | 备注 |
| --- | --- | --- | --- |
| M1 配置与算例预设 | 参数化入口、算例预设（CB/MBB4）、位移/特征值方法预设 | `TopBuckMain.m`（第 1-3 节） | 替代 3 个主脚本开头 |
| M2 有限元装配 | 单元/稀疏装配、自由度、过滤算子 | `FEAnalysis2D/3D`、`DenFilter`、`fsparse` | 复用，不改 |
| M3 多重网格 | 粗化算子、`mgcg` 族迭代器 | `MGCG/prepcoarse2D/3D` + `TopBuckMain.m` 局部函数 | 4 个重复局部函数收敛为一份 |
| M4 位移求解 | 组装线性系统并求解位移 U | `TopBuckMain.m` 14.5 节 `switch dispMethod` | Cholesky / mgcg / agmg |
| M5 应力与 G 矩阵 | 应力、几何刚度 G、dGdU | `CentralStress2D/3D`、`GMatrix2D/3D`、`dGdUMartix2D/3D` | 复用，不改 |
| M6 特征值求解 | 求解屈曲特征值/向量 | `SolveEigen/MutiLevelEigen.m`、`POD.m`、`RitzEigen.m` + `TopBuckMain.m` `switch eigMethod` | eigs / 多层 / POD |
| M7 特征值灵敏度 | 计算 dmu/dx | `SolveEigen/DmuEigen.m`（合并版） | 替代 Dmu_dK + Dmu_amg |
| M8 聚合/投影/局部模态 | KS/Pnorm 聚合、密度投影、局部模态检测 | `AggragateAPrjFunction`、`LocalModeTest` | 复用，不改 |
| M9 优化器 GCMMA | 设计变量更新 | `MMA&OC/updateDesignGcMMA` 等 | 范围外，不改 |
| M10 输出与可视化 | 迭代信息、图、`.mat`、STL | `TopBuckMain.m` 内联 + `Top3dSTL2` | 主循环内联 |

---

## 3. 模块间关系与数据流

### 3.1 依赖关系

```
M1 配置/算例（TopBuckMain 开头，含 dispMethod/eigMethod）
  ├─▶ M2 有限元装配 ──▶ M3 多重网格
  │                       │
  │                       ▼
  │                    M4 位移求解（switch dispMethod） ──▶ M5 应力与 G 矩阵
  │                                                            │
  │                                                            ▼
  │                                                    M6 特征值求解（switch eigMethod）──▶ M7 特征值灵敏度
  │                                                            │
  │                                                            ▼
  │                                                    M8 聚合/局部模态
  │                                                            │
  │                                                            ▼
  │                                                    M9 GCMMA ──▶ 循环回 M4
  │
  └─▶ M10 输出与可视化（循环中每迭代 + 结束后）
```

- M1 是唯一入口，编排整个优化循环，持有 `OPT`、`FEM`、`Pu`、`Null` 等共享上下文。
- M4 依据 `dispMethod` 内联选择位移求解实现；M6、M7 依据 `eigMethod` 内联选择特征值/灵敏度实现。

### 3.2 主优化循环时序

```
参数配置 → FEM → 多重网格准备 → [循环]
  1. 参数增长(PK/PG/β/PNpAgg)
  2. 密度过滤+投影            (M8)
  3. 杨氏模量插值 + 组装 K     (M2)
  4. 位移求解 U               (M4, switch dispMethod)
  5. 应力 + 柔度灵敏度        (M5)
  6. 若含屈曲：
       组装 G                  (M5)
       特征值求解 mu/phi       (M6, switch eigMethod，multilevel/pod 内构建 K_MutiGrid)
       局部模态检测            (M8)
       特征值灵敏度 dmu        (M7, switch eigMethod)
       特征值聚合              (M8)
  7. 体积约束
  8. 优化问题定义 (switch opt)
  9. 对称性处理（仅 MBB4）
 10. GCMMA 更新设计变量       (M9)
 11. 打印/绘图/计时/内存      (M10)
 12. 收敛判断
[结束] → 保存 .mat/STL        (M10)
```

---

## 4. 关键接口设计

### 4.1 主入口 `TopBuckMain.m`

```matlab
function TopBuckMain(dispMethod, eigMethod, caseName, optType, Xinitial)
% dispMethod: 'cholesky' | 'mgcg' | 'agmg'
% eigMethod : 'full' | 'multilevel' | 'pod'
% caseName  : 'CB' | 'MBB4'
% optType   : 'BCV'（含屈曲）| 'CV'（不含屈曲）等
% Xinitial  : 初始密度（设计变量）列向量，长度 = nelx×nely×nelz
```

- 默认值：`'cholesky'` / `'full'` / `'CB'` / `'BCV'`；`Xinitial` 无默认值、必填，并做合法值校验。
- 位移方法与特征值方法独立校验，可任意组合。
- 设计变量经 `x = Xinitial; x(FEM.pasS) = 1; x(FEM.pasV) = 0;` 初始化（被动单元强制为 1 / 0）。

### 4.2 位移求解（14.5 节，`switch dispMethod`）

```matlab
switch dispMethod
    case 'cholesky'  % dK = decomposition(K_free,'chol','lower'); U(free) = dK \ F(free); xPre = x
    case 'mgcg'      % mgcg 预条件 CG，cosVD 阈值切「详细 / 简略」
    case 'agmg'      % [U(free),~,~,~] = agmg(K_free, full(F(free)), restart, tol, maxit, disp_amg, U(free)); xPre = x
end
```

### 4.3 特征值求解（14.7 节，`switch eigMethod`）

```matlab
switch eigMethod
    case 'full'       % eigs(matFun, nfree, TestEigen, 'sa')，dK 缺省时兜底创建
    case 'multilevel' % 分支内构建 K_MutiGrid → MutiLevelEigen(K_MutiGrid, G, Null, Pu, ...)
    case 'pod'        % 分支内构建 K_MutiGrid → MutiLevelEigen → POD → RitzEigen；按 cosVD 切「详细重建 / 复用 RB」
end
```

### 4.4 特征值灵敏度 `DmuEigen.m`（合并 Dmu_dK + Dmu_amg）

```matlab
function [dmu, adjV] = DmuEigen(FEM, OPT, K, dK, CMat, NDOF, dEG, dEK, EG, dZdu, phi, Z, KE, a1, a2, t2ind, mu, RealnEig, adjV, U, adjSolveMode)
% adjSolveMode: 'direct'(3D 直接分解反解) | 'agmg'(agmg 反解)
```

合并策略：保留两函数完全相同的「pDGp / pDKp / pDGDUp 组装」主体；仅 adjoint 反解处按 `adjSolveMode` 分支（3D 用 `dK\` 一次多右端，2D 用 `agmg` 逐列）。主脚本调用时按 `eigMethod` 选择：`full` 传 `'direct'`，`multilevel`/`pod` 传 `'agmg'`（并传空 `[]` 作 `dK`）。

### 4.5 输出与保存

- 输出目录统一为 `RunFile\<caseName>_<optType>_<dispMethod>_<eigMethod>\`，使不同方法组合互不覆盖。
- 结果文件名 `String = '<optType>_<caseName>_<dispMethod>_<eigMethod>'`，保存 `.mat` 与 STL 均含方法组合标识。

---

## 5. 目录/文件变更

### 5.1 新增

| 文件 | 说明 |
| --- | --- |
| `TopBuckMain.m` | 参数化主入口（合并 3 主脚本，含 `mgcg` 族局部函数） |
| `SolveEigen/DmuEigen.m` | 合并后的特征值灵敏度（替代 Dmu_dK + Dmu_amg） |

### 5.2 移动（至 `backup/`）

| 文件 | 说明 |
| --- | --- |
| `TOPCA.m` → `backup/TOPCA.m` | 已完成 |
| `SolveEigen/Dmu_dK.m` → `backup/Dmu_dK.m` | 已完成 |
| `SolveEigen/Dmu_amg.m` → `backup/Dmu_amg.m` | 已完成（原在 `SolveEigen/`，非 `Fem&An/`） |

### 5.3 未改动

- 旧 3 主脚本（`TopBuck_Full.m` / `TopBuck_MultiLevel.m` / `TopBuck_POD.m`）原样保留。
- `Fem&An/`、`MGCG/`、`MMA&OC/`、`agmg/`、`SolveEigen/` 其余文件复用不改。

> 说明：旧 3 主脚本仍会调用 `Dmu_dK`/`Dmu_amg`，二者已移入 `backup/`，故**旧脚本若直接运行会因缺函数而报错**。旧脚本仅作历史参考保留，不再保证可运行。

---

## 6. 新算法（本阶段不做）

按需求确认，「新算法先不用管」。现有三种特征值求解方式（`eigs` / `MutiLevelEigen` / `POD`+`RitzEigen`）与三种位移方式（Cholesky / `mgcg` / `agmg`）保持不变，不引入 LOBPCG、块 Krylov 等新算法。后续如需引入，再评估选型。

---

## 7. 关键设计决策

| # | 决策 | 理由 |
| --- | --- | --- |
| D1 | 位移求解与特征值求解解耦为 `dispMethod` + `eigMethod` 两个独立变量 | 需求要求「不共用一个变量」，允许任意方法组合 |
| D2 | 策略差异用 `switch dispMethod` / `switch eigMethod` 内联，不抽独立策略函数 | 降低交叉引用与参数传递复杂度，改动风险最小 |
| D3 | `Dmu_dK`+`Dmu_amg` 合并为 `DmuEigen`，adjoint 反解按 `adjSolveMode` 分模式 | 消除约 95% 重复代码，保留两种反解能力 |
| D4 | `mgcg` 族 4 个局部函数收敛为 `TopBuckMain.m` 内的一份局部函数 | 三脚本重复定义消除，主循环瘦身 |
| D5 | 输出目录按 `caseName_optType_dispMethod_eigMethod` 区分 | 不同方法组合结果互不覆盖，便于对比 |
| D6 | 新算法本阶段不做 | 需求明确「先不用管」 |
| D7 | `TOPCA.m`、`Dmu_dK.m`、`Dmu_amg.m` 移入 `backup/` | 备份后不再处理；旧脚本不再保证可运行 |
| D8 | 仅支持 CB 2D 与 MBB4 3D，对称性仅保留 MBB4 分支 | 需求 FR-5，清理其余 Geometry 分支 |
| D9 | `K_MutiGrid` 由 multilevel/pod 特征值分支内部构建 | 位移用 agmg 时不产生 K_MutiGrid，特征值分支自建以支持任意组合 |
| D10 | `dK` 由 cholesky 位移分支产出，full 特征值分支内兜底创建 | full 特征值/灵敏度需要 dK，兜底保证 dispMethod 非 cholesky 时仍可运行 |
| D11 | `xPre` 在 cholesky / agmg 位移分支也更新（`xPre = x`） | 保证 pod 特征值的 cosVD 复用基机制在任意 dispMethod 下都有效 |
| D12 | 主入口新增第 5 个参数 `Xinitial`，初始密度由调用方传入（脚本不再内置加载/生成） | 初始密度来源与脚本解耦，同一脚本可复用于不同初始构型 |
| D13 | CB 算例网格由 240×480 缩减为 120×240（`nl` 5→4） | 与当前代码实现保持一致（`240/2 × 480/2`） |

---

## 8. 遗留说明

1. 旧 3 主脚本因依赖已移入 `backup/` 的 `Dmu_dK`/`Dmu_amg`，直接运行会报缺函数错误；仅作历史参考。
2. 对比测试脚本（`benchmark_buckling.m`）按需求「先不对比」暂不编写。
3. 新算法选型待后续另行评估。
