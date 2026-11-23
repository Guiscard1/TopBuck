# M06 特征值求解

- 模块职责：求解屈曲特征值/特征向量，3 种方法按 `eigMethod` 切换。
- 对应代码：`TopBuckMain.m` 第 14.7 节 `switch eigMethod`（特征值块）。本文为原入口的历史任务记录；独立重构版 `RefactoredTopBuck/+tb/solveBuckling.m` 的 POD 重建判据见 `doc/refactor-plan.md`，不是下述 `cosVD` 规则。
- 依赖：M02（`K`、`FEM`）、M03（`Pu`、`Null`）、M05（`G`）。
- 复用文件：`SolveEigen/MutiLevelEigen.m`、`SolveEigen/POD.m`、`SolveEigen/RitzEigen.m`。
- 策略：
  - `full`：MATLAB `eigs`（Cholesky 分解 + 算子），`dK` 缺省时兜底创建。
  - `multilevel`：分支内构建 `K_MutiGrid` → `MutiLevelEigen`。
  - `pod`：分支内构建 `K_MutiGrid` → `MutiLevelEigen` + `POD` + `RitzEigen`（按 `cosVD` 切「详细重建 / 复用 RB」）。

## 子任务清单

- [x] `full` 分支：`dK` 缺省时兜底 `decomposition(K_free,'chol','lower')`，构造 `matFun = @(x) dK\(G_free*x)`，`eigs` 求 `'sa'` 最小特征值，`sort` 降序，K-归一化
- [x] `multilevel` 分支：分支内构建 `K_MutiGrid`（Null 约束 + Galerkin 粗化）→ 调用 `MutiLevelEigen` 并记录 `TotallRes1F` / `TotallRes2F`
- [x] `pod` 分支：分支内构建 `K_MutiGrid` → 详细重建（`MutiLevelEigen` + 快照 `[phi_Coarse, phi]` + `POD` 能量截断 + `RitzEigen`）
- [x] `pod` 分支：当 `numel(mu_Coarse) < OPT.nEig` 时回退全阶 `eigs`
- [x] `pod` 分支：`cosVD` 阈值切 `else` 分支复用 `RB`（`RitzEigen`）
