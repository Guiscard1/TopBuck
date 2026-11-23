# TopBuckMain 独立重构计划

## 目标
在 `RefactoredTopBuck/` 建立与原代码隔离的重构版本，原目录下的 `TopBuckMain.m` 及其依赖不直接覆盖。

## 已实现的结构
- `TopBuckMainRefactored.m`：保留原优化主循环，接入独立位移/特征模块，限制结果路径在重构目录。
- `TopBuckMainLegacy.m`：未经重构的原版副本，供比较；新入口不调用它。
- `+tb/validateInput.m`、`+tb/configure.m`、`+tb/buildOptimizationConfig.m`：输入校验、算例与求解器参数配置。
- `+tb/assembleOptimizationProblem.m`、`+tb/applySymmetry.m`、`+tb/logIteration.m`：目标约束、对称性和迭代日志。
- `+tb/solveDisplacement.m`：Cholesky/AGMG/MGCG 位移求解；MGCG 状态、首次重建和详细/简略计算。
- `+tb/solveBuckling.m`：full/multilevel/POD 特征求解、自由度空间及独立的基重建状态。
- `+tb/podKInner.m`、`+tb/ritzEigen.m`：K 内积基与 Ritz 投影及残差检查。

## 后续可选拆分
- 将仍在主脚本内的 FEM、过滤、灵敏度、优化更新、绘图和结果保存逐步抽取为模块。
- 多层数值流程目前复用原版 `MutiLevelEigen`；尚未完成多层/MBB4 全过程回归。
- AMG 求解目前仍按列调用，未引入跨位移/伴随/特征的共享 setup；这项优化需要比较与验证 AGMG 接口。


## 设计原则
1. 原代码不修改；新版本通过 `addpath` 使用已有 FEM、应力、G 矩阵、GCMMA 等基础函数。
2. 特征值内部统一使用 `FEM.free` 自由度空间，返回主流程前再嵌回全局空间。
3. `xRefDisp` 与 `xRefRB` 分离，不能共用 `xPre`。
4. POD 重建的当前实现以主循环传入的**原始设计变量 `x`**（非投影后的 `xPhys`）和上次成功建基时的 `state.xRefRB` 计算余弦，阈值由 `cfg.solver.podDesignCosThreshold` 指定（默认 `0.9996`）。首次调用、参考设计或基缺失、设计余弦低于阈值，或 `penalK`/`penalG` 改变时重建；仅建基成功后更新 `xRefRB` 并清除 `rbNeedsRebuild`。`beta` 不单独触发重建；因为当前比较的是 `x`，仅由 `beta` 改变导致的 `xPhys` 变化**不会**触发设计余弦判据。Ritz 残差过大或复用更新失败仅用于本轮全阶回退，不作为下一轮重建请求。
5. 所有 eigs/Ritz/AGMG 结果统一检查维度、有限性、正特征值数量和残差。
6. 首先保证流程和状态管理清晰，再逐步替换高成本求解器实现。

## 当前验证边界
此前曾在 MATLAB 2025 中对小矩阵 K-POD/Ritz、POD 首次建基/复用以及 MGCG/Cholesky 位移运行冒烟测试，并对当时的入口运行 `checkcode`；**当前以 `x` 判据控制重建的改动未重新测试**，上述历史结果不能视为当前版本的验证。仍需对 CB 2D、MBB4 3D 运行完整优化回归；粗网格多层求解器及 MEX/AGMG 性能和收敛尚未验证，不应将重构视为与原算法数值完全等价。
