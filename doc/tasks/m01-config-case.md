# M01 配置与算例预设

- 模块职责：参数化主入口、算例预设（CB / MBB4）、位移/特征值方法预设、优化问题定义。
- 对应代码：`TopBuckMain.m` 开头（函数签名至 AMG 设置，约 1–140 行）。
- 依赖：无（顶层入口）。

## 子任务清单

- [x] 定义函数入口 `TopBuckMain(dispMethod, eigMethod, caseName, optType, Xinitial)`，前 4 参数提供默认值（`cholesky`/`full`/`CB`/`BCV`），`Xinitial` 为必填初始密度（无默认值），并做参数合法性校验（`dispMethod` ∈ cholesky/mgcg/agmg，`eigMethod` ∈ full/multilevel/pod）
- [x] `addpath` 5 个依赖目录（`MMA&OC` / `Fem&An` / `SolveEigen` / `MGCG` / `agmg\Matlab\`）
- [x] 设置公共屈曲优化参数（`AggregationFunction='Pnorm'`、`PNpAgg`、`maxPNpAgg`、`LowDensityLocalModeFlat`）
- [x] 按 `eigMethod` 设置 `CoarseSmooth`（full/pod → `gmres`，multilevel → `DampedSmooth`）
- [x] 实现 CB 算例预设（dim=2，120×240，nl=4，初始密度由 `Xinitial` 传入）
- [x] 实现 MBB4 算例预设（dim=3，36×48×36，nl=3，初始密度全 1）
- [x] 设置 `OPT.opt = optType` 并生成结果标识 `String = '<optType>_<caseName>_<dispMethod>_<eigMethod>'`
- [x] 按「含 B / 不含 B」+「eigMethod」设置 `maxit` / `LoopJudgeIter` / `soomthIter` / `penalK` / `penalG` / `maxKG`
- [x] 设置 GCMMA 参数（`move = 0.2`）
- [x] 设置过滤投影参数（`rmin` / `rminEl` / `eta` / `beta` / `betaStart` / `betaFactor` / `betaloop` / `maxbeta`）
- [x] 设置 AMG 参数（`restart` / `tol` / `maxit` / `disp_amg`）
- [x] 输出目录与 STL 目录按方法组合区分（`RunFile\<caseName>_<optType>_<dispMethod>_<eigMethod>\`）
- [x] 修复优化问题 `case ['B','V']` 分支引用未定义变量 `mupAgg`（按用户方式：注释掉引用行）
