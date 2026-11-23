# M08 聚合 / 投影 / 局部模态

- 模块职责：KS/Pnorm 聚合、密度投影、局部模态检测。
- 对应代码：`TopBuckMain.m` 第 5 节（聚合/投影函数注入）、第 14.2 节（投影）、第 14.7 节（局部模态与聚合）。
- 依赖：M01（`OPT`）、M02（`FEM`、`KE`）、M06（`mu`、`phi`）、M07（`dmu`）。
- 复用文件：`Fem&An/AggragateAPrjFunction.m`、`SolveEigen/LocalModeTest.m`。

## 子任务清单

- [x] 调用 `AggragateAPrjFunction` 注入聚合/投影匿名函数（`fKS`/`dKS`/`fPNormN`/`dfPNormN`/`prj`/`dprj`）
- [x] 密度投影（`prj` / `dprj`）与 `dxPhysdxTilde` 计算
- [x] 局部模态检测 `LocalModeTest`（低密度/固体局部/SIAD 三类）
- [x] KS/Pnorm 聚合 `switch`（`muAgg` / `dmuAgg`）
- [x] 按 `opt` 分支生成约束项（`dgmu` / `gmuBLF` / `gmuBLF1` / `gmuBLF2`）
