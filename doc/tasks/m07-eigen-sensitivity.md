# M07 特征值灵敏度

- 模块职责：计算屈曲特征值灵敏度 `dmu/dx`，合并 `Dmu_dK` 与 `Dmu_amg` 为单一实现。
- 对应代码：`SolveEigen/DmuEigen.m`（新建）与 `TopBuckMain.m` 灵敏度调用处（`switch eigMethod`）。
- 依赖：M02（`K`、`FEM`、`CMat`）、M05（`G`、`Z`、`dZdu`）、M06（`mu`、`phi`）。
- 调用约定（按 `eigMethod`）：`full` 传 `adjSolveMode='direct'`（3D 直接分解，需 `dK`）；`multilevel`/`pod` 传 `'agmg'`（并传空 `[]` 作 `dK`）。

## 子任务清单

- [x] 创建 `SolveEigen/DmuEigen.m`（合并 `Dmu_dK` + `Dmu_amg`）
- [x] 实现 `adjSolveMode` 参数（`'direct'` / `'agmg'`）
- [x] 实现 3D `direct` 反解分支（`dK \` 一次多右端）
- [x] 实现 `agmg` 反解分支（2D 与 3D-agmg 逐列反解）
- [x] 实现 `pDGp` / `pDKp` / `pDGDUp` 组装（3D 与 2D 两套）
- [x] 主脚本接线（按 `eigMethod`）：`full` 调用 `'direct'`，`multilevel`/`pod` 调用 `'agmg'`
- [x] 旧文件 `Dmu_dK.m` / `Dmu_amg.m` 移入 `backup/`
