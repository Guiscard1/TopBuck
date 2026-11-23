# M09 优化器 GCMMA

- 模块职责：设计变量更新（GCMMA），本模块**范围外，不改动**，仅复用。
- 对应代码：`TopBuckMain.m` 第 14.11 节（更新设计变量调用）。
- 依赖：M01（`GcMMA`、`FEM.act`）、M08（`g0`/`dg0`/`g1`/`dg1`）。
- 复用文件：`MMA&OC/updateDesignGcMMA.m`、`MMA&OC/gcmmasub.m`、`MMA&OC/subsolv.m`、`MMA&OC/asymp.m`。

## 子任务清单

- [x] 调用 `updateDesignGcMMA` 更新设计变量 `x` 与收敛量 `ch`
- [x] 复用 `gcmmasub` / `subsolv` / `asymp`（不改动）
