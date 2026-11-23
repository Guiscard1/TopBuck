# M02 有限元装配

- 模块职责：单元/稀疏装配、自由度、密度过滤算子。
- 对应代码：`TopBuckMain.m` 第 6 节（FEM）与第 9 节（密度过滤）。
- 依赖：M01（`OPT` 参数）。
- 复用文件：`Fem&An/FEAnalysis2D.m`、`Fem&An/FEAnalysis3D.m`、`Fem&An/DenFilter.m`、`Fem&An/fsparse.m`。

## 子任务清单

- [x] 按 `OPT.dim` 调用 `FEAnalysis3D` / `FEAnalysis2D` 获取 `FEM / F / KeLowSys / KE / IkG / iK / jK / Iar / a1 / a2`
- [x] 设置 3D 的 `indM` / `t2ind` / `indM2` 索引
- [x] 设置 2D 的 `indM` / `t2ind` / `indM2` 索引
- [x] 提取 `CMat` / `NDOF` / `nact` / `nelem`
- [x] 按 `OPT.dim` 调用 `DenFilter` 生成密度过滤算子 `H`
