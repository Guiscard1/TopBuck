# M03 多重网格

- 模块职责：粗化算子、`mgcg` 族迭代器（预条件 CG + V 循环 + 平滑器）。
- 对应代码：`TopBuckMain.m` 第 7 节（多重网格准备）与文件末尾局部函数（16 节）。
- 依赖：M01（`OPT.nl`、`OPT.dim`）、M02（`FEM`）。
- 复用文件：`MGCG/prepcoarse2D.m`、`MGCG/prepcoarse3D.m`。

## 子任务清单

- [x] 按 `OPT.dim` 生成粗化算子 `Pu`（`prepcoarse3D` / `prepcoarse2D`）
- [x] 构造 `Null` 矩阵（固定自由度对应位置置 0）
- [x] 局部函数 `mgcg`（一份，V 循环预条件 CG）
- [x] 局部函数 `mgcgMatrixFree`（无矩阵乘法的 CG）
- [x] 局部函数 `VCycle`（多重网格 V 循环）
- [x] 局部函数 `smthdmpjac`（阻尼 Jacobi 平滑器）
