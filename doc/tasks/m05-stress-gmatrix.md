# M05 应力与 G 矩阵

- 模块职责：应力、几何刚度矩阵 `G`、`dGdU`（屈曲灵敏度所需的几何刚度导数）。
- 对应代码：`TopBuckMain.m` 第 8 节（dGdU）、第 14.6 节（应力）、第 14.7 节（G 组装）。
- 依赖：M01（`OPT`）、M02（`FEM`、`IkG`）、M04（`U`）。
- 复用文件：`Fem&An/CentralStress2D/3D.m`、`Fem&An/GMatrix2D/3D.m`、`Fem&An/dGdUMartix2D/3D.m`。

## 子任务清单

- [x] 按 `OPT.dim` 计算 `dZdu`（`dGdUMartix3D` / `dGdUMartix2D`，仅含 `B` 时）
- [x] 按 `OPT.dim` 计算应力 `Stress`（`CentralStress3D` / `CentralStress2D`）
- [x] 按 `OPT.dim` 组装几何刚度矩阵 `G`（`GMatrix3D` / `GMatrix2D`，仅含 `B` 时）
