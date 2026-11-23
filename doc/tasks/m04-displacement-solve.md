# M04 位移求解

- 模块职责：组装线性系统并求解位移 `U`，3 种方法按 `dispMethod` 切换。
- 对应代码：`TopBuckMain.m` 第 14.5 节 `switch dispMethod`。
- 依赖：M02（`K`、`F`、`FEM`）、M03（`Pu`、`Null`、`mgcg` 族）、`agmg`。
- 策略：
  - `cholesky`：Cholesky 直接分解，产出 `dK` 供 full 特征值/灵敏度复用。
  - `mgcg`：`mgcg` 预条件 CG，详细/简略自适应（按 `cosVD` 阈值）。
  - `agmg`：代数多重网格 `agmg` 迭代求解。

## 子任务清单

- [x] `cholesky` 分支：`decomposition(K(free,free),'chol','lower')` + 反解得到 `U`，产出 `dK`，更新 `xPre = x`
- [x] `mgcg` 分支：详细计算（构建 `Kpre` + `chol` + `mgcg`）
- [x] `mgcg` 分支：简略计算（`mgcgMatrixFree`）
- [x] `mgcg` 分支：用 `cosVD` 阈值切换详细/简略
- [x] `agmg` 分支：`agmg(K(free,free), full(F(free)), restart, tol, maxit, disp_amg, U(free))`，更新 `xPre = x`
