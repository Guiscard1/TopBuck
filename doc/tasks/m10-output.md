# M10 输出与可视化

- 模块职责：迭代信息、绘图、`.mat` 保存、STL 输出、目录组织。
- 对应代码：`TopBuckMain.m` 第 4 节（目录）、第 14.12–14.15 节（打印/绘图/计时/收敛）、第 15 节（保存）。
- 依赖：M01（`OPT`、`String`）、M04（`U`）、M06（`mu`）、M09（`x`、`ch`）。
- 复用文件：`Top3dSTL2.m`。

## 子任务清单

- [x] 输出目录按方法组合区分（`RunFile\<caseName>_<optType>_<dispMethod>_<eigMethod>\`）
- [x] 迭代信息打印 + `IterationInfo.txt` 追加写入
- [x] 每迭代绘图（2D `contourf` / 3D `isosurface`）
- [x] 循环计时（`IteraionInfoTime`）与内存监控（`memory`）
- [x] 收敛判断（`ch < 1e-2` 且 `loop > LoopJudgeIter`）
- [x] 保存 `.mat`（含 `B` / 不含 `B` 两种结构）
- [x] STL 输出（`Top3dSTL2`）
- [x] `README.md` 更新（主脚本说明改为 3 组合 + `TopBuckMain`，修正 `TopBuck_Mutilevel` 拼写）
