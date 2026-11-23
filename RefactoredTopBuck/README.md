# 独立重构版本

此目录包含不覆盖项目原文件的 `TopBuckMain` 重构副本。主入口为 `TopBuckMainRefactored.m`；`TopBuckMainLegacy.m` 仅作原流程对照，不被入口调用。入口校验、算例配置、位移/特征值求解、目标约束组装、对称性和日志分别置于 `+tb/` 下；FEM、应力、灵敏度和 GCMMA 暂继续复用上层目录函数。

## 用法

在项目根目录的 MATLAB 会话中：

```matlab
addpath('RefactoredTopBuck');
X0 = 0.3*ones(120*240,1); % 演示输入；正式计算请换成自己的设计变量
TopBuckMainRefactored('mgcg','pod','CB','BCV',X0,'trial01');
```

`Xinitial` 为必须提供的列/行向量，密度范围为 `[0,1]`；`runTag` 可省略，由入口生成。结果写入本目录的 `RunFile/`，与原项目的结果隔离。入口支持 `dispMethod=cholesky/mgcg/agmg`、`eigMethod=full/multilevel/pod`、`caseName=CB/MBB4`，`optType=CV/BCV/BV/VBC/VBBC/CBV/CBBV`。其它组合会被拒绝。

## 改动

- 位移模块独立维护 `xRefDisp` 与 MGCG 预条件器，第一次 MGCG 求解强制详细构建。
- 特征模块独立维护 `xRefRB`，使用自由自由度内的 K-内积 POD 与 Ritz 投影；首次或基/参考设计缺失、**原始设计变量 `x`** 与上次建基时 `xRefRB` 的余弦低于 `cfg.solver.podDesignCosThreshold`（默认 `0.9996`），或 `penalK`/`penalG` 改变时重建。仅实际建基成功时更新 `xRefRB`；`beta` 不单独触发重建。残差超阈值或基更新失败时本轮回退全阶，不因此强制下一轮重建。
- 不再将随机向量混入首轮快照；详细分支使用 POD-Ritz 结果进入灵敏度。
- 减少实际使用模态以外的灵敏度计算，检查模态数量、初始化状态和输入尺寸；避免无效脚本调用、除零以及非屈曲情况下未定义的特征值历史。
- 对实际完成的迭代裁剪历史数组后保存。

`x` 是过滤/投影前的优化设计变量；`xPhys` 是本轮用于组装矩阵的投影密度。当前重建判据比较的是 `x`，因此单独修改 `beta`、但保持 `x` 和惩罚参数不变时，`xPhys` 的改变不会自动引发建基；这是当前策略的明确取舍。如果希望投影参数变化也强制建基，需要另行修改规则。

## 注意

新旧 POD 计算结果可能不同：K 内积截断、首轮快照及详细分支 Ritz 输出均改变了算法定义；不宣称数值等价。全阶正模态不足、粗网格失败或降阶残差过大时，可能触发昂贵的全阶回退。AGMG 逐列求解尚未实现 setup 复用。

此前曾用 MATLAB 做过小矩阵 POD/Ritz、POD 建基/复用与 MGCG 位移冒烟验证，并对当时的入口运行 `checkcode`；**最新以原始设计变量 `x` 判定重建的版本尚未重新测试**，历史测试结果不证明当前行为。`addpath('RefactoredTopBuck'); testRefactorSmoke` 是既有小矩阵测试命令，本轮文档更新未执行测试。未加载原多层函数的测试环境可能提示 fallback 警告。尚未运行 CB/MBB4 全迭代和多层收敛对比；建议先在小算例/较低 `OPT.maxit` 下验证目标、前五阶特征值、残差与运行时间，再用于生产算例。
