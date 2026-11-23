function [x_new, GcMMA] = updateDesignGcMMA(loop, x, act, g0, dg0, g1, dg1, GcMMA)
% 使用移动渐近线法(MMA)更新设计变量
% 输入:
%   loop   - 当前迭代次数(从1开始)
%   x_act  - 当前活跃设计变量值 (nact×1)
%   move   - 移动限
%   m      - 约束个数
%   g0     - 目标函数值 (标量)
%   dg0    - 目标函数梯度 (nact×1)
%   g1     - 约束函数值 (m×1)
%   dg1    - 约束函数梯度 (m×nact)
%   state  - MMA内部状态结构体(首次调用可传空结构体)
% 输出:
%   x_new  - 更新后的活跃设计变量 (nact×1)
%   state  - 更新后的状态结构体

x_act=x(act);
x_new=x;
nact = length(x_act);
xmin = max(0, x_act - GcMMA.move);
xmax = min(1, x_act + GcMMA.move);

% 初始化状态 (首次迭代)
if loop == 1
    GcMMA.xold1     = x_act;
    GcMMA.xold2     = x_act;
    GcMMA.epsimin   = 1e-7;
    GcMMA.eeem      = ones(GcMMA.m,1);
    GcMMA.zerom     = zeros(GcMMA.m,1);
    GcMMA.cc        = 10000 * GcMMA.eeem;
    GcMMA.a0        = 1;
    GcMMA.raa0      = 0.0001;
    GcMMA.raa0eps   = 1e-7;
    GcMMA.d         = GcMMA.eeem;
    GcMMA.a         = GcMMA.zerom;
    GcMMA.raa       = 0.0001 * GcMMA.eeem;
    GcMMA.raaeps    = 1e-6 * GcMMA.eeem;
    GcMMA.low       = xmin;
    GcMMA.upp       = xmax;
else
    % 确保状态字段存在(防止不完整)
    if ~isfield(GcMMA, 'low'), GcMMA.low = xmin; end
    if ~isfield(GcMMA, 'upp'), GcMMA.upp = xmax; end
end

% 更新渐近线
[low, upp, raa0, raa] = asymp(loop, nact, x_act, GcMMA.xold1, GcMMA.xold2, ...
    xmin, xmax, GcMMA.low, GcMMA.upp, GcMMA.raa0, GcMMA.raa, ...
    GcMMA.raa0eps, GcMMA.raaeps, dg0(act),dg1(act,:)');

% 调用MMA子问题求解器
[xgcmma, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~] = ...
    gcmmasub(GcMMA.m, nact, loop, GcMMA.epsimin, x_act, xmin, xmax, low, upp, ...
    raa0, raa, g0, dg0(act),g1, dg1(act,:)', GcMMA.a0, GcMMA.a, GcMMA.cc, GcMMA.d);

% 更新状态
GcMMA.xold2 = GcMMA.xold1;
GcMMA.xold1 = x_act;
GcMMA.low   = low;
GcMMA.upp   = upp;
GcMMA.raa0  = raa0;
GcMMA.raa   = raa;

% 确保设计变量在界限内

x_new(act)=xgcmma;
GcMMA.ch = max(abs(xgcmma - x_act));

end
