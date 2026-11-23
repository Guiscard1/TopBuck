
%% CB
load x_CB_CV.mat
Xinitial = min(max(1e-6,x_CB_CV),1);
addpath('RefactoredTopBuck');
TopBuckMainRefactored('mgcg','pod','CB','BCV',Xinitial,'refa-code');

%% MBB4
Xinitial = 1.*ones(36*36*48,1);

