%%
% Xinitial = 1.*ones(OPT.nelx*OPT.nely*OPT.nelz,1);
% TopBuckMain('cholesky', 'full', 'CB',   'CV');
% load x_CB_CV.mat
% Xinitial = x_CB_CV;
% TopBuckMain('agmg', 'pod', 'CB',   'BCV',x_CB_CV);
%% CB
load x_CB_CV.mat
Xinitial = x_CB_CV;

% TopBuckMain('cholesky', 'multilevel', 'CB',   'BCV',x_CB_CV);

TopBuckMain('mgcg', 'pod', 'CB',   'BCV',x_CB_CV,'优化测试1');

% TopBuckMain('cholesky', 'full', 'CB',   'BCV',x_CB_CV);
%% MBB4
Xinitial = 1.*ones(36*36*48,1);

TopBuckMain('agmg', 'multilevel', 'MBB4',   'CV',Xinitial);

TopBuckMain('agmg', 'multilevel', 'MBB4',   'CBV',Xinitial);

TopBuckMain('agmg', 'pod', 'MBB4',   'CBV',Xinitial);

TopBuckMain('agmg', 'full', 'MBB4',   'CBV',Xinitial);