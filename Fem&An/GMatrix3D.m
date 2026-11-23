function [Z,G] = GMatrix3D( FEM, EG, Stress,IkG)

% 输入参数说明保持不变

GaussPoint = [-1, -1, -1; 
    1, -1, -1; 
    1, 1, -1; 
    -1, 1, -1;
    -1, -1, 1; 
    1, -1, 1; 
    1, 1, 1; 
    -1, 1, 1] / sqrt(3);
Wight = ones(8, 1);

XYZ = 0.5*diag([FEM.ElementSizeX,FEM.ElementSizeY,FEM.ElementSizeZ]) * [ ...
    -1 -1 -1;
    1 -1 -1;
    1  1 -1;
    -1  1 -1;
    -1 -1  1;
    1 -1  1;
    1  1  1;
    -1  1  1]';
XYZ = XYZ'; % 8x3
% Strain-displacement matrix (B-matrix) helper
% lMat = zeros(6, 9);  %  [ xx,yy,zz,xy,yz,xz]
% lMat(1, 1) = 1; 
% lMat(2, 5) = 1; 
% lMat(3, 9) = 1;    
% lMat(4, 2) = 1; 
% lMat(4, 4) = 1; 
% lMat(5, 6) = 1; 
% lMat(5, 8) = 1;
% lMat(6, 3) = 1; 
% lMat(6, 7) = 1;
% 形函数导数计算 (保持不变)
dN = @(xi, yi, zi) (1/8) * [
    -(1-yi)*(1-zi), (1-yi)*(1-zi), (1+yi)*(1-zi), -(1+yi)*(1-zi), -(1-yi)*(1+zi), (1-yi)*(1+zi), (1+yi)*(1+zi), -(1+yi)*(1+zi);
    -(1-xi)*(1-zi), -(1+xi)*(1-zi), (1+xi)*(1-zi), (1-xi)*(1-zi), -(1-xi)*(1+zi), -(1+xi)*(1+zi), (1+xi)*(1+zi), (1-xi)*(1+zi);
    -(1-xi)*(1-yi), -(1+xi)*(1-yi), -(1+xi)*(1+yi), -(1-xi)*(1+yi), (1-xi)*(1-yi), (1+xi)*(1-yi), (1+xi)*(1+yi), (1-xi)*(1+yi)];
l=[(1:8),(2:8),(3:8),(4:8),(5:8),(6:8),(7:8),8;
    ones(1,8)*1,ones(1,7)*2,ones(1,6)*3,ones(1,5)*4,ones(1,4)*5,ones(1,3)*6,ones(1,2)*7,8]';
% 初始化输出矩阵
Z = zeros(FEM.NumElement, 36);
for iGauss = 1:8
    xii = GaussPoint(iGauss, 1);
    yii = GaussPoint(iGauss, 2);
    zii = GaussPoint(iGauss, 3);
    dN_local = dN(xii, yii, zii);
    % 计算雅可比矩阵和权重
    J = dN(xii, yii, zii) * XYZ;
    % J = dN_local * ElXYZ;
    w = det(J) * Wight(iGauss);
    % 计算物理坐标下的形函数梯度
    gradN = J \ dN_local;  % 3x8矩阵
    a = gradN(1,:); b = gradN(2,:); c = gradN(3,:);
    B = zeros(6,36);
    for iUniq = 1:36         %  [ xx,yy,zz,xy,yz,xz]
        B(:,iUniq) = [
            a(l(iUniq,1))*a(l(iUniq,2)); ...
            b(l(iUniq,1))*b(l(iUniq,2)); ...
            c(l(iUniq,1))*c(l(iUniq,2));
            a(l(iUniq,1))*b(l(iUniq,2))+b(l(iUniq,1))*a(l(iUniq,2));...
            b(l(iUniq,1))*c(l(iUniq,2))+c(l(iUniq,1))*b(l(iUniq,2));...
            a(l(iUniq,1))*c(l(iUniq,2))+c(l(iUniq,1))*a(l(iUniq,2));
            ];
    end
    % ----------- current contribution to (unique ~= 0) elements of keG
    Z = Z+Stress*B*w;
end
%---------------------------------------------
sG = reshape((EG.*Z)',36*FEM.NumElement,1);
G = fsparse(IkG(:,1)+1,IkG(:,2)+1,sG,[FEM.nDof,FEM.nDof])...
    +fsparse(IkG(:,1)+2,  IkG(:,2)+2,  sG,[FEM.nDof,FEM.nDof])...
    +fsparse(IkG(:,1),  IkG(:,2),  sG,[FEM.nDof,FEM.nDof]);                    % assemble global G matrix
G = G+G'-diag(diag(G));
end











