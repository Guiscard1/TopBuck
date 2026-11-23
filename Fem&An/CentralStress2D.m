function [Sigma]=CentralStress2D(OPT,FEM,U)

% FEM=struct();
% FEM.NumElement=NumElement;
% FEM.NumNode=NumNode;
% FEM.ElementSize=ElementSize;
% FEM.Node=Node;
% FEM.ElementNode=ElementNode;
% FEM.ElementCenXY=ElementCenXY;
% FEM.cMat=cMat;
% FEM.nDof=nDof;
nu=OPT.nu;
XY = [-1,-1;
    1,-1;
    1,1;
    -1,1].*FEM.ElementSize/2;
% GaussPoint=[
%     -1/sqrt(3),-1/sqrt(3);
%     1/sqrt(3),-1/sqrt(3);
%     1/sqrt(3),1/sqrt(3);
%     -1/sqrt(3),1/sqrt(3);
%     ];
% Wight=[1;1;1;1];
D=[1,nu,0;nu,1,0;0,0,(1-nu)/2]/(1-nu^2);
lMat = zeros(3, 4); lMat(1, 1) = 1; lMat(2, 4) = 1; lMat(3, 2:3) = 1;
B0 = @(gradN) lMat * kron(gradN,eye(2));
% B1=@(gradN) [kron( gradN ,[1,0]);
%             kron( gradN ,[0,1])];
dN = @(xi,zi) 0.25*[zi-1,1-zi,1+zi,-1-zi;
    xi-1,-1-xi,1+xi,1-xi];

Sigma=(D*B0((dN(0,0)*XY)\dN(0,0))*U(FEM.cMat)')';

end
