
function [Z,G]=GMatrix2D(FEM,EG,Stress,IkG)
% FEM=struct();
% FEM.NumElement=NumElement;
% FEM.NumNode=NumNode;
% FEM.ElementSize=ElementSize;
% FEM.Node=Node;
% FEM.ElementNode=ElementNode;
% FEM.ElementCenXY=ElementCenXY;
% FEM.cMat=cMat;
% FEM.nDof=nDof;

% nu=OPT.nu;
GaussPoint=[
    -1/sqrt(3),-1/sqrt(3);
    1/sqrt(3),-1/sqrt(3);
    1/sqrt(3),1/sqrt(3);
    -1/sqrt(3),1/sqrt(3);
    ];
Wight=[1;1;1;1];

XY = [-1,-1;
    1,-1;
    1,1;
    -1,1].*FEM.ElementSize/2;
% D=[1,nu,0;nu,1,0;0,0,(1-nu)/2]/(1-nu^2);
lMat = zeros(3, 4); lMat(1, 1) = 1; lMat(2, 4) = 1; lMat(3, 2:3) = 1;
% B0 = @(gradN) lMat * kron(gradN,eye(2));
% B1=@(gradN) [kron( gradN ,[1,0]);
%             kron( gradN ,[0,1])];
dN = @(xi,zi) 0.25*[zi-1,1-zi,1+zi,-1-zi;
                    xi-1,-1-xi,1+xi,1-xi]; 

Z = zeros(FEM.NumElement,10);  
l = [1,1;
    2,1;
    3,1;
    4,1;
    2,2;
    3,2;
    4,2;
    3,3;
    4,3;
    4,4];
for iGauss=1:numel(Wight)
    
    xi=GaussPoint(iGauss,1);
    zi=GaussPoint(iGauss,2);            
    w = det(dN(xi,zi)*XY)*Wight(iGauss);                      
    gradN = (dN(xi,zi)*XY)\dN(xi,zi);                           
    a = gradN(1,:); b = gradN(2,:); 
    
    BB = zeros(3,10);

    for jj = 1:10
        BB(:,jj) = [a(l(jj,1))*a(l(jj,2)); ...
                    b(l(jj,1))*b(l(jj,2)); ...
                    b(l(jj,2))*a(l(jj,1))+b(l(jj,1))*a(l(jj,2))];
    end
   
    Z = Z+Stress*BB*w;

end

sG = reshape((EG.*Z)',10*FEM.NumElement,1);
G = fsparse(IkG(:,1)+1,IkG(:,2)+1,sG,[FEM.nDof,FEM.nDof])+...
    fsparse(IkG(:,1),  IkG(:,2),  sG,[FEM.nDof,FEM.nDof]);                    % assemble global G matrix
G = G+G'-diag(diag(G));



%------------------------------------------------------------
