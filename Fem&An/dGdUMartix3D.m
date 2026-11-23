
function [dZdu,dGdU]=dGdUMartix3D(OPT,FEM,indM2,t2ind)

GaussPoint=[-1,-1,-1;
    1,-1,-1;
    1,1,-1;
    -1,1,-1;
    -1,-1,1;
    1,-1,1;
    1,1,1;
    -1,1,1]./sqrt(3);

Wight=ones(8,1);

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

nu=OPT.nu;
% 3D linear elastic constitutive matrix
D = (1 / ((1 + nu) * (1 - 2 * nu))) * [1 - nu, nu, nu, 0, 0, 0;
    nu, 1 - nu, nu, 0, 0, 0;
    nu, nu, 1 - nu, 0, 0, 0;
    0, 0, 0, (1 - 2 * nu) / 2, 0, 0;
    0, 0, 0, 0, (1 - 2 * nu) / 2, 0;
    0, 0, 0, 0, 0, (1 - 2 * nu) / 2];

% Strain-displacement matrix (B-matrix) helper
lMat = zeros(6, 9);  %  [ xx,yy,zz,xy,yz,xz]
lMat(1, 1) = 1; 
lMat(2, 5) = 1; 
lMat(3, 9) = 1;    
lMat(4, 2) = 1; 
lMat(4, 4) = 1; 
lMat(5, 6) = 1; 
lMat(5, 8) = 1;
lMat(6, 3) = 1; 
lMat(6, 7) = 1;

B0 = @(gradN) lMat * kron(gradN,eye(3));
dN = @(xi,yi,zi) (1/8)*[  -(1-yi)*(1-zi),(1-yi)*(1-zi),(1+yi)*(1-zi),-(1+yi)*(1-zi),-(1-yi)*(1+zi),(1-yi)*(1+zi),(1+yi)*(1+zi),-(1+yi)*(1+zi);
    -(1-xi)*(1-zi),-(1+xi)*(1-zi),(1+xi)*(1-zi),(1-xi)*(1-zi),-(1-xi)*(1+zi),-(1+xi)*(1+zi),(1+xi)*(1+zi),(1-xi)*(1+zi);
    -(1-xi)*(1-yi),-(1+xi)*(1-yi),-(1+xi)*(1+yi),-(1-xi)*(1+yi),(1-xi)*(1-yi),(1+xi)*(1-yi),(1+xi)*(1+yi),(1-xi)*(1+yi)];

dZdu = zeros(36,24);
dGdU=zeros(24*24,24);
for ii = 1 : 24
    Uvec = zeros(24,1); Uvec(ii,1) = 1;
    se = (D*B0((dN(0,0,0)*XYZ)\dN(0,0,0))*Uvec);
    sx=se(1); sy=se(2); sz=se(3); txy=se(4); txz=se(6);tyz=se(5);
    se2 = [sx, txy, txz;
        txy, sy, tyz;
        txz, tyz, sz];
    tt=zeros(24,24);
    for iGauss=1:numel(Wight)
        xii=GaussPoint(iGauss,1);
        yii=GaussPoint(iGauss,2);
        zii=GaussPoint(iGauss,3);
        J=dN(xii,yii,zii)*XYZ;
        w = det(J)*Wight(iGauss);
        gradN= (J)\dN(xii,yii,zii);
        B1 = [kron(gradN,[1,0,0]); kron(gradN,[0,1,0]);kron(gradN,[0,0,1])];
        tt = tt+(B1)'* (kron(eye(3),se2)) *(B1)*w;
    end
    dGdU(:,ii)=tt(:);
    dZdu(:,ii) = tt(indM2)';                     % extract independent coefficients
end
dZdu(t2ind,:) = 2*dZdu(t2ind,:);
end
