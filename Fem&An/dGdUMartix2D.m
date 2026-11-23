
function [dZdu,dGdU]=dGdUMartix2D(OPT,FEM,indM2,t2ind)

GaussPoint=[
    -1/sqrt(3),-1/sqrt(3);
    1/sqrt(3),-1/sqrt(3);
    1/sqrt(3),1/sqrt(3);
    -1/sqrt(3),1/sqrt(3);
    ];
ElementSize=FEM.ElementSize;
Wight=[1;1;1;1];
XY = [-1,-1;
    1,-1;
    1,1;
    -1,1].*ElementSize/2;
nu=OPT.nu;
D=[1,nu,0;nu,1,0;0,0,(1-nu)/2]/(1-nu^2);
lMat = zeros(3, 4); lMat(1, 1) = 1; lMat(2, 4) = 1; lMat(3, 2:3) = 1;
B0 = @(gradN) lMat * kron(gradN,eye(2));
dN = @(xi,zi) 0.25*[zi-1,1-zi,1+zi,-1-zi;
                    xi-1,-1-xi,1+xi,1-xi]; 
% [t2ind] = deal([ 2,3,4,6,7,9 ]); 
dZdu = zeros(10,8); 
dGdU=zeros(8*8,8);
for ii = 1 : 8                    
    tt = 0; Uvec = zeros(8,1); Uvec(ii,1) = 1;
    se = D*B0((dN(0,0)*XY)\dN(0,0))*Uvec;
    for iGauss=1:numel(Wight)
        xi=GaussPoint(iGauss,1);
        zi=GaussPoint(iGauss,2);    
        w = det(dN(xi,zi)*XY);    
        gradN= (dN(xi,zi)*XY)\dN(xi,zi);
        B1 = [kron(gradN,[1,0]); kron(gradN,[0,1])];
        tt = tt+(B1)'*kron(eye(2),[se(1),se(3);se(3),se(2)])*(B1)*w; % current contribution to dG/du_i
    end
    dGdU(:,ii)=tt(:);
    dZdu(:,ii) = tt(indM2)';                     % extract independent coefficients
end
dZdu(t2ind,:) = 2*dZdu(t2ind,:);
