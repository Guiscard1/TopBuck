

function [starinEnergy,LowDensityMode,SolidLocalMode,SIADLocalMode]=LocalModeTest(OPT,FEM,KE,phiTest,mu,EK,xPhys)
%----------------------------应变能比例----------------------------
OPT.LowModeSh=0.6;
np=size(phiTest,2);
starinEnergy=zeros(FEM.NumElement,np);
for inEig=1:np
    iMode=phiTest(:,inEig);
    starinEnergy(:,inEig)=EK.*sum(  (iMode(FEM.cMat)*KE).*iMode(FEM.cMat)   ,2);
end
MaxStarinEnergy=(max(starinEnergy));
% ------------低密度模态检测--------------
LowDensityIndex=xPhys<=0.1;
LowDensityStrainEnergy=sum(starinEnergy(LowDensityIndex,:),1);
LowDensityStrainEnergyRatio=LowDensityStrainEnergy;
% disp("ratio")
% disp(LowDensityStrainEnergyRatio(1:4))
LowDensityMode=find(LowDensityStrainEnergyRatio>OPT.LowModeSh);
%---------------固体局部模态检测-------------
SolidLocalModeRaito= 0.25.*(mu')./MaxStarinEnergy;
% SolidLocalModeRaito= (mu')./(max(starinEnergy))./4;
SolidLocalMode=find(SolidLocalModeRaito<1);
% ---------------SIAD----------------
betaTh=0.01;
xPhysTh=0.1;
phiTh=betaTh.*MaxStarinEnergy;
ElLargeElTh=sum(xPhys>xPhysTh);
SIADLocalModeRatio=zeros(1,np);
for  inEig=1:np
    sE=starinEnergy(:,inEig);
    SIADLocalModeRatio(inEig)=sum(sE>phiTh(inEig))./ElLargeElTh;
end
SIADLocalMode=find(SIADLocalModeRatio<0.1);
end
