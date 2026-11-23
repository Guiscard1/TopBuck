function [FEM,F,KeLowSys,KE,IkG,iK , jK ,Iar,a1,a2]=...
    FEAnalysis3D(OPT)
%% 计算基本参数
ElementSizeX = OPT.Lx / OPT.nelx;
ElementSizeY = OPT.Ly / OPT.nely;
ElementSizeZ = OPT.Lz / OPT.nelz;
t=OPT.Lz;
NumNode = (OPT.nelx + 1) * (OPT.nely + 1)* (OPT.nelz + 1);
NumElement = OPT.nely * OPT.nelx* OPT.nelz;
nDof = 3 * NumNode;
% 生成节点坐标 (更简洁的方式)
X = repmat(0:ElementSizeX:OPT.Lx, (OPT.nely+1), (OPT.nelz+1));
Y = repmat((OPT.Ly:-ElementSizeY:0)', (OPT.nelz+1), (OPT.nelx+1)  );
Z = repmat((0:ElementSizeZ:OPT.Lz),(OPT.nely+1)*(OPT.nelx + 1),1);
NodeMatrix = reshape(1:NumNode, OPT.nely+1, OPT.nelx+1,OPT.nelz + 1);
ElementMatrix=reshape(1:NumElement, OPT.nely, OPT.nelx,OPT.nelz);
NodeXYZ = [X(:), Y(:),Z(:)];
% 直接计算单元连接性 (避免中间矩阵)
ElementNode=[
    reshape(NodeMatrix(2:end,1:end-1,1:end-1),[],1), ...
    reshape(NodeMatrix(2:end,2:end,1:end-1),[],1),...
    reshape(NodeMatrix(1:end-1,2:end,1:end-1),[],1),...
    reshape(NodeMatrix(1:end-1,1:end-1,1:end-1),[],1),...
    reshape(NodeMatrix(2:end,1:end-1,2:end),[],1),...
    reshape(NodeMatrix(2:end,2:end,2:end),[],1),...
    reshape(NodeMatrix(1:end-1,2:end,2:end),[],1),...
    reshape(NodeMatrix(1:end-1,1:end-1,2:end),[],1),...
    ];

% ElementNode = mat2cell(...
%     ElementNode, ...  % 提取节点ID部分（去掉第一列）
%     ones(NumElement, 1), ...    % 行分割：每行一个cell
%     8 ...                       % 列分割：每cell包含4个节点
%     );
% 计算自由度矩阵 (向量化操作)
DofMatrix = [3*(1:NumNode)'-2, 3*(1:NumNode)'-1,3*(1:NumNode)'];
% 计算单元自由度连接性 (优化后的方法)
cMat = zeros(NumElement, 24);
for i = 1:NumElement
    nodes = ElementNode(i,:);
    dofIndices = DofMatrix(nodes, :);
    cMat(i, :) = int32(reshape(dofIndices', 1, []));
end
ElementCenXYZ=zeros(NumElement,3);
for i = 1:NumElement
    nodes = ElementNode(i,:);
    Xcen=0.5*(  NodeXYZ(nodes(1),1) + NodeXYZ(nodes(2),1) );
    Ycen=0.5*(  NodeXYZ(nodes(2),2) + NodeXYZ(nodes(3),2) );
    Zcen=0.5*(  NodeXYZ(nodes(1),3) + NodeXYZ(nodes(5),3) );
    ElementCenXYZ(i,:)=[Xcen,Ycen,Zcen];
end

%% ==================================矩阵K组装================================
nu=OPT.nu;
% KE =lk_H8(nu);
[KeLowSys]=KELowSys(nu);
KE( tril( ones( 24 ) ) == 1 ) = KeLowSys';
KE = reshape( KE, 24, 24 );
KE = KE + KE' - diag( diag( KE ) );
% -----3D----------
% Idx = 1:3:24; % u dof indices within element
% IdRow=[];
% IdCol=[];
% for iIdx=1:numel(Idx)
%     IdRow=[IdRow,Idx(iIdx:end)];
%     IdCol=[IdCol,repmat( Idx(iIdx),1,numel(Idx)-iIdx+1 )];
% end
% IdRC=[IdRow;IdCol]';
% UniqueK=zeros(size(IdRC,1),1);
% for ik=1:size(IdRC,1)
%     i=IdRC(ik,1);
%     j=IdRC(ik,2);
%     m=1:1:j-1;
%     offset=sum(24-m+1);
%     pos=i-j+1;
%     UniqueK(ik)=offset+pos;
% end
% indM=UniqueK;
% t2ind=find((IdRow~=IdCol));
% indM2 = [1:3:24,...
%     76:3:96,...
%     151:3:168,...
%     226:3:240,...
%     301:3:312,...
%     376:3:384,...
%     451:3:456,...
%     526];
%----------------------------------
[GdofIndex,dzdu2Index] = deal([1,4,7,10,13,16,19,22,70,73,76,79,82,85,88,130,133,...
    136,139,142,145,181,184,187,190,193,223,226,229,232,256,259,262,...
    280,283,295],[2,3,4,5,6,7,8,10,11,12,13,14,15,17,18,19,20,21,23,24, ...
    25,26,28,29,30,32,33,35]);
dzduIndex=[1,4,7,10,13,16,19,22,76,79,82,85,88,91,94,151,154,...
    157,160,163,166,226,229,232,235,238,301,304,307,310,376,379,382,...
    451,454,526];
%------------------------------
[ sI, sII ] = deal( [ ] );
for j = 1 : 24
    sI = cat( 2, sI, j : 24 );
    sII = cat( 2, sII, repmat( j, 1, 24 - j + 1 ) );
end
[ iK , jK ] = deal( cMat( :,  sI )', cMat( :, sII )' );
Iar = sort( [ iK( : ), jK( : ) ], 2, 'descend' );
[iG,jG] = deal(iK(GdofIndex,:),jK(GdofIndex,:));
IkG = sort([iG(:), jG(:)],2,'descend');
[a1,a2]=deal(reshape(IkG(:,2),36,NumElement)', reshape(IkG(:,1),36,NumElement)');
%% ============================边界条件 载荷============================
% F_number=36000;
% OPT.F_number=1e4;
switch OPT.Geometry

    case 'MBB3'
        fixedNode=NodeMatrix(:,1,:);
        fixed = [3*fixedNode-2,3*fixedNode-1,3*fixedNode];
        % LoadNode=NodeMatrix(end,:,:);
        LoadNode=NodeMatrix(1,:,:);
        lcDof = 3*LoadNode-1;

        modF = OPT.FNumber/(numel(lcDof(:)));                                          % modulus of the force density
        F = fsparse(lcDof(:),1,-modF,[nDof,1]);                                       % define load vector
        % [F(lcDof(1)),F(lcDof(end))] = deal(F(lcDof(1))/2,F(lcDof(end))/2);         % consistent load on end nodes
        [pasS,pasV] = deal(ElementMatrix([1,2],:,:),[]);


    case 'MBB4'
        fixedNode=NodeMatrix(:,1,:);
        fixed = [3*fixedNode-2,3*fixedNode-1,3*fixedNode];
        % LoadNode=NodeMatrix(end,:,:);
        LoadNode=NodeMatrix(1,end,(OPT.nelz/2+1)+[-5:5]   );
        lcDof = 3*LoadNode-1;

        modF = OPT.FNumber/(numel(lcDof(:))-1);                                          % modulus of the force density
        F = fsparse(lcDof(:),1,-modF,[nDof,1]);                                       % define load vector
        [F(lcDof(1)),F(lcDof(end))] = deal(F(lcDof(1))/2,F(lcDof(end))/2);         % consistent load on end nodes
        [pasS,pasV] = deal(ElementMatrix([1,2],:,:),[]);

    case 'CB'
        fixedNode=NodeMatrix(:,1,:);
        fixed = [3*fixedNode-2,3*fixedNode-1,3*fixedNode];
        % LoadNode=NodeMatrix(end,:,:);
        LoadNode=NodeMatrix((OPT.nely/2+1)+[-2:2],end,:  );
        % LoadNode=NodeMatrix(:,end,(OPT.nelz/2+1)+[-2:2]   );
        lcDof = 3*LoadNode-2;

        modF = OPT.FNumber/(numel(lcDof(:)));                                          % modulus of the force density
        F = fsparse(lcDof(:),1,-modF,[nDof,1]);                                       % define load vector
        % [F(lcDof(1)),F(lcDof(end))] = deal(F(lcDof(1))/2,F(lcDof(end))/2);         % consistent load on end nodes
        % [pasS,pasV] = deal(ElementMatrix([1,2],:,:),[]);
        [pasS,pasV] = deal([],[]);
    case 'MBB5'
        fixedNode=NodeMatrix(:,1,:);
        fixed = [3*fixedNode-2,3*fixedNode-1,3*fixedNode];
        % LoadNode=NodeMatrix(end,:,:);
        LoadNode=NodeMatrix(1,:,:);
        lcDof = 3*LoadNode-1;

        modF = OPT.FNumber/(numel(lcDof(:)));                                          % modulus of the force density
        F = fsparse(lcDof(:),1,-modF,[nDof,1]);                                       % define load vector
        % [F(lcDof(1)),F(lcDof(end))] = deal(F(lcDof(1))/2,F(lcDof(end))/2);         % consistent load on end nodes
        [pasS,pasV] = deal(ElementMatrix([1,2],:,:),[]);

end
free = setdiff(1:nDof, fixed);                                             % set of free DOFs
act = setdiff((1:NumElement)',union(pasS(:),pasV(:)));                           % set of active design variables

iK = reshape(kron(cMat(1:NumElement,1:24),ones(24,1))',576*NumElement,1);
jK = reshape(kron(cMat(1:NumElement,1:24),ones(1,24))',576*NumElement,1);
%% FEM
FEM=struct();
FEM.NumElement=NumElement;
FEM.NumNode=NumNode;
FEM.ElementSizeX=ElementSizeX;
FEM.ElementSizeY=ElementSizeY;
FEM.ElementSizeZ=ElementSizeZ;
FEM.ElementSize=ElementSizeX;
FEM.t=t;
FEM.NodeXYZ=NodeXYZ;
FEM.ElementNode=ElementNode;
FEM.ElementCenXYZ=ElementCenXYZ;
FEM.cMat=cMat;
FEM.nDof=nDof;
FEM.free=free;
FEM.fixed=fixed;
FEM.act=act;
FEM.pasS=pasS;
FEM.pasV=pasV;
FEM.FNumber=OPT.FNumber;

FEM.ElementMatrix=ElementMatrix;
F=F(:);
%-----------------------
% figure(103);
% plot3(NodeXYZ(:,1), NodeXYZ(:,2), NodeXYZ(:,3), 'ko');
% hold on;
% plot3(NodeXYZ(fixedNode,1), NodeXYZ(fixedNode,2), NodeXYZ(fixedNode,3), 'ro', 'MarkerSize', 10);
% plot3(NodeXYZ(LoadNode,1), NodeXYZ(LoadNode,2), NodeXYZ(LoadNode,3), 'go', 'MarkerSize', 10);
% title('边界条件（红色=固定）（绿色=载荷）');
% saveas(gcf, 'BoundaryConditions.png');
end
function [KeLowSys]=KELowSys(nu)
KeLowSys= 1/(1+nu)/(2*nu-1)/144 *( [ -32;-6;-6;8;6;6;10;6;3;-4;-6;-3;-4;-3;-6;10;...
    3;6;8;3;3;4;-3;-3; -32;-6;-6;-4;-3;6;10;3;6;8;6;-3;-4;-6;-3;4;-3;3;8;3;...
    3;10;6;-32;-6;-3;-4;-3;-3;4;-3;-6;-4;6;6;8;6;3;10;3;3;8;3;6;10;-32;6;6;...
    -4;6;3;10;-6;-3;10;-3;-6;-4;3;6;4;3;3;8;-3;-3;-32;-6;-6;8;6;-6;10;3;3;4;...
    -3;3;-4;-6;-3;10;6;-3;8;3;-32;3;-6;-4;3;-3;4;-6;3;10;-6;6;8;-3;6;10;-3;...
    3;8;-32;-6;6;8;6;-6;8;3;-3;4;-3;3;-4;-3;6;10;3;-6;-32;6;-6;-4;3;3;8;-3;...
    3;10;-6;-3;-4;6;-3;4;3;-32;6;3;-4;-3;-3;8;-3;-6;10;-6;-6;8;-6;-3;10;-32;...
    6;-6;4;3;-3;8;-3;3;10;-3;6;-4;3;-6;-32;6;-3;10;-6;-3;8;-3;3;4;3;3;-4;6;...
    -32;3;-6;10;3;-3;8;6;-3;10;6;-6;8;-32;-6;6;8;6;-6;10;6;-3;-4;-6;3;-32;6;...
    -6;-4;3;6;10;-3;6;8;-6;-32;6;3;-4;3;3;4;3;6;-4;-32;6;-6;-4;6;-3;10;-6;3;...
    -32;6;-6;8;-6;-6;10;-3;-32;-3;6;-4;-3;3;4;-32;-6;-6;8;6;6;-32;-6;-6;-4;...
    -3;-32;-6;-3;-4;-32;6;6;-32;-6;-32]+nu*[ 48;0;0;0;-24;-24;-12;0;-12;0;...
    24;0;0;0;24;-12;-12;0;-12;0;0;-12;12;12;48;0;24;0;0;0;-12;-12;-24;0;-24;...
    0;0;24;12;-12;12;0;-12;0;-12;-12;0;48;24;0;0;12;12;-12;0;24;0;-24;-24;0;...
    0;-12;-12;0;0;-12;-12;0;-12;48;0;0;0;-24;0;-12;0;12;-12;12;0;0;0;-24;...
    -12;-12;-12;-12;0;0;48;0;24;0;-24;0;-12;-12;-12;-12;12;0;0;24;12;-12;0;...
    0;-12;0;48;0;24;0;-12;12;-12;0;-12;-12;24;-24;0;12;0;-12;0;0;-12;48;0;0;...
    0;-24;24;-12;0;0;-12;12;-12;0;0;-24;-12;-12;0;48;0;24;0;0;0;-12;0;-12;...
    -12;0;0;0;-24;12;-12;-12;48;-24;0;0;0;0;-12;12;0;-12;24;24;0;0;12;-12;...
    48;0;0;-12;-12;12;-12;0;0;-12;12;0;0;0;24;48;0;12;-12;0;0;-12;0;-12;-12;...
    -12;0;0;-24;48;-12;0;-12;0;0;-12;0;12;-12;-24;24;0;48;0;0;0;-24;24;-12;...
    0;12;0;24;0;48;0;24;0;0;0;-12;12;-24;0;24;48;-24;0;0;-12;-12;-12;0;-24;...
    0;48;0;0;0;-24;0;-12;0;-12;48;0;24;0;24;0;-12;12;48;0;-24;0;12;-12;-12;...
    48;0;0;0;-24;-24;48;0;24;0;0;48;24;0;0;48;0;0;48;0;48 ] );


end

function [KE] = lk_H8(nu)
A = [32 6 -8 6 -6 4 3 -6 -10 3 -3 -3 -4 -8;
    -48 0 0 -24 24 0 0 0 12 -12 0 12 12 12];
k = 1/72*A'*[1; nu];
% GENERATE SIX SUB-MATRICES AND THEN GET KE MATRIX
K1 = [k(1) k(2) k(2) k(3) k(5) k(5);
    k(2) k(1) k(2) k(4) k(6) k(7);
    k(2) k(2) k(1) k(4) k(7) k(6);
    k(3) k(4) k(4) k(1) k(8) k(8);
    k(5) k(6) k(7) k(8) k(1) k(2);
    k(5) k(7) k(6) k(8) k(2) k(1)];
K2 = [k(9)  k(8)  k(12) k(6)  k(4)  k(7);
    k(8)  k(9)  k(12) k(5)  k(3)  k(5);
    k(10) k(10) k(13) k(7)  k(4)  k(6);
    k(6)  k(5)  k(11) k(9)  k(2)  k(10);
    k(4)  k(3)  k(5)  k(2)  k(9)  k(12)
    k(11) k(4)  k(6)  k(12) k(10) k(13)];
K3 = [k(6)  k(7)  k(4)  k(9)  k(12) k(8);
    k(7)  k(6)  k(4)  k(10) k(13) k(10);
    k(5)  k(5)  k(3)  k(8)  k(12) k(9);
    k(9)  k(10) k(2)  k(6)  k(11) k(5);
    k(12) k(13) k(10) k(11) k(6)  k(4);
    k(2)  k(12) k(9)  k(4)  k(5)  k(3)];
K4 = [k(14) k(11) k(11) k(13) k(10) k(10);
    k(11) k(14) k(11) k(12) k(9)  k(8);
    k(11) k(11) k(14) k(12) k(8)  k(9);
    k(13) k(12) k(12) k(14) k(7)  k(7);
    k(10) k(9)  k(8)  k(7)  k(14) k(11);
    k(10) k(8)  k(9)  k(7)  k(11) k(14)];
K5 = [k(1) k(2)  k(8)  k(3) k(5)  k(4);
    k(2) k(1)  k(8)  k(4) k(6)  k(11);
    k(8) k(8)  k(1)  k(5) k(11) k(6);
    k(3) k(4)  k(5)  k(1) k(8)  k(2);
    k(5) k(6)  k(11) k(8) k(1)  k(8);
    k(4) k(11) k(6)  k(2) k(8)  k(1)];
K6 = [k(14) k(11) k(7)  k(13) k(10) k(12);
    k(11) k(14) k(7)  k(12) k(9)  k(2);
    k(7)  k(7)  k(14) k(10) k(2)  k(9);
    k(13) k(12) k(10) k(14) k(7)  k(11);
    k(10) k(9)  k(2)  k(7)  k(14) k(7);
    k(12) k(2)  k(9)  k(11) k(7)  k(14)];
KE = 1/((nu+1)*(1-2*nu))*...
    [ K1  K2  K3  K4;
    K2'  K5  K6  K3';
    K3' K6  K5' K2';
    K4  K3  K2  K1'];
end
