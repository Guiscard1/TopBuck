function [FEM,F,KeLowSys,KE,IkG,iK,jK ,Iar,a1,a2]=FEAnalysis2D(OPT)
FEM=struct();
%% 计算基本参数
ElementSizeX = OPT.Lx / OPT.nelx;
ElementSizeY = OPT.Ly / OPT.nely;
ElementSize=OPT.Lx/OPT.nelx;
NumNode = (OPT.nelx + 1) * (OPT.nely + 1);
NumElement = OPT.nely * OPT.nelx;
nDof = 2 * NumNode;
% 生成节点坐标 (更简洁的方式)
X = repmat(0:ElementSizeX:OPT.Lx, OPT.nely+1, 1);
Y = repmat((OPT.Ly:-ElementSizeY:0)', 1, OPT.nelx+1);
NodeMatrix = reshape(1:NumNode, OPT.nely+1, OPT.nelx+1);
ElementMatrix=reshape(1:NumElement, OPT.nely, OPT.nelx);
NodeXY = [X(:), Y(:)];
% 直接计算单元连接性 (避免中间矩阵)
ElementNode=[
    reshape(NodeMatrix(2:end,1:end-1),[],1), ...
    reshape(NodeMatrix(2:end,2:end),[],1),...
    reshape(NodeMatrix(1:end-1,2:end),[],1),...
    reshape(NodeMatrix(1:end-1,1:end-1),[],1),
    ];
% ElementNode = mat2cell(...
%     ElementNode, ...  % 提取节点ID部分（去掉第一列）
%     ones(NumElement, 1), ...    % 行分割：每行一个cell
%     4 ...                       % 列分割：每cell包含4个节点
%     );
% 计算自由度矩阵 (向量化操作)
DofMatrix = [2*(1:NumNode)'-1, 2*(1:NumNode)'];
% 计算单元自由度连接性 (优化后的方法)
cMat = zeros(NumElement, 8);
for i = 1:NumElement
    nodes = ElementNode(i,:);
    dofIndices = DofMatrix(nodes, :);
    cMat(i, :) = int32(reshape(dofIndices', 1, []));
end
ElementCenXY=zeros(NumElement,2);
for i = 1:NumElement
    nodes = ElementNode(i,:);
    Xcen=0.5*(  NodeXY(nodes(1),1) + NodeXY(nodes(2),1) );
    Ycen=0.5*(  NodeXY(nodes(2),2) + NodeXY(nodes(3),2) );
    ElementCenXY(i,:)=[Xcen,Ycen];
end
%% ==================================矩阵K组装================================
c1 = [12;3;-6;-3;-6;-3;0;3;12;3;0;-3;-6;-3;-6;12;-3;0;-3;-6;3;12;3;...
    -6;3;-6;12;3;-6;-3;12;3;0;12;-3;12];
c2 = [-4;3;-2;9;2;-3;4;-9;-4;-9;4;-3;2;9;-2;-4;-3;4;9;2;3;-4;-9;-2;...
    3;2;-4;3;-2;9;-4;-9;4;-4;-3;-4];
KeLowSys = 1/(1-OPT.nu^2)/24*(c1+OPT.nu.*c2);                                            % lower symmetric part of Ke
KE(tril(ones(8))==1) = KeLowSys';
KE = reshape(KE,8,8);
KE = KE+KE'-diag(diag(KE));                                            % recover full elemental matrix
[sI,sII] = deal([]);
for j = 1:8      % build assembly indices for the lower symmetric part of K
    sI = cat(2,sI,j:8);
    sII = cat(2,sII, repmat(j,1,8-j+1));
end
[iK,jK] = deal(cMat(:,sI)',cMat(:,sII)');
Iar = sort([iK(:),jK(:)],2,'descend');
[indM] = deal([1,3,5,7,16,18,20,27,29,34]);      % auxiliary set of indices (1)
[iG,jG] = deal(iK(indM,:),jK(indM,:));                                 % indexing of unique G coefficients
IkG = sort([iG(:), jG(:)],2,'descend');                                % indexing G entries (lower half)
[a1,a2]=deal(reshape(IkG(:,2),10,NumElement)', reshape(IkG(:,1),10,NumElement)');    % auxiliary set of indices (2)
%% ============================边界条件 载荷============================

switch OPT.Geometry
    case 'CB'
        % Halfnum=(OPT.nelx/30);
        % fixed = [2*NodeMatrix(end,:),2*NodeMatrix(end,:)-1];                                                      % restrained DOFs (cantilever)
        % % loadDof = 2*NodeMatrix(nely/2+1+[-Halfnum:Halfnum],end)-1;
        % loadDof = 2*NodeMatrix(1,OPT.nelx/2+1+[-Halfnum:Halfnum]);  % loaded DOFs
        % % modF = (1e4)/(numel(loadDof));
        % modF = (OPT.FNumber)/(numel(loadDof));% modulus of the force density
        % F = fsparse(loadDof(:),1,-modF,[nDof,1]);                                       % define load vector
        % % [F(loadDof(1)),F(loadDof(end))] = deal(F(loadDof(1))/2,F(loadDof(end))/2);
        % % consistent load on end nodes
        % if OPT.kpiaF
        %     [pasS,pasV] = deal([],[]);
        % else
        %      [pasS,pasV] = deal( ElementMatrix(1:Halfnum,OPT.nelx/2+1+[-(Halfnum-1):(Halfnum)]),[]);
        % end
        % % [pasS,pasV] = deal([],[]);
        %----------竖直--------------
        loadL=OPT.nelx/30;
        fixedNode=NodeMatrix(end,:);
        fixed = [2*NodeMatrix(end,:),2*NodeMatrix(end,:)-1];  
        
        loadNode=NodeMatrix(1,OPT.nelx/2+1+(-loadL:loadL));
        loadDof = 2*loadNode;                                  % loaded DOFs
        modF = (OPT.FNumber)/(numel(loadDof)-1);                                          % modulus of the force density
        F = fsparse(loadDof(:),1,-modF,[nDof,1]);
        [F(loadDof(1)),F(loadDof(end))] = deal(F(loadDof(1))/2,F(loadDof(end))/2); 
        [pasS,pasV] = deal(ElementMatrix(1:loadL,OPT.nelx/2+(-(loadL+1):(loadL+2))),[]);
        %---------250 横排------------------
        % Halfnum=OPT.nely/15/2;
        % fixed = 1:2*(OPT.nely+1);                                                      % restrained DOFs (cantilever)
        % lcDof = 2*NodeMatrix(OPT.nely/2+1+(-Halfnum:Halfnum),end)-1;                                  % loaded DOFs
        % modF = OPT.FNumber/OPT.Ly/(length(lcDof)-1);                                          % modulus of the force density
        % F = fsparse(lcDof,1,-modF,[nDof,1]);                                       % define load vector
        % [F(lcDof(1)),F(lcDof(end))] = deal(F(lcDof(1))/2,F(lcDof(end))/2);         % consistent load on end nodes
        % % [pasS,pasV] = deal(ElementMatrix(OPT.nely/2+[-(Halfnum+1):(Halfnum+2)],end-(Halfnum+1):end),[]);
        % [pasS,pasV] = deal([],[]);
    case 'UCB'
        % ================= 5.2节简支梁的全模型 =================
        % 原模型尺寸：Lx=2, Ly=1
        % 网格：480×240 正方形单元
        % 边界条件：两侧中点约束竖向位移，中心点约束水平位移
        % 载荷：两侧对称压缩，每侧长度b=Ly/15，总载荷F=1e-3

        % 计算加载区域长度对应的单元数
        b_elements = round(OPT.nely / 15);  % b = Ly/15 对应的单元数
        half_b = floor(b_elements / 2);     % 加载区域的一半

        % 对称中心位置（注意坐标系：第1行是顶部y=Ly，最后一行是底部y=0）
        center_y_row = round((OPT.nely + 1) / 2);  % y方向中心行索引（y=0.5）
        center_x_col = round((OPT.nelx + 1) / 2);  % x方向中心列索引（x=1）

        % ============ 边界条件设置（简支梁） ============
        % 左侧中点(0,0.5)：约束竖向位移（y方向固定）
        left_mid_node = NodeMatrix(center_y_row, 1);  % 左侧中点节点
        left_mid_dof_y = 2 * left_mid_node;           % y方向自由度

        % 右侧中点(2,0.5)：约束竖向位移（y方向固定）
        right_mid_node = NodeMatrix(center_y_row, end);  % 右侧中点节点
        right_mid_dof_y = 2 * right_mid_node;            % y方向自由度

        % 中心点(1,0.5)：约束水平位移（x方向固定）
        center_node = NodeMatrix(center_y_row, center_x_col);  % 中心点节点
        center_dof_x = 2 * center_node - 1;                    % x方向自由度

        % 合并所有约束
        fixed = unique([
            left_mid_dof_y,      % 左侧中点y方向固定
            right_mid_dof_y,     % 右侧中点y方向固定
            center_dof_x         % 中心点x方向固定
            ]);
        fixedNode=[left_mid_node(:);right_mid_node(:);center_node(:)];
        % ============ 载荷设置 ============
        % 两侧对称压缩载荷，每侧施加F/2=5e-4

        % 左侧加载区域：从中心向上和向下各扩展half_b个单元
        left_boundary_col = 1;  % 左边界列索引
        left_load_row_start = max(1, center_y_row - half_b);
        left_load_row_end = min(OPT.nely+1, center_y_row + half_b);
        left_load_rows = left_load_row_start:left_load_row_end;
        left_load_nodes = NodeMatrix(left_load_rows, left_boundary_col);

        % 右侧加载区域：同样从中心向上和向下扩展
        right_boundary_col = OPT.nelx + 1;  % 右边界列索引
        right_load_row_start = max(1, center_y_row - half_b);
        right_load_row_end = min(OPT.nely+1, center_y_row + half_b);
        right_load_rows = right_load_row_start:right_load_row_end;
        right_load_nodes = NodeMatrix(right_load_rows, right_boundary_col);

        % 合并两侧加载节点
        load_nodes = [left_load_nodes(:); right_load_nodes(:)];
        loadNode=load_nodes;
        % 计算自由度（载荷在x方向，左侧向右压缩，左侧向左压缩）
        load_dofs = 2 * load_nodes - 1;  % x方向自由度

        % 计算均布压力值：总载荷F=1e-3，均匀分布在两侧加载区域
        total_force = OPT.FNumber;  % 应为1e-3
        force_per_node = total_force / length(load_dofs);

        % 创建载荷向量
        % 左侧载荷：向右（正x方向）
        % 右侧载荷：向左（负x方向）
        % 由于总载荷F是压缩载荷，左右两侧载荷方向应该相反
        F = zeros(nDof, 1);

        % 左侧载荷：向右（正x方向）
        left_load_dofs = 2 * left_load_nodes - 1;
        F(left_load_dofs) = force_per_node;

        % 右侧载荷：向左（负x方向）
        right_load_dofs = 2 * right_load_nodes - 1;
        F(right_load_dofs) = -force_per_node;

        % 验证总载荷
        total_load_left = sum(F(left_load_dofs));
        total_load_right = sum(F(right_load_dofs));

        % ============ 非设计域设置 ============
        % 加载区域正下方深度为b/2的非设计域（论文中提到）

        % 左侧非设计域
        left_solid_depth = round(b_elements / 2);
        left_solid_cols = 1:left_solid_depth;
        left_solid_rows = left_load_rows(left_load_rows <= OPT.nely);  % 只取元素行

        [left_solid_col_grid, left_solid_row_grid] = meshgrid(left_solid_cols, left_solid_rows);
        left_solid_elements = sub2ind([OPT.nely, OPT.nelx], left_solid_row_grid(:), left_solid_col_grid(:));

        % 右侧非设计域
        right_solid_depth = round(b_elements / 2);
        right_solid_cols = (OPT.nelx - right_solid_depth + 1):OPT.nelx;
        right_solid_rows = right_load_rows(right_load_rows <= OPT.nely);  % 只取元素行

        [right_solid_col_grid, right_solid_row_grid] = meshgrid(right_solid_cols, right_solid_rows);
        right_solid_elements = sub2ind([OPT.nely, OPT.nelx], right_solid_row_grid(:), right_solid_col_grid(:));

        % 合并非设计域
        pasS = unique([left_solid_elements(:); right_solid_elements(:)]);
        pasV = [];

        % ============ 验证和调试信息 ============
        % 检查约束状态
        is_left_mid_y_fixed = ismember(left_mid_dof_y, fixed);
        is_right_mid_y_fixed = ismember(right_mid_dof_y, fixed);
        is_center_x_fixed = ismember(center_dof_x, fixed);

        fprintf('UCompressedBar (全模型)边界条件设置:\n');
        fprintf('  模型尺寸: Lx=%.1f, Ly=%.1f\n', OPT.Lx, OPT.Ly);
        fprintf('  网格: %d×%d 单元\n', OPT.nelx, OPT.nely);
        fprintf('  简支约束:\n');
        fprintf('    左侧中点节点%d (0,0.5): y方向固定 = %s\n', ...
            left_mid_node, string(is_left_mid_y_fixed));
        fprintf('    右侧中点节点%d (2,0.5): y方向固定 = %s\n', ...
            right_mid_node, string(is_right_mid_y_fixed));
        fprintf('    中心节点%d (1,0.5): x方向固定 = %s\n', ...
            center_node, string(is_center_x_fixed));

        fprintf('\n载荷设置:\n');
        fprintf('  左侧加载节点数: %d\n', length(left_load_nodes));
        fprintf('  右侧加载节点数: %d\n', length(right_load_nodes));
        fprintf('  总加载节点数: %d\n', length(load_nodes));
        fprintf('  每个节点载荷: %.2e\n', force_per_node);
        fprintf('  左侧总载荷: %.2e (向右)\n', total_load_left);
        fprintf('  右侧总载荷: %.2e (向左)\n', total_load_right);
        fprintf('  净载荷: %.2e (应为0，自平衡)\n', total_load_left + total_load_right);

        % 计算加载区域物理长度
        load_length = (length(left_load_rows) - 1) * (OPT.Ly / OPT.nely);
        fprintf('  加载区域物理长度: %.4f (理论b=Ly/15=%.4f)\n', load_length, OPT.Ly/15);

        fprintf('\n非设计域设置:\n');
        fprintf('  左侧非设计域: %d个单元\n', length(left_solid_elements));
        fprintf('  右侧非设计域: %d个单元\n', length(right_solid_elements));
        fprintf('  总非设计域: %d个单元 (%.2f%%)\n', ...
            length(pasS), length(pasS)/OPT.nelx/OPT.nely*100);

        % ============ 体积分数设置 ============
        % 论文5.2节体积分数为25%
        if ~isfield(OPT, 'volfrac') || isempty(OPT.volfrac)
            OPT.volfrac = 0.25;
            fprintf('\n体积分数设置: %.1f%%\n', OPT.volfrac*100);
        end

        % ============ 保存关键信息到FEM结构 ============
        FEM.key_nodes = struct(...
            'left_mid_node', left_mid_node, ...
            'right_mid_node', right_mid_node, ...
            'center_node', center_node, ...
            'left_load_nodes', left_load_nodes, ...
            'right_load_nodes', right_load_nodes, ...
            'center_y_row', center_y_row, ...
            'center_x_col', center_x_col ...
            );

        FEM.load_info = struct(...
            'total_force', total_force, ...
            'force_per_node', force_per_node, ...
            'b_elements', b_elements, ...
            'half_b', half_b, ...
            'load_length', load_length ...
            );

        % ============ 对称性标记 ============
        % 全模型关于x=1和y=0.5对称
        OPT.symmetry_x = true;  % 关于x=1对称（竖直对称轴）
        OPT.symmetry_y = true;  % 关于y=0.5对称（水平对称轴）

        fprintf('\n对称性: 关于x=%.1f和y=%.1f对称\n', OPT.Lx/2, OPT.Ly/2);
   
    case 'UCB12'
        % ================= 5.2节简支梁的右半部分模型 =================
        % 只取右半边：x∈[1,2], y∈[0,1]  (原模型右半部分)
        % 模型尺寸：Lx=1, Ly=1

        % 计算加载区域长度对应的单元数
        b_elements = round(OPT.nely / 15);  % b = Ly/15 对应的单元数
        half_b = floor(b_elements / 2);     % 加载区域的一半

        % ============ 边界条件设置 ============
        % 对称轴：左边界(x=1) → x方向固定（对称约束）
        left_boundary_nodes = NodeMatrix(:, 1);      % 左边界节点
        left_sym_dofs_x = 2 * left_boundary_nodes - 1;  % x方向自由度

        % 简支条件：右侧中点(2,0.5) → y方向固定
        % 找到y方向中点行（注意：第1行是顶部y=Ly，最后一行是底部y=0）
        center_y_row = round((OPT.nely + 1) / 2);  % 中心行索引
        right_mid_node = NodeMatrix(center_y_row, end);  % 右侧中点节点
        simple_support_dofs_y = 2 * right_mid_node;      % y方向自由度

        % 合并所有约束
        fixed = unique([
            left_sym_dofs_x(:);      % 左边界x方向对称约束
            simple_support_dofs_y    % 右侧中点y方向固定
            ]);
        fixedNode=[left_boundary_nodes(:);right_mid_node(:)];
        % ============ 载荷设置 ============
        % 载荷施加在右侧边界，从y=0.5-b/2到y=0.5+b/2
        % 注意：NodeMatrix第1行对应y=Ly=1，最后一行对应y=0
        % 中心行center_y_row对应y=0.5

        % 加载行范围：从中心-half_b到中心+half_b
        load_row_start = max(1, center_y_row - half_b);
        load_row_end = min(OPT.nely+1, center_y_row + half_b);
        load_rows = load_row_start:load_row_end;

        % 获取加载节点（右侧边界，最后一列）
        right_boundary_col = OPT.nelx + 1;  % 右边界列索引
        load_nodes = NodeMatrix(load_rows, right_boundary_col);

        % 计算自由度（载荷在x方向，压缩，向左为负）
        load_dofs = 2 * load_nodes - 1;  % x方向自由度
        loadNode=[load_nodes(:)];
        % 计算均布压力值：右半部分承担原载荷的一半
        % 原模型总载荷F=1e-3，右半部分承担F/2=5e-4
        total_force = OPT.FNumber / 2;
        force_per_node = total_force / length(load_dofs);

        % 创建载荷向量（x方向压力，向左为负）
        F = fsparse(load_dofs(:), 1, -force_per_node, [nDof, 1]);

        % ============ 非设计域设置 ============
        % 1. 加载区域正下方深度为b/2的非设计域
        solid_depth = round(b_elements / 2);

        % 右侧非设计域（加载区域正下方）
        right_solid_cols = (OPT.nelx - solid_depth + 1):OPT.nelx;
        right_solid_rows = load_rows(load_rows <= OPT.nely);  % 只取元素行，去掉最后一行的节点

        [right_solid_col_grid, right_solid_row_grid] = meshgrid(right_solid_cols, right_solid_rows);
        right_solid_elements = sub2ind([OPT.nely, OPT.nelx], right_solid_row_grid(:), right_solid_col_grid(:));

        % 2. 左侧对称边界附近非设计域（可选）
        left_solid_depth = round(b_elements / 4);  % 较小区域
        left_solid_cols = 1:left_solid_depth;
        left_solid_rows = center_y_row + (-half_b:half_b);
        left_solid_rows = left_solid_rows(left_solid_rows >= 1 & left_solid_rows <= OPT.nely);

        [left_solid_col_grid, left_solid_row_grid] = meshgrid(left_solid_cols, left_solid_rows);
        left_solid_elements = sub2ind([OPT.nely, OPT.nelx], left_solid_row_grid(:), left_solid_col_grid(:));

        % 3. 右侧中点附近非设计域（简支点下方）
        support_depth = round(b_elements / 4);
        support_cols = (OPT.nelx - support_depth + 1):OPT.nelx;
        support_rows = center_y_row + (-support_depth:support_depth);
        support_rows = support_rows(support_rows >= 1 & support_rows <= OPT.nely);

        [support_col_grid, support_row_grid] = meshgrid(support_cols, support_rows);
        support_elements = sub2ind([OPT.nely, OPT.nelx], support_row_grid(:), support_col_grid(:));

        % 合并非设计域
        % pasS = unique([right_solid_elements(:); left_solid_elements(:); support_elements(:)]);
        pasS = unique([right_solid_elements(:); ]);
        pasV = [];

        % ============ 验证和调试信息 ============
        % 获取关键节点
        left_mid_node = NodeMatrix(center_y_row, 1);        % 左侧中点
        left_mid_dof_x = 2 * left_mid_node - 1;             % 左侧中点x方向自由度
        right_mid_dof_y = 2 * right_mid_node;               % 右侧中点y方向自由度

        % 检查约束状态
        is_left_mid_x_fixed = ismember(left_mid_dof_x, fixed);
        is_right_mid_y_fixed = ismember(right_mid_dof_y, fixed);

        fprintf('UCompressedBar12 (右半部分模型)边界条件设置:\n');
        fprintf('  模型范围: x∈[%.1f,%.1f], y∈[0,%.1f]\n', OPT.Lx/2, OPT.Lx, OPT.Ly);
        fprintf('  网格: %d×%d 单元\n', OPT.nelx, OPT.nely);
        fprintf('  对称约束: 左边界(u_x=0, %d个节点)\n', length(left_boundary_nodes));
        fprintf('  简支约束: 右侧中点节点%d(u_y=0)\n', right_mid_node);
        fprintf('  载荷: 右侧边界从节点%d到%d, %d个节点\n', ...
            load_nodes(1), load_nodes(end), length(load_nodes));
        fprintf('  载荷方向: x方向压缩, 总力=%.2e\n', total_force);
        fprintf('  非设计域: %d个单元\n', length(pasS));

        fprintf('\n关键点约束验证:\n');
        fprintf('  左侧中点节点%d (原模型中心点): x方向固定 = %s\n', ...
            left_mid_node, string(is_left_mid_x_fixed));
        fprintf('  右侧中点节点%d (原模型右侧中点): y方向固定 = %s\n', ...
            right_mid_node, string(is_right_mid_y_fixed));

        % 输出载荷详细信息
        fprintf('\n载荷详细信息:\n');
        fprintf('  加载节点: %s\n', mat2str(sort(load_nodes(:))'));
        fprintf('  加载自由度(x方向): %s\n', mat2str(sort(load_dofs(:))'));
        fprintf('  每个节点载荷: %.2e (x方向，向左)\n', force_per_node);
        fprintf('  总载荷: %.2e (应为5e-4)\n', total_force);

        % 计算加载区域物理长度
        load_length = (length(load_rows) - 1) * (OPT.Ly / OPT.nely);  % 节点间距
        fprintf('  加载区域物理长度: %.4f (理论b=Ly/15=%.4f)\n', load_length, OPT.Ly/15);

        % 检查载荷方向
        if total_force > 0
            fprintf('  警告: 载荷总和为正，应为负值（压缩方向）！\n');
        end

        % ============ 保存关键信息到FEM结构 ============
        FEM.key_nodes = struct(...
            'left_mid_node', left_mid_node, ...
            'right_mid_node', right_mid_node, ...
            'load_nodes', load_nodes, ...
            'center_y_row', center_y_row ...
            );

        FEM.symmetry_info = '关于左边界(x=0)对称，需将结果镜像到左侧得到全模型';
    case 'L'
        fixed=[ 2*NodeMatrix(1,1:0.4*nelx+1),2*NodeMatrix(1,1:0.4*nelx+1)-1 ];
        %---------江---------
        % loadDof = 2*NodeMatrix(0.6*nely+1,end-9:end);                                 % loaded DOFs
        % modF = 4/(numel(loadDof)-1);
        % F = fsparse(loadDof(:),1,-modF,[nDof,1]);
        % [F(loadDof(1)),F(loadDof(end))] = deal(F(loadDof(1))/2,F(loadDof(end))/2);
        %--------BESO-----
        loadDof = 2*NodeMatrix(0.6*nely+1:(0.6*nely+1)+Lx/20*nely,end);
        modF = 1e4/(numel(loadDof)-1);
        F = fsparse(loadDof(:),1,-modF,[nDof,1]);
        [F(loadDof(1)),F(loadDof(end))] = deal(F(loadDof(1))/2,F(loadDof(end))/2);

        [pasS,pasV] = deal([],ElementMatrix(1:0.6*nely,end-nelx*0.6+1:end));
    case 'sdiii'
        solidFL = nelx / 10; % 9
        solidLP = floor(solidFL / 2); % 4
        solidBL1 = (nely - 2 * nelx) / 2 + 1; % 16
        solidBL2 = (nely - 2 * nelx) / 2; % 15
        FixedForm=OPT.FixedForm;
        if FixedForm==1
            % 点固定
            fixed = [cMat(solidBL1, end-1:end), cMat(nely - solidBL2, 1:2)]; % restrained DOFs (cantilever)
            if mod(nelx/10,2)==0
                pasS = [ElementMatrix(nely / 2 + [-solidLP:sliodLP-1 ], end - (solidFL - 1):end), ...
                    ElementMatrix(solidBL1:solidBL1 + (solidFL - 1), 1:solidFL), ...
                    ElementMatrix(nely - solidBL2 - (solidFL - 1):nely - solidBL2, 1:solidFL)];
            else
                pasS = [ElementMatrix(nely / 2 + [-solidLP:solidLP ], end - (solidFL - 1):end), ...
                    ElementMatrix(solidBL1:solidBL1 + (solidFL - 1), 1:solidFL), ...
                    ElementMatrix(nely - solidBL2 - (solidFL - 1):nely - solidBL2, 1:solidFL)];
            end
        elseif FixedForm==2
            % 面固定
            fixed1 = sort(unique(cMat(solidBL1:solidBL1 + (solidFL - 1), [1, 2, 7, 8])));
            fixed2 = sort(unique(cMat(nely - solidBL2 - (solidFL - 1):nely - solidBL2, [1, 2, 7, 8])));
            fixed = [fixed1, fixed2]; % restrained DOFs (cantilever)
            pasS=[];
        end
        %-----------------load-------------------
        if mod(nelx/10,2)==0
            loadE = ElementMatrix(nely / 2 + [-solidLP:solidLP-1 ], end);
        else
            loadE = ElementMatrix(nely / 2 + [-solidLP:solidLP ], end);
        end
        loaddof = cMat(loadE(:), [4 6]);
        loaddof = sort(unique(loaddof));
        size(loaddof);
        % modF = 2e-2 / (numel(loaddof) - 1); % modulus of the force density
        % modF = (1e4/1e5) / (numel(loaddof) - 1); % modulus of the force density
        modF = (1e4) / (numel(loaddof) - 1); % modulus of the force density
        % modF = (1e4 ) / (numel(loaddof) - 1); %320000 10000
        % modF = (3.2e5/F0 ) / (numel(loaddof) - 1);
        F = fsparse(loaddof, 1, -modF, [nDof, 1]); % define load vector
        [F(loaddof(1)), F(loaddof(end))] = deal(F(loaddof(1)) / 2, F(loaddof(end)) / 2);
        sF = full(sum(F));
        fprintf("F总大小:%.2e\n", sF); clear sF
        pasV = [];
    case 'Arch'
        gelementLx=(1/20)*OPT.nelx;
        gelementLy=(1/20)*OPT.nely;
        fixedNode=[NodeMatrix(end,1:gelementLx+1),NodeMatrix(end,end-gelementLx:end)];
        fixed = [2*fixedNode,...
            2*fixedNode-1  ]; % restrained DOFs (cantilever)

        loadDof = 2*NodeMatrix(1,:) ;                                  % loaded DOFs
        modF = (OPT.FNumber)/(numel(loadDof));                                          % modulus of the force density
        F = fsparse(loadDof(:),1,-modF,[nDof,1]);

        if OPT.kpiaF
            pasS=[ ElementMatrix(1:gelementLy,:) ];
        else
            pasS = [];
        end
        pasV = [];
    case 'Arch2'
        gelementLx=(1/20)*OPT.nelx;
        gelementLy=(1/20)*OPT.nely;
        fixedNode=[NodeMatrix(end,1),NodeMatrix(end,end)];
        fixed = [2*fixedNode,...
            2*fixedNode-1  ]; % restrained DOFs (cantilever)

        loadDof = 2*NodeMatrix(1,:) ;                                  % loaded DOFs
        modF = (OPT.FNumber)/(numel(loadDof));                                          % modulus of the force density
        F = fsparse(loadDof(:),1,-modF,[nDof,1]);


        pasS=[ ElementMatrix(1:gelementLy,:) ];

        pasV = [];
    case 'CompressedBar2'
        % Halfnum=(OPT.nelx/30);
        % fixed = [2*NodeMatrix(end,:),2*NodeMatrix(end,:)-1];                                                      % restrained DOFs (cantilever)
        % % loadDof = 2*NodeMatrix(nely/2+1+[-Halfnum:Halfnum],end)-1;
        % loadDof = 2*NodeMatrix(1,OPT.nelx/2+1+[-Halfnum:Halfnum]);  % loaded DOFs
        % % modF = (1e4)/(numel(loadDof));
        % modF = (OPT.FNumber)/(numel(loadDof));% modulus of the force density
        % F = fsparse(loadDof(:),1,-modF,[nDof,1]);                                       % define load vector
        % % [F(loadDof(1)),F(loadDof(end))] = deal(F(loadDof(1))/2,F(loadDof(end))/2);
        % % consistent load on end nodes
        % if OPT.kpiaF
        %     [pasS,pasV] = deal([],[]);
        % else
        %      [pasS,pasV] = deal( ElementMatrix(1:Halfnum,OPT.nelx/2+1+[-(Halfnum-1):(Halfnum)]),[]);
        % end
        % % [pasS,pasV] = deal([],[]);
        %----------竖直--------------
        loadL=OPT.nelx/30;
        [pasS,pasV] = deal([],[]);

        fixedEl1=ElementMatrix(end,OPT.nelx/2+(-(loadL+1):(loadL+2)));
        fixedElNode1=ElementNode(fixedEl1,:);
        fixedElNode1=unique(fixedElNode1(:,[1 2]));

        fixedEl2=ElementMatrix(1,OPT.nelx/2+(-(loadL+1):(loadL+2)));
        fixedElNode2=ElementNode(fixedEl2,:);
        fixedElNode2=unique(fixedElNode2(:,[3 4]));
        fixed = [2*fixedElNode1(:),2*fixedElNode1(:)-1,2*fixedElNode2(:)-1];

        loadEl=ElementMatrix(1,OPT.nelx/2+(-(loadL+1):(loadL+2)));
        loadElNode=ElementNode(loadEl,:);
        loadElNode=unique(loadElNode(:,[3 4]));
        loadDof = [2*loadElNode(:)];

        modF = (OPT.FNumber)/(numel(loadDof));                                          % modulus of the force density
        F = fsparse(loadDof(:),1,-modF,[nDof,1]);
    case 'TwoBar'
        % PassElementNum = OPT.nelx / 10; % 9
        % solidLP = floor(PassElementNum / 2); % 4
        % PassElementUpp = (nely - 2 * nelx) / 2 + 1; % 16
        % PassElementLow =nely- (nely - 2 * nelx) / 2 ; % 16
        % PassElementNumLeft2 = (nely - 2 * nelx) / 2; % 15
        % FixedForm=1;

        % fixedNode= [NodeMatrix(16,1),NodeMatrix(OPT.nely+1-15,1)];
        % % fixedNode= [NodeMatrix(16:16+9,1),NodeMatrix(OPT.nely+1-15-9:OPT.nely+1-15,1)];
        % fixed=[2*fixedNode-1;2*fixedNode];
        % pasSElement1=ElementMatrix(16:1:16+8,1:9);
        % pasSElement2=ElementMatrix(OPT.nely-15:-1:OPT.nely-15-8,1:9);
        % pasSElement3=ElementMatrix(OPT.nely/2 + (-4:4),end-8:end);
        % pasS=[pasSElement1(:),pasSElement2(:),pasSElement3(:)];
        % loadElement=pasSElement3(:,end);
        % loadNode=ElementNode( loadElement(:,end),:);
        % loadNode=unique(loadNode(:,[2 3]));
        % loadDof=2*loadNode;
        % modF = OPT.FNumber / numel(loadDof);
        % F = fsparse(loadDof(:), 1, -modF, [nDof, 1]); % define load vector
        % pasV = [];

        pasSElement1=ElementMatrix(16:1:16+8,1:9);
        pasSElement2=ElementMatrix(OPT.nely-15-8:OPT.nely-15,1:9);
        pasSElement3=ElementMatrix(OPT.nely/2 + (-4:4),end-8:end);
        pasS=[pasSElement1(:),pasSElement2(:),pasSElement3(:)];
        % pasS=[];

        fixed1Element=pasSElement1(1,1);
        fixed1Node=ElementNode(fixed1Element,:);
        fixed1Node=unique(fixed1Node(:,[4]));

        fixed2Element=pasSElement2(end,1);
        fixed2Node=ElementNode(fixed2Element,:);
        fixed2Node=unique(fixed2Node(:,[1]));

        fixedNode=[fixed1Node(:);fixed2Node(:)];
        fixed=[2*fixedNode-1;2*fixedNode];

        loadElement=pasSElement3(:,end);
        loadNode=ElementNode(loadElement,:);
        loadNode=unique(loadNode(:,[2 3]));
        loadDof=2*loadNode;
        modF = OPT.FNumber/ numel(loadDof);
        F = fsparse(loadDof(:), 1, -modF, [nDof, 1]); % define load vector
        pasV = [];
    case 'TwoBarSolid'
        % PassElementNum = OPT.nelx / 10; % 9
        % solidLP = floor(PassElementNum / 2); % 4
        % PassElementUpp = (nely - 2 * nelx) / 2 + 1; % 16
        % PassElementLow =nely- (nely - 2 * nelx) / 2 ; % 16
        % PassElementNumLeft2 = (nely - 2 * nelx) / 2; % 15


        pasSElement1=ElementMatrix(16:1:16+8,1:9);
        pasSElement2=ElementMatrix(OPT.nely-15-8:OPT.nely-15,1:9);
        pasSElement3=ElementMatrix(OPT.nely/2 + (-4:4),end-8:end);
        pasS=[pasSElement1(:),pasSElement2(:),pasSElement3(:)];
        % pasS=[];

        fixed1Element=pasSElement1(1,1);
        fixed1Node=ElementNode(fixed1Element,:);
        fixed1Node=unique(fixed1Node(:));

        fixed2Element=pasSElement2(end,1);
        fixed2Node=ElementNode(fixed2Element,:);
        fixed2Node=unique(fixed2Node(:));

         fixed3Element=pasSElement3(:,1:end-1);
        fixed3Node=unique(ElementNode(fixed3Element,:));
        
        fixedNode=[fixed1Node(:);fixed2Node(:);fixed3Node(:)];
        fixed=[2*fixedNode-1;2*fixedNode];


        % fixedNode=unique(ElementNode(pasSElement3,:));
        % fixed=[2*fixedNode-1;2*fixedNode];

        loadElement=pasSElement3(:,end);
        loadNode=ElementNode(loadElement,:);
        loadNode=unique(loadNode(:,[2 3]));
        loadDof=2*loadNode;
        modF = OPT.FNumber/ numel(loadDof);
        F = fsparse(loadDof(:), 1, -modF, [nDof, 1]); % define load vector
        pasV = [];
    case 'TwoBar2'
        % pasSElement1=ElementMatrix(16:1:16+8,1:9);
        % pasSElement2=ElementMatrix(OPT.nely-15-8:OPT.nely-15,1:9);
        % pasSElement3=ElementMatrix(OPT.nely/2 + (-4:4),end-8:end);
        % % pasS=[pasSElement1(:),pasSElement2(:),pasSElement3(:)];
        % pasS=[];
        %
        % fixed1Element=pasSElement1(:,1);
        % fixed1Node=ElementNode(fixed1Element,:);
        % fixed1Node=unique(fixed1Node(:,[1 4]));
        %
        % fixed2Element=pasSElement2(:,1);
        % fixed2Node=ElementNode(fixed2Element,:);
        % fixed2Node=unique(fixed2Node(:,[1 4]));
        %
        % fixedNode=[fixed1Node(:);fixed2Node(:)];
        % fixed=[2*fixedNode-1;2*fixedNode];
        %
        % loadElement=pasSElement3(:,end);
        % loadNode=ElementNode(loadElement,:);
        % loadNode=unique(loadNode(:,[2 3]));
        % loadDof=2*loadNode;
        % modF = OPT.FNumber / (numel(loadDof) - 1); % modulus of the force density
        % F = fsparse(loadDof, 1, -modF, [nDof, 1]); % define load vector
        % [F(loadDof(1)), F(loadDof(end))] = deal(F(loadDof(1)) / 2, F(loadDof(end)) / 2);
        % pasV = [];
        %------------------------------
        solidFL = OPT.nelx / 10; % 9
        solidLP = floor(solidFL / 2); % 4
        solidBL1 = (OPT.nely - 2 * OPT.nelx) / 2 + 1; % 16
        solidBL2 = (OPT.nely - 2 * OPT.nelx) / 2; % 15
        % 面固定
        fixed1 = sort(unique(cMat(solidBL1:solidBL1 + (solidFL - 1), [1, 2, 7, 8])));
        fixed2 = sort(unique(cMat(OPT.nely - solidBL2 - (solidFL - 1):OPT.nely - solidBL2, [1, 2, 7, 8])));
        fixed = [fixed1, fixed2]; % restrained DOFs (cantilever)
        pasS=[];

        fixedEl1=ElementMatrix( solidBL1:solidBL1 + (solidFL - 1),1  );
        fixed1Node=ElementNode(fixedEl1,:);
        fixed1Node=unique(fixed1Node(:,[1 4]));

        fixedEl2=ElementMatrix( OPT.nely - solidBL2 - (solidFL - 1):OPT.nely - solidBL2,1  );
        fixed2Node=ElementNode(fixedEl2,:);
        fixed2Node=unique(fixed2Node(:,[1 4]));

        fixedNode=[fixed1Node(:);fixed2Node(:)];
        % fixed=[2*fixedNode-1;2*fixedNode];

        loadE = ElementMatrix(OPT.nely / 2 + [-solidLP:solidLP ], end);
        loadNode=ElementNode(loadE,:);
        loadNode=unique(loadNode(:,[2 3]));
        loaddof = cMat(loadE(:), [4 6]);
        loaddof = sort(unique(loaddof));
        modF = OPT.FNumber / (numel(loaddof) - 1); % modulus of the force density
        F = fsparse(loaddof, 1, -modF, [nDof, 1]); % define load vector
        [F(loaddof(1)), F(loaddof(end))] = deal(F(loaddof(1)) / 2, F(loaddof(end)) / 2);
        sF = full(sum(F));
        fprintf("F总大小:%.2e\n", sF); clear sF
        pasV = [];
    case 'TwoBar3'
          % fixedNode= [NodeMatrix(16,1),NodeMatrix(OPT.nely+1-15,1)];
        fixedNode= [NodeMatrix(16:16+9,1),NodeMatrix(OPT.nely+1-15-9:OPT.nely+1-15,1)];
        fixed=[2*fixedNode-1;2*fixedNode];

        pasSElement1=ElementMatrix(16:1:16+8,1:9);
        pasSElement2=ElementMatrix(OPT.nely-15:-1:OPT.nely-15-8,1:9);
        pasSElement3=ElementMatrix(OPT.nely/2 + (-4:4),end-8:end);
        pasS=[pasSElement1(:),pasSElement2(:),pasSElement3(:)];
        pasS=[];

        loadElement=pasSElement3(:,end);
        loadNode=ElementNode(loadElement(:,end),:);
        loadNode=unique(loadNode(:,[2 3]));
        loadDof=2*loadNode;
        modF = OPT.FNumber/ numel(loadDof);
        F = fsparse(loadDof(:), 1, -modF, [nDof, 1]); % define load vector
        pasV = [];
    case 'TwoBarLarge'
        id1=OPT.nelx/8; %12 9
        id2=(OPT.nely-2*OPT.nelx)/2; %32 15
        id12=id1/2;
        % fixedNode= [NodeMatrix(16,1),NodeMatrix(OPT.nely+1-15,1)];
        fixedNode= [NodeMatrix(id2+1:id2+1+id1,1),NodeMatrix(OPT.nely+1-id2-id1:OPT.nely+1-id2,1)];
        fixed=[2*fixedNode-1;2*fixedNode];

        pasSElement1=ElementMatrix(id2+1:1:id2+1+(id1-1),1:id1);
        pasSElement2=ElementMatrix(OPT.nely-id2:-1:OPT.nely-id2-(id1-1),1:id1);
        pasSElement3=ElementMatrix(OPT.nely/2 + (-id12:id12),end-(id1-1):end);
        pasS=[pasSElement1(:);pasSElement2(:);pasSElement3(:)];
        pasS=[];

        loadElement=pasSElement3(:,end);
        loadNode=ElementNode(loadElement(:,end),:);
        loadNode=unique(loadNode(:,[2 3]));
        loadDof=2*loadNode;
        modF = OPT.FNumber/ numel(loadDof);
        F = fsparse(loadDof(:), 1, -modF, [nDof, 1]); % define load vector
        pasV = [];
    case 'Frame'
        SoildT=1./10;
        fixedNode= [NodeMatrix(end,:)];
        fixed=[2*fixedNode-1;2*fixedNode];

        pasSElement1=ElementMatrix(:,1:(SoildT)*OPT.nelx);
        pasSElement2=ElementMatrix(1:(SoildT)*OPT.nelx,:);
        pasSElement3=ElementMatrix(:,end-((SoildT)*OPT.nelx-1):end    );
        pasS=[pasSElement1(:);pasSElement2(:);pasSElement3(:)];
        pasS=[];

        loadNode=NodeMatrix(1,(1+OPT.nelx+1)./2);
        loadDof=2*loadNode;
        modF = OPT.FNumber/ numel(loadDof);
        F = fsparse(loadDof(:), 1, -modF, [nDof, 1]); % define load vector
        pasV = setdiff(1:NumElement,pasS);
        pasV=[];

    case 'ForceInverter'
        fixedNode1 = NodeMatrix(1,:);      % 左下角
        fixedNode2 = NodeMatrix(end-1:end,1);    % 右下角
        fixed = [2*fixedNode1,  2*fixedNode2'-1, 2*fixedNode2'];

        din = 2*NodeMatrix(1,1)-1;
        dout =2*NodeMatrix(1,end)-1;


        F = sparse(nDof, 2);
        F(din, 1) = 1;
        F(dout, 2) = -1;
        FEM.din=din;FEM.dout=dout;
        % alldofs = 1:nDof;
        % freedofs = setdiff(alldofs, fixed);

        pasV=[];pasS=[];
    case 'TwoBarCA'
        % fixedNode= [NodeMatrix(16,1),NodeMatrix(OPT.nely+1-15,1)];
        fixedNode= [NodeMatrix(16:16+9,1),NodeMatrix(OPT.nely+1-15-9:OPT.nely+1-15,1)];
        fixed=[2*fixedNode-1;2*fixedNode];

        pasSElement1=ElementMatrix(16:1:16+8,1:9);
        pasSElement2=ElementMatrix(OPT.nely-15:-1:OPT.nely-15-8,1:9);
        pasSElement3=ElementMatrix(OPT.nely/2 + (-4:4),end-8:end);
        pasS=[pasSElement1(:),pasSElement2(:),pasSElement3(:)];
        pasS=[];

        loadElement=pasSElement3(:,end);
        loadNode=ElementNode(loadElement(:,end),:);
        loadNode=unique(loadNode(:,[2 3]));
        loadDof=2*loadNode;
        modF = OPT.FNumber/ numel(loadDof);
        F = fsparse(loadDof(:), 1, -modF, [nDof, 1]); % define load vector
        pasV = [];
    case 'MBB_LV'
        Halfnum=OPT.nely/10/2;
        fixedNode=NodeMatrix(:,1);
        fixed = [2*fixedNode(:)-1;2*fixedNode(:)]; 
        loadNode=NodeMatrix(OPT.nely/2+1+(-Halfnum:Halfnum),end);% restrained DOFs (cantilever)
        lcDof = 2*loadNode;                                  % loaded DOFs
        modF = OPT.FNumber/(numel(lcDof));                                          % modulus of the force density
        F = fsparse(lcDof,1,-modF,[nDof,1]);                                       % define load vector
        % [F(lcDof(1)),F(lcDof(end))] = deal(F(lcDof(1))/2,F(lcDof(end))/2);         % consistent load on end nodes
        % [pasS,pasV] = deal(ElementMatrix(OPT.nely/2+[-(Halfnum+1):(Halfnum+2)],end-(Halfnum+1):end),[]);
        [pasS,pasV] = deal([],[]);
end
free = setdiff(1:nDof, fixed);                                             % set of free DOFs
act = setdiff((1:NumElement)',union(pasS(:),pasV(:)));                           % set of active design variables
% plotFEMBoundaryConditions(ElementMatrix, ElementNode, pasS, pasV, fixedNode, loadNode);
% plotFEsets(ElementMatrix, ElementNode, pasS, pasV, fixedNode, loadNode,'ShowGrid', true, 'ShowAllNodes', true);

% plotFEsets2(ElementMatrix, ElementNode, pasS, pasV, fixedNode, loadNode,Path,'ShowGrid', true, 'ShowAllNodes', true);
%% FEM

FEM.NumElement=NumElement;
FEM.NumNode=NumNode;
FEM.ElementSizeX=ElementSizeX;
FEM.ElementSizeY=ElementSizeY;
FEM.ElementSize=ElementSizeX;
FEM.ElementMatrix=ElementMatrix;
FEM.NodeMatrix=NodeMatrix;
FEM.NodeXY=NodeXY;
FEM.ElementNode=ElementNode;
FEM.ElementCenXY=ElementCenXY;
FEM.cMat=cMat;
FEM.nDof=nDof;
%--------
FEM.free=free;
FEM.fixed=fixed;
FEM.act=act;
FEM.pasS=pasS;
FEM.pasV=pasV;
FEM.F_number=OPT.FNumber;
FEM.fixedNode=fixedNode;
FEM.loadNode=loadNode;
F=F(:);
end
