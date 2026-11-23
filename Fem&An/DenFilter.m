function [H] = DenFilter(rmin, ElementCenXY)
    filterRadius = rmin;
    NumElement = size(ElementCenXY, 1);
    
    % 创建 KDTreeSearcher 对象（使用欧氏距离）
    kdtree = KDTreeSearcher(ElementCenXY);
    
    % 调用 rangesearch 方法，返回半径内的邻居索引和距离
    [IDX, D] = rangesearch(kdtree, ElementCenXY, filterRadius);
    
    % 后续代码完全不变
    num_neighbors = cellfun(@length, IDX);
    total_connections = sum(num_neighbors);
    i_indices = zeros(total_connections, 1);
    j_indices = zeros(total_connections, 1);
    weights = zeros(total_connections, 1);
    pointer = [1; cumsum(num_neighbors(1:end-1)) + 1];
    
    for el = 1:NumElement
        neighbor_indices = IDX{el};
        neighbor_distances = D{el};
        start_idx = pointer(el);
        end_idx = start_idx + num_neighbors(el) - 1;
        i_indices(start_idx:end_idx) = neighbor_indices;
        j_indices(start_idx:end_idx) = el;
        weights(start_idx:end_idx) = filterRadius - neighbor_distances;
    end
    
    H = sparse(i_indices, j_indices, weights, NumElement, NumElement);
    row_sums = sum(H, 2);
    row_sums(row_sums == 0) = 1;
    H = spdiags(1./row_sums, 0, NumElement, NumElement) * H;
end