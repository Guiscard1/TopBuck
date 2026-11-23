function [dg0,dg1,xPhys] = applySymmetry(OPT, xPhys, dg0, dg1)
%APPLYSYMMETRY Mirror-design projection for gradients and visualization.
    switch OPT.Geometry
        case 'MBB4'
            dims = [OPT.nely,OPT.nelx,OPT.nelz];
            mirror = @(a) a(:,:,end:-1:1);
        case 'CB'
            dims = [OPT.nely,OPT.nelx];
            mirror = @fliplr;
        otherwise
            return
    end
    xPhys = symmetrize(xPhys,dims,mirror);
    dg0 = symmetrize(dg0,dims,mirror);
    for j=1:size(dg1,2)
        dg1(:,j) = symmetrize(dg1(:,j),dims,mirror);
    end
end

function out = symmetrize(x,dims,mirror)
    grid = reshape(x,dims);
    out = reshape(0.5*(grid+mirror(grid)),[],1);
end
