function [g0,dg0,g1,dg1] = assembleOptimizationProblem(opt, data)
%ASSEMBLEOPTIMIZATIONPROBLEM Arrange objective, constraints and gradients.
% Gradient columns correspond exactly to rows of g1.
    n = numel(data.dgc);
    switch char(opt.opt)
        case 'CV'
            g0=data.gc; dg0=data.dgc; g1=data.gV; dg1=data.dgV;
        case 'BCV'
            g0=data.muAgg; dg0=data.dgmu;
            g1=[data.gc/opt.cFactor-1;data.gV];
            dg1=[data.dgc/opt.cFactor,data.dgV];
        case 'BV'
            g0=data.muAgg; dg0=data.dgmu;
            g1=data.gV; dg1=data.dgV;
        case 'VBC'
            g0=data.volume; dg0=data.dVolume;
            g1=[data.gmuBLF;data.gc/opt.cFactor-1];
            dg1=[data.dgmuBLF,data.dgc/opt.cFactor];
        case 'VBBC'
            g0=data.volume; dg0=data.dVolume;
            g1=[data.gmuBLF1;data.gmuBLF2;data.gc/opt.cFactor-1];
            dg1=[data.dgmuBLF1,data.dgmuBLF2,data.dgc/opt.cFactor];
        case 'CBV'
            g0=data.gc; dg0=data.dgc;
            g1=[data.gmuBLF;data.gV];
            dg1=[data.dgmuBLF,data.dgV];
        case 'CBBV'
            g0=data.gc; dg0=data.dgc;
            g1=[data.gmuBLF1;data.gmuBLF2;data.gV];
            dg1=[data.dgmuBLF1,data.dgmuBLF2,data.dgV];
        otherwise
            error('TopBuck:InvalidOptType','Unsupported optType: %s.',char(opt.opt));
    end
    g1=g1(:); dg0=dg0(:);
    if ~isscalar(g0) || numel(dg0)~=n || ~isequal(size(dg1),[n,numel(g1)]) || ...
            any(~isfinite([g0;g1])) || any(~isfinite(dg0)) || any(~isfinite(dg1(:)))
        error('TopBuck:InvalidOptimizationData','Objective or constraint dimensions/values are invalid.');
    end
end
