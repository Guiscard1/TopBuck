function args = validateInput(dispMethod, eigMethod, caseName, optType, Xinitial, runTag)
%VALIDATEINPUT Validate public inputs before any model allocation.
    args = struct();
    args.dispMethod = lower(char(dispMethod));
    args.eigMethod = lower(char(eigMethod));
    args.caseName = upper(char(caseName));
    args.optType = upper(char(optType));
    if ~isnumeric(Xinitial) || ~isreal(Xinitial) || ~isvector(Xinitial) || isempty(Xinitial)
        error('TopBuck:InvalidXinitial','Xinitial 必须为非空实数向量。');
    end
    args.Xinitial = Xinitial(:);
    if ~(ischar(runTag) || (isstring(runTag) && isscalar(runTag)))
        error('TopBuck:InvalidRunTag','runTag 必须为标量字符串或字符向量。');
    end
    args.runTag = char(runTag);

    mustBeMember(args.dispMethod, {'cholesky','mgcg','agmg'});
    mustBeMember(args.eigMethod, {'full','multilevel','pod'});
    mustBeMember(args.caseName, {'CB','MBB4'});
    if ~ismember(args.optType, {'CV','BCV','BV','VBC','VBBC','CBV','CBBV'})
        error('TopBuck:InvalidOptType','optType 必须是 CV/BCV/BV/VBC/VBBC/CBV/CBBV。');
    end
    if isempty(args.Xinitial) || any(~isfinite(args.Xinitial))
        error('TopBuck:InvalidXinitial','Xinitial 必须是非空有限数值向量。');
    end
    if any(args.Xinitial<0 | args.Xinitial>1)
        error('TopBuck:InvalidDensity','Xinitial 的密度必须位于 [0,1]。');
    end
    if isempty(args.runTag) || isempty(regexp(args.runTag,'^[A-Za-z0-9_-]+$','once'))
        error('TopBuck:InvalidRunTag','runTag 仅允许字母、数字、下划线和连字符。');
    end
end
