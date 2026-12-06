function [flag] = VBA_isweird(X)
% true if X contains any Infs, NaNs or non real entries
% function [flag] = VBA_isweird(X)
% IN:
%   - X: N-D matrix (or cell array of matrices) to be checked
% OUT:
%   - flag: 1 id X is weird, 0 if not, -1 if not numeric (e.g. string)


if iscell(X)
    ok = 1;
    for i=1:numel(X)
        ok = ok & ~VBA_isweird(X{i});
    end
    flag = ~ok;
elseif isstruct(X)
    ok = 1;
    fn = fieldnames(X);
    for i=1:length(fn)
        ok = ok & ~VBA_isweird(getfield(X,fn{i}));
    end
    flag = ~ok;
elseif isnumeric(X) || islogical(X)
    flag = 0;
    if any(isinf(X(:))) || any(isnan(X(:))) || any(~isreal(X(:)))
        flag = 1;
    end
else
    flag = -1;
end