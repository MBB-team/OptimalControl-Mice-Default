function out = VBA_unfold(X)
% unfolds and vectorize all subfields and/or cell entries of input X
% function out = VBA_unfold(X)
% IN:
%   - X: any ND matrix, structure and/or cell array
% OUT:
%   - out: vectorized entries of input X (strings are replaced with NaNs)
% See VBA_fold.m.

out = [];
if iscell(X)
    for i=1:numel(X)
        out = [out;VBA_unfold(X{i})];
    end
elseif isstruct(X)
    fn = fieldnames(X);
    for j=1:length(X)
        for i=1:length(fn)
            out = [out;VBA_unfold(getfield(X(j),fn{i}))];
        end
    end
elseif isnumeric(X)
    if ~isequal(class(X),'double')
        out = vec(double(X)); % otherwise this messes the whole unfolded X!
    else
        out = vec(X);
    end
elseif islogical(X)
    out = vec(X);
else
    out = NaN(numel(X),1);
end