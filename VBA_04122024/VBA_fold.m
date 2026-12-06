function out = VBA_fold(vx,X)
% folds vector vx into subfields and/or cell entries of X
% function out = VBA_fold(X,vx)
% IN:
%   - vx: vectorized entries of X
%   - X: any ND matrix, structure and/or cell array
% OUT:
%   - out: X, having replaced its entries with those of vx
% See VBA_unfold.m.

out = X;
if iscell(X)
    for i=1:numel(X)
        vx0 = VBA_unfold(X{i});
        o = VBA_fold(vx(1:length(vx0)),X{i});
        out{i} = o;
        vx(1:length(vx0)) = [];
    end
elseif isstruct(X)
    fn = fieldnames(X);
    for j=1:length(X)
        for i=1:length(fn)
            vx0 = VBA_unfold(getfield(X(j),fn{i}));
            o = VBA_fold(vx(1:length(vx0)),getfield(X(j),fn{i}));
            out(j) = setfield(out(j),fn{i},o);
            vx(1:length(vx0)) = [];
        end
    end
elseif isnumeric(X) || islogical(X)
    out = reshape(vx(1:numel(X)),size(X));
elseif ischar(X) || isequal(class(X),'function_handle')
    out = X; % leave X unchanged!!!
else
    disp('VBA_fold: issue with some entry of X!')
    keyboard
end