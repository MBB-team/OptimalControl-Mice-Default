function [flag] = VBA_isOne(X)
% true if X is an identity matrix
% function [flag] = VBA_isOne(X)
% IN:
%   - X: 2D matrix to be checked
% OUT:
%   - flag: 1 id X is identity, 0 if not

[n] = size(X);
flag = 0;
if length(n)==2 && n(1)==n(2)
    if ~issparse(X) && isequal(X,eye(n(1))) % identity matrix
        flag = 1;
    elseif issparse(X) && isequal(X,speye(n(1))) % identity matrix
        flag = 1;
    end
end