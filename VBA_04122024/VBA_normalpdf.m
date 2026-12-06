function [p] = VBA_normalpdf(x,E,V)
% computes the normal probability density function
% [p] = normalpdf(x,E,V)
% IN:
%   - x: the value of the normally-distributed random variable
%   - E/V: first- and second-order moments of the normal density
% OUT:
%   - p: the beta probability density function evaluated at x

[k,n] = size(x);
iV = VBA_inv(V);
e = repmat(E,1,n)-x;
iVe = iV*e;
logp = -(k/2).*log(2*pi) - 0.5*VBA_logDet(V) - 0.5*sum(e.*iVe,1);
p = exp(logp);