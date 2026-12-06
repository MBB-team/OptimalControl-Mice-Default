function [p,E,V] = VBA_gammapdf(x,a,b)
% computes the gamma probability density function
% [p,E,V] = VBA_gammapdf(x,a,b)
% IN:
%   - x: the value of the gamma-distributed random variable
%   - a/b: scale and shape parameters
% OUT:
%   - p: the gamma probability density function evaluated at x
%   - E/V: first- and second-order moments of the gamma density

E = a./b;
V = E./b;
logp = a.*log(b) - gammaln(a) + (a-1).*log(x) - b.*x;
p = exp(logp);