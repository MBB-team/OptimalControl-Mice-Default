function [p,E,V] = VBA_betapdf(x,a,b)
% computes the beta probability density function
% [p] = VBA_betapdf(x,a,b)
% IN:
%   - x: the value of the beta-distributed random variable
%   - a/b: shape parameters of the beta density
% OUT:
%   - p: the beta probability density function evaluated at x
%   - E/V: first- and second-order moments of the gamma density

E = a./(a+b);
V = a.*b./((a+b+1).*(a+b).^2);
K = gammaln(a) + gammaln(b) - gammaln(a+b);
logp = (a-1).*log(x) + (b-1).*log(1-x) - K;
p = exp(logp);