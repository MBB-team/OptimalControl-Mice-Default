function [b,R2,out] = VBA_logisticReg(y0,X,binFlag)
% This function runs a simple logistic regression using VBA
% function [b] = VBA_logisticReg(y0,X)
% The logistic regression model is written as:
% P(y=1|b) = sig(X*b)
% where X is the correpsonding design matrix and b are the regression
% parameters.
% Note that if y is not binary, then this function binarizes it (using a
% simple median split).
% IN:
%   - y0: vector of binary data
%   - X: design matrix
%   - binFlag: flag for binary data (1: binary [default], 0: continuous)
% OUT:
%   - b: estimated regression weights

try,binFlag;catch,binFlag=1;end

M.g_fname = @g_logistic;
M.options.binomial = binFlag;
M.options.inG.X = X;
M.options.inG.binFlag = binFlag;
M.options.DisplayWin = 0;
M.options.verbose = 0;
M.dim.n_phi = size(X,2);
M.options.priors.SigmaPhi = 1e2*eye(M.dim.n_phi);
if binFlag && ~isequal(unique(y0),[0;1])
    my = median(y0);
    y = NaN(size(y0));
    y(y0>my) = 1;
    y(y0<my) = 0;
else
    y = y0;
    if ~binFlag
        M.dim.n_phi = M.dim.n_phi + 2;
        M.options.priors.b_sigma = var(y);
    end
end
[posterior,out] = VBA_main(y,M);
b = posterior.muPhi;
R2 = out.fit.R2;
out.posterior = posterior;
% pause
