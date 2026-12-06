function [Fs,vba] = VBA_mediation(Y,X,M,options)
% variational treatment of mediation analysis
% function [out] = VBA_mediation(Y,X,M,options)
% Let us consider the following regression equations:
% M = P(1) + P(2)*X + e_M
% Y = P(3) + P(4)*M + P(5)*X + e_Y
% where X is the independent variable, M is the mediator variable and Y is
% the dependent variable.
% Testing whether the effect of X onto Y is mediated by M reduces to
% testing the indirect path ab=0, or equivalently: a=0 OR b=0. This is the
% statistical test performed by this function.
% IN:
%   - Y: the dependent variable
%   - X: the independent variable
%   - M: the mediator variable
%   - options: optional VBA structure
% OUT:
%   - posterior/out: VBA output structures

% normalize data
% Y = 2*zscore(Y);
% M = sqrt(2)*zscore(M);
% X = zscore(X);

% prepare VBA inversion options
dim = struct('n',0,'n_theta',0,'n_phi',5);
g_fname = @g_mediation;
options.DisplayWin = 0;
options.verbose = 0;
options.inG.X = X;
options.inG.M = M;
y = [Y;M];
S0 = eye(dim.n_phi);

% [H1]: un-interrupted model
priors.SigmaPhi = S0;
options.priors = priors;
[p1,o1] = VBA_NLStateSpaceModel(y,[],[],g_fname,dim,options);

% [H0a]: no X->M link, ie P(2)=0
priors.SigmaPhi = S0;
priors.SigmaPhi(2,2) = 0;
options.priors = priors;
[p2,o2] = VBA_NLStateSpaceModel(y,[],[],g_fname,dim,options);

% [H0b]: no M->Y link, ie P(4)=0
priors.SigmaPhi = S0;
priors.SigmaPhi(4,4) = 0;
options.priors = priors;
[p3,o3] = VBA_NLStateSpaceModel(y,[],[],g_fname,dim,options);

% [H0c]: no link at all
priors.SigmaPhi = S0;
priors.SigmaPhi(2,2) = 0;
priors.SigmaPhi(4,4) = 0;
options.priors = priors;
[p4,o4] = VBA_NLStateSpaceModel(y,[],[],g_fname,dim,options);

% wrap-up
Fs = [o1.F;o2.F;o3.F;o4.F];
vba.H1.posterior = p1;
vba.H1.out = o1;
vba.H0a.posterior = p2;
vba.H0a.out = o2;
vba.H0b.posterior = p3;
vba.H0b.out = o3;
vba.H0c.posterior = p4;
vba.H0c.out = o4;

