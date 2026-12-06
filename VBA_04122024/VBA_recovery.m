function [results] = VBA_recovery(u,f_fname,g_fname,dim,options,Nmc)
% VBA analysis of parameter recovery
% function [results] = VBA_recovery(u,f_fname,g_fname,dim,options)
% This function assesses the identifiability of a given generative model,
% which is specified in terms of observation/evolution functions, as well
% as priors on model parameters.
% It first performs Monte-Carlo simulations (simulate data and
% invert model), and then regress the estimated parameters on simulated
% parameters.
% Of particular interest is the relative amount of variance in each
% estimated parameter that can be explained by variations in simulated
% parameters.
% IN :
%   - u/f_fname/g_fname/dim/options: [See VBA_NLStateSpaceModel.m for i/o]
%   Note that the 'dim' structure has to contain the 'p' and 'n_t'
%   subfields. Also: if model simulations require feedback, then the
%   ensuing structure (cf. simulateNLSS_fb.M) can be passed as a subfield
%   'feedback' of the 'options' input structure.
%   - Nmc: number of Monte-Carlo simulations (by default, 1e3) 
% OUT:
%   - results: a structure variable with the following subfields:
%       .in: a summary of input info (u,f_fname,g_fname,dim,options,Nmc)
%       .raw: reports the raw Monte-Carlo results, in terms of simulated
%       parameters (raw.X), estimated parameters (raw.Y) and fit accuracies
%       (raw.R2). Note: raw.iok contains the indices of parameters that
%       were not fixed!
%       .reg: reports the ensuing multiple regression analyses, in terms of
%       the normalized regression weights (reg.b) their p-value (reg.pv)
%       and whether or not they pass the 5% significance threshold (reg.s).
%       Note: for all these matrices, rows and columns correspond to
%       estimated and simulated parameters, respectively (ie reg.b(i,j) is
%       the weight of the j^th simulated parameter on the i^th estimated
%       parameter). In addition, reg.R is the amount of explained variance
%       for each simulated parameter.
% Results can be re-displayed using VBA_displayRecovery.m!

tStart = tic;
dbstop if error

try;Nmc;catch;Nmc=1e3;end % number of Monte-Carlo simulations

% check dim stucture
if ~isfield(dim,'n')
    disp('VBA_recovery.m: error: dim.n is lacking!')
    results = [];
    return
end
if ~isfield(dim,'n_theta')
    disp('VBA_recovery.m: error: dim.n_theta is lacking!')
    results = [];
    return
end
if ~isfield(dim,'n_phi')
    disp('VBA_recovery.m: error: dim.n_phi is lacking!')
    results = [];
    return
end
if ~isfield(dim,'n_t')
    disp('VBA_recovery.m: error: dim.n_t is lacking!')
    results = [];
    return
end
if ~isfield(dim,'p')
    disp('VBA_recovery.m: error: dim.p is lacking!')
    results = [];
    return
end

% check priors
if ~isfield(options,'priors')
    options.priors = [];
end
if ~isfield(options,'verbose')
    options.verbose = 1;
end
if ~isfield(options,'binomial')
    options.binomial = 0;
end
disp('--- PARAMETER RECOVERY ANALYSIS:')
[priors] = VBA_fillInPriors(dim,options);
options.DisplayWin = 0;
options.verbose = 1;
options.dim = dim;

% store input info
results.date = clock;
results.in.f_fname = f_fname;
results.in.g_fname = g_fname;
results.in.u = u;
results.in.options = options;
results.in.options.priors = priors;
results.in.dim = dim;
results.in.Nmc = Nmc;

% simulate model parameters
ss.mu = priors.muPhi;
ss.Sigma = priors.SigmaPhi;
indIn = find(diag(ss.Sigma)~=0);
PHI = VBA_sample('gaussian',ss,Nmc,0);
ss.mu = priors.muTheta;
ss.Sigma = priors.SigmaTheta;
indIn = [indIn;dim.n_phi+find(diag(ss.Sigma)~=0)];
try
    THETA = VBA_sample('gaussian',ss,Nmc,0);
catch
    THETA = zeros(0,Nmc);
end
ss.mu = priors.muX0;
ss.Sigma = priors.SigmaX0;
indIn = [indIn;dim.n_phi+dim.n_theta+find(diag(ss.Sigma)~=0)];
try
    X0 = VBA_sample('gaussian',ss,Nmc,0);
catch
    X0 = zeros(0,Nmc);
end
X = [PHI',THETA',X0'];
X(:,indIn) = VBA_orth(X(:,indIn),0); % for recovery analysis purposes!

% Monte-Carlo simulation series
Y = NaN(Nmc,size(X,2)); % estimated parameters
R2 = NaN(Nmc,1); % fit quality
% progression
fprintf(1,['Performing Monte-Carlo simulations...'])
fprintf(1,'%6.2f %%',0)
for imc = 1:Nmc
    % 1- simulate data
    phi = X(imc,1:dim.n_phi)';
    theta = X(imc,dim.n_phi+1:dim.n_phi+dim.n_theta)';
    x0 = X(imc,dim.n_phi+dim.n_theta+1:dim.n_phi+dim.n_theta+dim.n)';
    if isfield(options,'feedback')
        fb = options.feedback;
        [y,x,x0,eta,e,u] = simulateNLSS_fb(dim.n_t,f_fname,g_fname,theta,phi,u,Inf,Inf,options,x0,fb);
    else
        [y] = simulateNLSS(dim.n_t,f_fname,g_fname,theta,phi,u,Inf,Inf,options,x0);
    end
    if VBA_isweird(y)
        keyboard
    end
    % 2- invert model
    M = struct('u',u,'f_fname',f_fname,'g_fname',g_fname,'dim',dim,'options',options);
    [posterior,out] = VBA_main(y,M);
%     [posterior,out] = VBA_NLStateSpaceModel(y,u,f_fname,g_fname,dim,options);
    % 3- store simulated parameters
    Y(imc,:) = [posterior.muPhi',posterior.muTheta',posterior.muX0'];
    R2(imc) = out.fit.R2;
    % progression
    fprintf(1,repmat('\b',1,8))
    fprintf(1,'%6.2f %%',100*imc/Nmc)
end
% progression
dt = toc(tStart);
if floor(dt./60) == 0
    timeString = [num2str(floor(dt)),' sec'];
else
    timeString = [num2str(floor(dt./60)),' min'];
end
fprintf(1,repmat('\b',1,8))
fprintf([' OK (took ~',timeString,').']);
fprintf('\n')

% store results
results.raw.Y = Y;
results.raw.X = X;
results.raw.R2 = R2;

% check fixed parameters
zY = zscore(Y);
iok = []; % indices of non-fixed parameters
for i=1:size(Y,2)
    if any(zY(:,i)~=0)
        iok = [iok;i];
    end
end
results.raw.iok = iok;

% regress estimated params on all simulated params
fprintf(1,['Regressing estimated params onto simulated params...'])
fprintf(1,'%6.2f %%',0)
% zY = zY(:,iok);
zX = zscore(X);
B = pinv(zX'*zX)*zX'*zY;
pv = NaN(size(zX,2),size(zX,2));
s = NaN(size(zX,2),size(zX,2));
b = NaN(size(zX,2),size(zX,2));
R = NaN(size(zY,2),1);
for i=1:length(iok) % loop over estimated parameters
    for j=1:size(zX,2) % test each simulated parameter in turn
        cij = zeros(size(X,2),1);
        cij(j) = 1;
        try
            pv(j,iok(i)) = GLM_contrast(zX,zY(:,iok(i)),cij,'F',0);
        end
        s(j,iok(i)) = pv(j,iok(i))<(0.05./(length(iok)*size(zX,2))); % mult comp
        b(j,iok(i)) = B(j,i);
        fprintf(1,repmat('\b',1,8))
        fprintf(1,'%6.2f %%',100*(j+(i-1)*size(zX,2))/(length(iok)*size(zX,2)))
    end
    % collect explained variance
    yhat = zX*b(:,iok(i));
    R(iok(i)) = 1 - sum((zY(:,iok(i))-yhat).^2)./(size(zY,1)-1);
end
fprintf(1,repmat('\b',1,8))
fprintf([' OK.']);
fprintf('\n')
% store results
results.reg.indMC = 1:Nmc;
results.reg.b = b;
results.reg.pv = pv;
results.reg.s = s;
results.reg.R = R;

% display results
results.handles = VBA_displayRecovery(results);
disp('--- Done.')



