function [LEL,ELL,LLs] = VBA_lev_IS(posterior,out,Nmc,verbose)
% computes the log- model evidence using VB importance sampling
%  [ELL,LEL] = VBA_lev_IS(posterior,out)
% Model evidence derivation under importance relies on: (i) sampling model
% variables X under a "proposal density" q(X) (here the VBA posterior), and
% (ii) performing a weighted average of the likelihood p(y|X) of these
% samples, where the weights are defined as the ratio p(X)/q(X). The
% quality of this scheme can be eyeballed in terms of the proportion of
% samples whose likelihood is nonzero.
% Note: for the sake of simplicity, the proposal density on hidden states
% is not VBA's posterior density, but their prior (conditional on proposal
% samples of evolution parameters and hyperparameters). 
% IN:
%   - posterior/out: output structures of VBA_NLStateSpaceModel.m
%   - Nmc: number of Monte-Carlo samples (default is 1e5)
%   - verbose: verbose flag for Monte-Carlo sampling progress
% OUT:
%   - LEL: log(E[likelihood]). This is the log model evidence.
%   - ELL: E[log(likelihood)]. This is closer to VB free energy.
%   - LLs: samples' log (weighted) likelihoods

et0 = clock;
try,Nmc;catch,Nmc=1e5;end
try,verbose;catch,verbose=1;end

% sample from proposal (=posterior) density
dim = out.dim;
q = posterior;
p0 = out.options.priors;
[x0,theta,phi,alpha,sigma,lw] = sampleFromQ(q,p0,dim,Nmc);

% evaluate log-likelihood of importance samples
options = out.options;
iQy = options.priors.iQy;
if dim.n >0 % sample state trajectories
    iQx = options.priors.iQx;
end
y = out.y;
u = VBA_getU(out.u,options,dim,'2macro');
gX = NaN(dim.p,dim.n_t,Nmc);
LLs = zeros(1,Nmc);
if verbose
    fprintf(1,'Performing VB importance sampling...')
    fprintf(1,'%6.2f %%',0)
end
for i=1:Nmc % loop over number of importance samples
    if dim.n >0 
        X = VBA_evalFun('f',x0(:,i),theta(:,i),u(:,1),options,dim,1);
        if ~isinf(alpha(i))
            C = VBA_getISqrtMat(iQx{1});
            eta = (1./sqrt(alpha))*C*randn(dim.n,1);
            X = X + eta;
        end
    else
        X = [];
    end
    gX(:,1,i) = VBA_evalFun('g',X,phi(:,i),u(:,1),options,dim,1);
    LLs(i) = LLs(i) + logLikelihoodGLM(y(:,1),gX(:,1,i),sigma(i),iQy{1},options,1);
    for t=2:dim.n_t
        if dim.n >0
            X = VBA_evalFun('f',X,theta(:,i),u(:,t),options,dim,t);
            if ~isinf(alpha(i))
                C = VBA_getISqrtMat(iQx{t});
                eta = (1./sqrt(alpha))*C*randn(dim.n,1);
                X = X + eta;
            end
        else
            X = [];
        end
        gX(:,t,i) = VBA_evalFun('g',X,phi(:,i),u(:,t),options,dim,t);
        LLs(i) = LLs(i) + logLikelihoodGLM(y(:,1),gX(:,t,i),sigma(i),iQy{t},options,t);
    end
    % Display progress
    if verbose && isequal(floor(i/100),(i/100))
        fprintf(1,repmat('\b',1,8))
        fprintf(1,'%6.2f %%',100*i/Nmc)
    end
    if isweird(LLs(i))
        LLs = NaN;
        break
    end
end
% Display progress
if verbose 
    if ~isnan(LLs)
        fprintf(1,repmat('\b',1,8))
        fprintf(1,[' OK (took ',num2str(etime(clock,et0)),' seconds).'])
        fprintf(1,'\n')
    else
        fprintf(1,repmat('\b',1,8))
        fprintf(1,[' not OK (there was a numerical issue).'])
        fprintf(1,'\n')
    end
end

% perform importance-weighted likelihood averaging
LLs = LLs + lw;
ELL = mean(LLs);
mL = max(LLs); % for numerical purposes
LEL = mL + log(mean(exp(LLs-mL)));

if verbose
    tmp = exp(LLs-mL);
    ne = length(find(tmp>1/Nmc));
    disp(['Effective importance samples: ',num2str(ne),' out of ',num2str(Nmc),' (',num2str(100*ne/Nmc,1),'%)'])
end


function [x0,theta,phi,alpha,sigma,lw] = sampleFromQ(q,p0,dim,Nmc)
% sample model variables under proposal density q (and evaluate weights)
lw = zeros(1,Nmc);
if isempty(q.a_sigma) || isempty(q.b_sigma)
    sigma = [];
else
    p.a = q.a_sigma;
    p.b = q.b_sigma;
    sigma = VBA_sample('gamma',p,Nmc,0);
    [wq] = VBA_gammapdf(sigma,q.a_sigma,q.b_sigma);
    [wp0] = VBA_gammapdf(sigma,p0.a_sigma,p0.b_sigma);
    lw = lw + log(wp0) - log(wq);
end
if dim.n > 0
    p.mu = q.muX0;
    p.Sigma = q.SigmaX0;
    x0 = VBA_sample('gaussian',p,Nmc,0);
    if isinf(q.a_alpha) && isequal(q.b_alpha,0)
        alpha = Inf*ones(1,Nmc);
    else
        p.a = q.a_alpha;
        p.b = q.b_alpha;
        alpha = VBA_sample('gamma',p,Nmc,0);
        [wq] = VBA_gammapdf(alpha,q.a_alpha,q.b_alpha);
        [wp0] = VBA_gammapdf(alpha,p0.a_alpha,p0.b_alpha);
        lw = lw + log(wp0) - log(wq);
    end
else
    x0 = [];
    alpha = [];
end
if dim.n_theta > 0
    p.mu = q.muTheta;
    p.Sigma = q.SigmaTheta;
    theta = VBA_sample('gaussian',p,Nmc,0);
    [wq] = VBA_normalpdf(theta,q.muTheta,q.SigmaTheta);
    [wp0] = VBA_normalpdf(theta,p0.muTheta,p0.SigmaTheta);
    lw = lw + log(wp0) - log(wq);
else
    theta = [];
end
if dim.n_phi > 0
    p.mu = q.muPhi;
    p.Sigma = q.SigmaPhi;
    phi = VBA_sample('gaussian',p,Nmc,0);
    [wq] = VBA_normalpdf(phi,q.muPhi,q.SigmaPhi);
    [wp0] = VBA_normalpdf(phi,p0.muPhi,p0.SigmaPhi);
    lw = lw + log(wp0) - log(wq);
else
    phi = [];
end



function LL = logLikelihoodGLM(y,gx,sigma,iQy,options,t)
% evaluate log-likelihood
ind = find(options.isYout(:,t)==0);
y = y(ind);
gx = gx(ind);
if ~options.binomial
    iQy = iQy(ind,ind);
    e = y-gx;
    iVe = iQy*e;
    e2 =  sum(e.*iVe,1);
    n = length(ind);%length(find(diag(iQy)>0));
    LL = -0.5*n*log(2*pi)+ 0.5*VBA_logDet(iQy)+ 0.5*n*log(sigma) - 0.5*sigma.*e2;
else
    LL = y.*log(gx) + (1-y).*log(1-gx);
end





