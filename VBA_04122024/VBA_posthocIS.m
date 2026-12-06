function [posterior,out] = VBA_posthocIS(pVBA,oVBA,Nmc,verbose)
% Importance-sampling inference (using VBA's posterior as proposal density)
%  [posterior,out] = VBA_posthocIS(pVBA,oVBA,Nmc,verbose)
% So-called "importance sampling" or IS is an efficient Monte-Carlo
% sampling method for statistical inference. Given an arbitrary proposal
% density q(X) on model variables X, IS can be used to evaluate the first
% two posterior moments of X and the model evidence.
% IN:
%   - pVBA,oVBA: output structures of VBA_NLStateSpaceModel.m
%   - Nmc: number of Monte-Carlo samples (default is 1e5)
%   - verbose: verbose flag for Monte-Carlo sampling progress
% OUT:
%   - posterior: same as for VBA_NLStateSpaceModel.m
%   - out: same as for VBA_NLStateSpaceModel.m, with additional info stored
%   in the substructure .ISinfo (in particular: out.ISinfo.LME is the log
%   model evidence).

et0 = clock;
try,Nmc;catch,Nmc=1e5;end
try,verbose;catch,verbose=1;end
if Nmc <= 1
    disp('VBA_posthocIS: too few samples! Please increase Nmc.')
    posterior = [];
    out = [];
    return
end

% sample model variables from proposal (=VBA posterior) density
dim = oVBA.dim;
q = pVBA;
p0 = oVBA.options.priors;
options = oVBA.options;
options.tStart = tic;
[x0,theta,phi,alpha,sigma,lw] = sampleFromQ(q,p0,dim,Nmc);

% evaluate log-likelihood of importance samples

iQy = options.priors.iQy;
if dim.n >0 % sample state trajectories
    iQx = options.priors.iQx;
end
y = oVBA.y;
u = VBA_getU(oVBA.u,options,dim,'2macro');
X = NaN(dim.n,dim.n_t,Nmc);
gX = NaN(dim.p,dim.n_t,Nmc);
LLs = zeros(1,Nmc);
if verbose
    fprintf(1,'Performing VB importance sampling...')
    fprintf(1,'%6.2f %%',0)
end
for i=1:Nmc % loop over number of importance samples
    if dim.n >0
        X(:,1,i) = VBA_evalFun('f',x0(:,i),theta(:,i),u(:,1),options,dim,1);
        if ~isinf(alpha(i))
            C = VBA_getISqrtMat(iQx{1});
            eta = (1./sqrt(alpha))*C*randn(dim.n,1);
            X(:,1,i) = X(:,1,i) + eta;
        end
    end
    gX(:,1,i) = VBA_evalFun('g',X(:,1,i),phi(:,i),u(:,1),options,dim,1);
    LLs(i) = LLs(i) + logLikelihoodGLM(y(:,1),gX(:,1,i),sigma(i),iQy{1},options,1);
    for t=2:dim.n_t
        if dim.n >0
            X(:,t,i) = VBA_evalFun('f',X(:,t-1,i),theta(:,i),u(:,t),options,dim,t);
            if ~isinf(alpha(i))
                C = VBA_getISqrtMat(iQx{t});
                eta = (1./sqrt(alpha))*C*randn(dim.n,1);
                X(:,t,i) = X(:,t,i) + eta;
            end
        end
        gX(:,t,i) = VBA_evalFun('g',X(:,t,i),phi(:,i),u(:,t),options,dim,t);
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



% IS estimate of model evidence
LLs = LLs + lw; % log- weighted likelihoods
mL = max(LLs); % for numerical purposes
logpY = mL + log(mean(exp(LLs-mL))); % log model evidence
W = vec(exp(LLs-logpY)); % importance weights

% perform importance-weighted averaging
posterior = q;
dW = spdiags(W,0,sparse(Nmc,Nmc));
if ~isempty(sigma)
    Esigma = sigma*W/Nmc;
    Vsigma = ((sigma-Esigma).^2)*W/Nmc;
    posterior.b_sigma = Esigma/Vsigma;
    posterior.a_sigma = Esigma*posterior.b_sigma;
end
if dim.n > 0
    posterior.muX0 = x0*W/Nmc;
    e = x0-repmat(posterior.muX0,1,Nmc);
    posterior.SigmaX0 = e*dW*e'/Nmc;
    if dim.n_t > 0
        posterior.muX = zeros(dim.n,dim.n_t);
        VX.current = cell(dim.n_t,1);
        for t=1:dim.n_t
            Xt = permute(X(:,t,:),[1,3,2]);
            posterior.muX(:,t) = Xt*W/Nmc;
            e = Xt - repmat(posterior.muX(:,t),1,Nmc);
            VX.current{t} = e*dW*e'/Nmc;
        end
    end
    if ~isinf(q.a_alpha) && ~isequal(q.b_alpha,0)
        Ealpha = alpha*W/Nmc;
        Valpha = ((alpha-Ealpha).^2)*W/Nmc;
        posterior.b_alpha = Ealpha/Valpha;
        posterior.a_alpha = Ealpha*posterior.b_alpha;
    end
end
if dim.n_theta > 0
    posterior.muTheta = theta*W/Nmc;
    e = theta - repmat(posterior.muTheta,1,Nmc);
    posterior.SigmaTheta = e*dW*e'/Nmc;
end
if dim.n_phi > 0
    posterior.muPhi = phi*W/Nmc;
    e = phi - repmat(posterior.muPhi,1,Nmc);
    posterior.SigmaPhi = e*dW*e'/Nmc;
end


% fill in supplementary info
out = oVBA;
out.ISinfo.samples = struct('phi',phi,'theta',theta,'x',X,'x0',x0,'sigma',sigma,'alpha',alpha);
out.ISinfo.weights = W;
out.ISinfo.LME = logpY;
for t=1:dim.n_t
    gXt = permute(gX(:,t,:),[1,3,2]);
    out.suffStat.gx(:,t) = gXt*W/Nmc;
    if ~options.binomial
        e = gXt - repmat(out.suffStat.gx(:,t),1,Nmc);
        vgxt = (e.^2)*W/Nmc;
        out.suffStat.vy(:,t) = vgxt + (1./Esigma).*diag(VBA_inv(iQy{t},[]));
    else
        out.suffStat.vy(:,t) = out.suffStat.gx(:,t).*(1-out.suffStat.gx(:,t));
    end
end
out.fit = VBA_fit(posterior,out);
[~,out] = VBA_getDiagnostics(posterior,out);
out.date = clock;
out.dt = toc(options.tStart);
out.options.figName = 'Importance sampling inference';
out.u = VBA_getU(u,options,dim,'back2micro');

% command-line feedback
if verbose
    ne = length(find(W>max(W)/Nmc));
    disp(['Effective importance samples: ',num2str(ne),' out of ',num2str(Nmc),' (',num2str(100*ne/Nmc,3),'%)'])
    str = VBA_summary(out);
    str{2} = ['Importance sampling used ',num2str(Nmc),' samples.'];
    VBA_disp(str(setdiff(1:6,1:2)),options)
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





