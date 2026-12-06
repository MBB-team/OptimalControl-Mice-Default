function fit = VBA_fit(posterior,out)
% derives standard model fit accuracy metrics
% function fit = VBA_fit(posterior,out)
% IN:
%   - posterior/out: output structures of VBA_NLStateSpaceModel.m
% OUT:
%   - fit: structure, containing the following fields:
%       .LL: log-likelihood of the model
%       .AIC: Akaike Information Criterion
%       .BIC: Bayesian Informaion Criterion
%       .R2: coefficient of determination (fraction of explained variance).
%       .acc and .bacc [only if data is binary]: acc is classification
%       accuracy (fraction of correctly predicted outcomes) and bacc is
%       balanced accuracy. 
%
% [Notes]:
%   - 21/04/2017: Before, the field .R2 used to report the coef of
% determination for continuous data and the balanced accuracy for binary
% data. Now the field .R2 is always reported.


% 0- remove unfitted data 
indIn = (find(out.options.isYout==0));
y = vec(out.y(indIn));
gx = vec(out.suffStat.gx(indIn));

% 1- effective model dimensions
fit.ny = length(indIn);
fit.np = 0;
if out.dim.n_phi > 0
    indIn = out.options.params2update.phi;
    fit.np = fit.np + length(indIn);
end
if out.dim.n_theta > 0
    indIn = out.options.params2update.theta;
    fit.np = fit.np + length(indIn);
end
if out.dim.n > 0
    indIn = out.options.params2update.x0;
    fit.np = fit.np + length(indIn);
    if ~isinf(out.options.priors.a_alpha) && ~isequal(out.options.priors.b_alpha,0)
        for t=1:out.dim.n_t
            indIn = out.options.params2update.x{t};
            fit.np = fit.np + length(indIn);
        end
    end
end

% 2- log-likelihood
if out.options.binomial || out.options.UNL
    fit.LL = out.suffStat.logL;
else % gaussian likelihood
    % LL =  -0.5*(y-E[y])'*inv(V[Y])*(y-E[y])
    %       -0.5*log(det(V[y]))
    %       -0.5*ny*log(2*pi)
    v = posterior.b_sigma./posterior.a_sigma; % E[var(residuals)]
    fit.LL = -0.5*out.suffStat.dy2/v; % LL: 1st term
    for t=1:out.dim.n_t
        fit.LL = fit.LL + 0.5* VBA_logDet(out.options.priors.iQy{t}/v); % LL: 2nd term
    end
    fit.LL = fit.LL - 0.5*fit.ny*log(2*pi); % LL: 3rd term
end

% 3- AIC/BIC
fit.AIC = fit.LL - fit.np;
fit.BIC = fit.LL - 0.5*fit.np*log(fit.ny);

% 4- coefficient of determination
SS_tot = sum((y-mean(y)).^2);
SS_err = sum((y-gx).^2);
fit.R2 = 1-(SS_err/SS_tot);


% classification accuracy and balanced accuracy
if out.options.binomial
    bg = gx>.5; % binarized model predictions
    tp = sum(y.*bg); % true positives
    fp = sum((1-y).*bg); % false positives
    fn = sum(y.*(1-bg)); % false negatives
    tn = sum((1-y).*(1-bg)); % true negatives
    P = tp + fn; % positives
    N = tn + fp; % negatives
    fit.acc = (tp+tn)./(P+N); % accuracy
    fit.bacc = 0.5*(tp./P + tn./N); % balanced accuracy
end


% suffStat = out.suffStat;
% 
% % Log-likelihood
% if out.options.binomial || out.options.UNL
%     fit.LL = out.suffStat.logL;
%     fit.ny = sum(1-out.options.isYout(:));
% else
%     v = posterior.b_sigma./posterior.a_sigma;
%     fit.LL = -0.5*out.suffStat.dy2/v;
%     fit.ny = 0;
%     for t=1:out.dim.n_t
%         ldq = VBA_logDet(out.options.priors.iQy{t}/v);
%         fit.ny = fit.ny + length(find(diag(out.options.priors.iQy{t})~=0));
%         fit.LL = fit.LL + 0.5*ldq;
%     end
%     fit.LL = fit.LL - 0.5*fit.ny*log(2*pi); 
% end
% 
% % AIC/BIC
% fit.np = 0;
% if out.dim.n_phi > 0
%     indIn = out.options.params2update.phi;
%     fit.np = fit.np + length(indIn);
% end
% if out.dim.n_theta > 0
%     indIn = out.options.params2update.theta;
%     fit.np = fit.np + length(indIn);
% end
% if out.dim.n > 0  && ~isinf(out.options.priors.a_alpha) && ~isequal(out.options.priors.b_alpha,0)
%     for t=1:out.dim.n_t
%         indIn = out.options.params2update.x{t};
%         fit.np = fit.np + length(indIn);
%     end
% end
% fit.AIC = fit.LL - fit.np;
% fit.BIC = fit.LL - 0.5*fit.np*log(fit.ny);
% 
% 
% if ~out.options.binomial
%     % coefficient of determination
%     SS_tot = sum((out.y(:)-mean(out.y(:))).^2);
%     SS_err = sum((out.y(:)-suffStat.gx(:)).^2);
%     fit.R2 = 1-(SS_err/SS_tot);
% else
%     % balanced accuracy
%     bg = out.suffStat.gx>.5; % binarized model predictions
%     tp = sum(vec(out.y).*vec(bg)); % true positives
%     fp = sum(vec(1-out.y).*vec(bg)); % false positives
%     fn = sum(vec(out.y).*vec(1-bg)); % false positives
%     tn = sum(vec(1-out.y).*vec(1-bg)); %true negatives
%     P = tp + fn;
%     N = tn + fp;
%     fit.R2 = 0.5*(tp./P + tn./N);
%     fit.acc = (tp+tn)./(P+N);
% end
