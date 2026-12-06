function [w,mut,EQ,Qt,ts] = get_wMDP_default_fast(params)
% Derive MDP-optimal stopping rule with default preferences
% function [w,dmut,Pt] = get_wMDP_default(params)
% This function derives the optimal threshold w(t) for the discounted
% benefit of effort investment, given parameters that control decision
% confidence and effort cost.
% IN:
%   - params: a structure with the following fields:
%       .R: decision importance
%   	.s2: noise variance (NB: s2 is normalized!!!)
%   	.v0: prior variance
%   	.k: unitary effort cost
%   	.nu: power of effort cost function
%   	.H: temporal horizon scaling factor (premultiplies (R/k)^(1/nu))
%   	.la: P(default attribution)
%       .q00: P(reward|default attribution)
% OUT:
%   - w: 2xT vector of signed evidence thresholds
%   - mut: signed evidence grid (for Pt)
%   - Pt: transition matrix

% Evaluate time-dependent quantities
T = params.T; % nb of time samples
H = ((params.R/params.k)^(1/params.nu))*params.H; % temporal horizon
ts = linspace(H/T,H,T); % temporal grid (up until H)
vt = 1./((1/params.v0)+ts./params.s2); % posterior variance
% s2 = T*params.s2./H; % amount of information per unit of time
% vt = 1./((1/params.v0)+[1:T]./s2); % posterior variance
% if ~isequal(vt,vt0)
%     keyboard
% end
Ct = params.k*(ts.^params.nu); % cost of processing
pit = (vt+T*params.s2./H)./(vt.^2); % transition precision
m0 = params.m0;

% Stationary transition matrix: P(dmu(t)|dmu(t-1))
maxmu = 2*sqrt(params.v0); % bound = 4 standard deviations
n = 4e2+1; % nb of grid points for mu(t)
mut = m0+linspace(-maxmu,maxmu,n)'; % grid point for mu(t)
logPt = -0.5*(mut'.^2 - 2*mut*(mut') + mut.^2); % squared distance on the grid (times -0.5)

% initialize oMCD variables
w = NaN(2,T); % discounted benefit threshold
EQ = NaN(length(mut),T-1); % expected optimal discounted benefit
Qt = NaN(length(mut),T); % expected optimal discounted benefit

% Temporal horizon: t=T
V1 = (1-params.la)*params.q00+params.la*myP(mut,vt(T)); % value of complying with the default
V0 = (1-params.la)*(1-params.q00)+params.la*myP(-mut,vt(T)); % value of overriding the default
Qt(:,T) = params.R*mymax(V1,V0) - Ct(T); % optimal net benefit
Pt = exp(logPt.*pit(T-1)); % un-normalized transition proba
Pt = bsxfun(@times,Pt,1./sum(Pt,2)); % normalized transition proba
EQ(:,T-1) = Pt*Qt(:,T); % E[Q(T)|mu(T-1)]


% discounted benefits' threshold: backward induction
for t=1:T-1 % loop through decision times (backward)
    % evaluate discounted benefit of stopping now
    V1 = (1-params.la)*params.q00+params.la*myP(mut,vt(T-t));
    V0 = (1-params.la)*(1-params.q00)+params.la*myP(-mut,vt(T-t));
    Qt(:,T-t) = params.R*mymax(V1,V0) - Ct(T-t); % optimal net benefit of stopping now
    % find critical point, i.e. dmu(t) such that Q(dmu(t)) = E[Q(dmu(t+1))|dmu(t)]
    icontinue = find(EQ(:,T-t)-Qt(:,T-t)>=0);
    iu_n = min(icontinue); % default-incongruent threshold
    iu_p = max(icontinue); % default-congruent threshold
    if ~isempty(icontinue) % if the crossing happens whithin the mu grid
        w(2,T-t) = myMU(iu_n,Qt(:,T-t),EQ(:,T-t),mut); % default-congruent threshold
        w(1,T-t) = myMU(iu_p+1,Qt(:,T-t),EQ(:,T-t),mut); % default-incongruent threshold
    end
    if T-t-1>0  % Bellman recurrence equation
        Pt = exp(logPt.*pit(T-t-1));
%         Pt = bsxfun(@times,Pt,1./sum(Pt,2));
        EQ(:,T-t-1) = (Pt*mymax(Qt(:,T-t),EQ(:,T-t)))./sum(Pt,2);
    end
end


function [P01] = myP(m,v)
P01 = mysig(pi*m./sqrt(3*v));

function sx = mysig(x)
sx = 1./(1+exp(-x));

function mx = mymax(x,y)
mx = max(x,y);
% b = 100;
% mx = log(exp(b*(x-mx))+exp(b*(y-mx)))./b + mx;

function mu = myMU(ind,Q,EQ,mus)
% linear approx to the crossing threshold
if ind == 1
    mu = mus(1);
elseif ind >= length(mus)
    mu = mus(end);
else
    try
        t = (Q(ind-1)-EQ(ind-1))./((EQ(ind)-EQ(ind-1))-(Q(ind)-Q(ind-1)));
        mu = t*mus(ind) + (1-t)*mus(ind-1);
    catch
        keyboard
    end
%     hf = figure;
%     ha = axes('parent',hf,'nextplot','add');
%     plot(ha,EQ(ind-1:ind),'k','marker','.')
%     plot(ha,Q(ind-1:ind),'r','marker','.')
%     plot(ha,1+t,Q(ind-1)+(Q(ind)-Q(ind-1))*t,'g+')
%     pause
end