function [w,mut,Pt,EQ,Qt,ts] = get_wMDP_default(R,s2,v0,k,nu,H,la,q00,interpFlag)
% Derive MDP-optimal stopping rule with default preferences
% function [w,dmut,Pt] = get_wMDP_default(R,s2,k,nu,v0,T,la,q00,interpFlag)
% This function derives the optimal threshold w(t) for the discounted
% benefit of effort investment, given parameters that control decision
% confidence and effort cost.
% IN:
%   - R: decision importance
%   - s2: noise variance
%   - v0: prior variance
%   - k: unitary effort cost
%   - nu: power of effort cost function
%   - H: temporal horizon
%   - la: P(default attribution)
%   - q00: P(reward|default attribution)
%   - interpFlag: 
% OUT:
%   - w: 2xT vector of signed evidence thresholds
%   - mut: signed evidence grid (for Pt)
%   - Pt: transition matrix


try,interpFlag;catch,interpFlag=0;end

% Evaluate time-dependent quantities
T = 1+1e2; % nb of time samples
ts = linspace(0,H,T); % temporal grid (up until TH)
s2 = T*s2./H; % amount of information per unit of time
% vt = 1./((1/v0)+ts./s2); % posterior variance
vt = 1./((1/v0)+[0:T]./s2); % posterior variance
Ct = k*(ts.^nu); % cost of processing

% Stationary transition matrix: P(dmu(t)|dmu(t-1))
maxmu = 8*sqrt(v0); % bound = 4 standard deviations
n = 4e2+1; % nb of grid points for mu(t)
mut = linspace(-maxmu,maxmu,n)';
Pt = zeros(n,n,T-1);
% tmp = mut'.^2 - 2*mut*(mut') + mut.^2;
tmp = exp(-0.5*(mut'.^2 - 2*mut*(mut') + mut.^2));
for t=1:T-1
    iV = (vt(t)+s2)./(vt(t).^2); % transition precision
    Pt(:,:,t) = tmp.^(iV);
    Pt(:,:,t) = Pt(:,:,t)./sum(Pt(:,:,t),2);
end

% initialize oMCD variables
w = NaN(2,T); % discounted benefit threshold
EQ = NaN(length(mut),T-1); % expected optimal discounted benefit
Qt = NaN(length(mut),T); % expected optimal discounted benefit

% Temporal horizon: t=T
V1 = (1-la)*q00+la*myP(mut,vt(T)); % value of complying with the default
V0 = (1-la)*(1-q00)+la*myP(-mut,vt(T)); % value of overriding the default
Qt(:,T) = R*max([V1,V0],[],2) - Ct(T); % optimal net benefit
EQ(:,T-1) = Pt(:,:,T-1)*Qt(:,T); % E[Q(T)|mu(T-1)]

% discounted benefits' threshold: backward induction
if interpFlag
    n2 = 1e5+1; % extended nb of grid points for mu(t)
    mut2 = linspace(-maxmu,maxmu,n2)';
end
for t=1:T-1 % loop through decision times (backward)
    % evaluate discounted benefit of stopping now
    V1 = (1-la)*q00+la*myP(mut,vt(T-t));
    V0 = (1-la)*(1-q00)+la*myP(-mut,vt(T-t));
    Qt(:,T-t) = R*max([V1,V0],[],2) - Ct(T-t); % optimal net benefit of stopping now
    % find critical point, i.e. dmu(t) such that Q(dmu(t)) = E[Q(dmu(t+1))|dmu(t)]
    if interpFlag
        tmp = interp1(mut,[Qt(:,T-t),EQ(:,T-t)],mut2);
        icontinue = find(tmp(:,1)<=tmp(:,2));
        iu_n = min(icontinue); % default-incongruent threshold
        iu_p = max(icontinue); % default-congruent threshold
        if ~isempty(icontinue) % if the crossing happens whithin the mu grid
            w(2,T-t) = myMU(iu_n,tmp(:,1),tmp(:,2),mut2); % default-congruent threshold
            w(1,T-t) = myMU(iu_p+1,tmp(:,1),tmp(:,2),mut2); % default-incongruent threshold
        end
    else
        icontinue = find(Qt(:,T-t)<=EQ(:,T-t));
        iu_n = min(icontinue); % default-incongruent threshold
        iu_p = max(icontinue); % default-congruent threshold
        if ~isempty(icontinue) % if the crossing happens whithin the mu grid
            w(2,T-t) = myMU(iu_n,Qt(:,T-t),EQ(:,T-t),mut); % default-congruent threshold
            w(1,T-t) = myMU(iu_p+1,Qt(:,T-t),EQ(:,T-t),mut); % default-incongruent threshold
        end
    end
    if T-t-1>0  % Bellman recurrence equation
        EQ(:,T-t-1) = Pt(:,:,T-t-1)*max([Qt(:,T-t),EQ(:,T-t)],[],2);
    end
end


function [P01] = myP(m,v)
P01 = sig(pi*m./sqrt(3*v));

function mu = myMU(ind,Q,EQ,mus)
% linear approx to the crossing threshold
if ind == 1
    mu = mus(1);
elseif ind >= length(mus)
    mu = mus(end);
else
    t = (Q(ind-1)-EQ(ind-1))./((EQ(ind)-EQ(ind-1))-(Q(ind)-Q(ind-1)));
%     keyboard
    mu = t*mus(ind) + (1-t)*mus(ind-1);
%     hf = figure;
%     ha = axes('parent',hf,'nextplot','add');
%     plot(ha,EQ(ind-1:ind),'k','marker','.')
%     plot(ha,Q(ind-1:ind),'r','marker','.')
%     plot(ha,1+t,Q(ind-1)+(Q(ind)-Q(ind-1))*t,'g+')
%     pause
end