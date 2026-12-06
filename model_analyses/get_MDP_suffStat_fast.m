function [DT,CR,DR,Pc,raw] = get_MDP_suffStat_fast(params,w,eta,qs,verbose)
% Quantiles of outcome variables for both
% function [DT,CR,DR,Pc] = get_MDP_suffStat(params,w,eta,qs,verbose)
% This function derives the quantiles of decision times, correct and
% default resp. rates, and reported confidence levels under MDP-optimal
% stopping rule.
% IN:
%   - params: a structure with the following fields:
%       .s2: noise variance (NB: s2 is normalized!!!)
%   	.v0: prior variance
%   	.H: temporal horizon scaling factor (premultiplies (R/k)^(1/nu))
%       .x: magnitude of the perceptual signal
%   - w: MDP-optimal evidence thresholds
%   - eta: matrix of pseudo-random noise
%   - qs: quantiles
%   - verbose: a binary flag for eyeballing simulation results
% OUT:
%   - DT: mean decision time for each decision time quantile
%   - CR: correct response rate for each quantile
%   - DR: default response rate for each quantile
%   - Pc: mean reported confidence level for each quantile

try,verbose;catch,verbose=1;end

T = size(w,2); % nb of time samples
Nmc = size(eta,1); % nb of Monte-Carlo samples
H = ((params.R/params.k)^(1/params.nu))*params.H; % tmeporal horizon
ts = linspace(0,H,T); % temporal grid (up until horizon H)
s2 = T*params.s2./H; % to keep the amount of information per time bin constant
vt = 1./((1/params.v0)+[1:T]./s2); % posterior variance

maxT = min(find(isnan(sum(w,1)))); % effective temporal horizon

% simulate decision process
m = zeros(Nmc,T,2); % posterior mean dynamics
dt = NaN(Nmc,2); % decision times
cr = NaN(Nmc,2); % binary correctness outcome (1 vs 0)
dr = NaN(Nmc,2); % vdefault compliance outcome (1 vs 0)
pc = NaN(Nmc,2); % reported confidence (on the [0,1] range)

% derive posterior mean sample paths from noisy signal samples
flag = [1;-1]; % for default-congruent and default-incongruent evidence
eta = eta.*sqrt(s2); % perceptual noise
for i=1:2 % default-congruent versus default-incongruent evidence
    csy = cumsum(flag(i)*params.x+eta,2); % cumulative sum of perceptual noise
    m(:,:,i) = bsxfun(@times,vt,(params.m0/params.v0+csy./s2)); % posterior mean
end

% find threshold-crossing indices
funs = {@ge,@le}; % greater than, lower than :)
dummyWs = [-Inf;Inf]; % by convention
inds = zeros(Nmc,2,2); % threshold crossing indices
for j=1:2 % upper versus lower threshold crossings
    w(j,isnan(w(j,:))) = dummyWs(j); % effective temporal horizon
    tmp = bsxfun(funs{j},m,w(j,:));
    tmp = cummax(tmp,2);
    inds(:,j,:) = size(tmp,2) + 1 - sum(tmp,2);
end

% obtain sample-by-sample outcome variables
for i=1:2 % default-congruent versus default-incongruent evidence
    % upper threshold has been reached first
    ip = find(inds(:,1,i)<inds(:,2,i)); % corresponding sample indices
    dt(ip,i) = ts(inds(ip,1,i));
    cr(ip,i) = (sign(flag(i))+1)/2;
    dr(ip,i) = 1;
    tmp = sub2ind(size(m),ip,inds(ip,1,i),i*ones(length(ip),1));
    pc(ip,i) = myP(m(tmp),vt(inds(ip,1,i))');
    % lower threshold has been reached first
    in = find(inds(:,1,i)>inds(:,2,i));  % corresponding sample indices
    dt(in,i) = ts(inds(in,2,i));
    cr(in,i) = (-sign(flag(i))+1)/2;
    dr(in,i) = 0;
    tmp = sub2ind(size(m),in,inds(in,2,i),i*ones(length(in),1));
    pc(in,i) = myP(-m(tmp),vt(inds(in,2,i))');
    % effective temporal horizon has been reached
    i0 = setdiff((1:Nmc)',[ip;in]);
    dt(i0,i) = ts(maxT);
    cr(i0,i) = 0.5;
    dr(i0,i) = 0.5;
    pc(i0,i) = 0.5;
    
%     cr(i0,i) = (sign(flag(i))+1)/2;
%     dr(i0,i) = 1;
%     pc(i0,i) = 0.5;    
    
%     iu = find(m(i0,maxT,i)>0);
%     cr(i0(iu),i) = (sign(flag(i))+1)/2;
%     dr(i0(iu),i) = 1;
%     pc(i0(iu),i) = myP(m(i0(iu),maxT,i),vt(maxT));
%     il = find(m(i0,maxT,i)<0);
%     cr(i0(il),i) = (-sign(flag(i))+1)/2;
%     dr(i0(il),i) = 0;
%     pc(i0(il),i) = myP(-m(i0(il),maxT,i),vt(maxT));
end
dt = dt + params.dt0; % add non-decision time

% extract decision time quantiles and conditional outcomes
[DT,CR,DR,Pc,N] = mdp_getQuantiles(dt,cr,dr,pc,qs);

 % wrap-up Monte-Carlo simulation output
raw = struct('dt',dt,'cr',cr,'dr',dr,'pc',pc,'m',m);

if verbose % eyeball outcomes
    
    hf = figure;
    ha = subplot(2,2,1,'parent',hf,'nextplot','add');
    plot(ha,DT(:,1),'g','marker','.')
    plot(ha,DT(:,2),'r','marker','.')
    plot(ha,get(ha,'xlim'),[H,H],'k--')
    set(ha,'xtick',1:(length(qs)-1));
    xlabel(ha,'decision time quantiles')
    ylabel(ha,'E[dt|quantile]')
    title(ha,'distribution of decision times')
    legend(ha,{'default-congruent evidence','default-incongruent evidence'})
    
    
    ha = subplot(2,2,2,'parent',hf,'nextplot','add');
    plot(ha,DT(:,1),CR(:,1),'g','marker','.')
    plot(ha,DT(:,2),CR(:,2),'r','marker','.')
    plot(ha,[H,H],[0,1],'k--')
    set(ha,'ylim',[0,1])
    xlabel(ha,'decision time')
    ylabel(ha,'P(correct)')
    title(ha,'correct response rate')
    
    ha = subplot(2,2,3,'parent',hf,'nextplot','add');
    plot(ha,DT(:,1),DR(:,1),'g','marker','.')
    plot(ha,DT(:,2),DR(:,2),'r','marker','.')
    plot(ha,[H,H],[0,1],'k--')
    set(ha,'ylim',[0,1])
    xlabel(ha,'decision time')
    ylabel(ha,'P(default)')
    title(ha,'default response rate')
    
    ha = subplot(2,2,4,'parent',hf,'nextplot','add');
    plot(ha,DT(:,1),Pc(:,1),'g','marker','.')
    plot(ha,DT(:,2),Pc(:,2),'r','marker','.')
    plot(ha,[H,H],[0,1],'k--')
    set(ha,'ylim',[0,1])
    xlabel(ha,'decision time')
    ylabel(ha,'confidence')
    title(ha,'reported confidence')
    
end

function [P01] = myP(m,v)
% P(complying with the default yields reward)
% tmp = bsxfun(@times,m,1./sqrt(3.*v));
% P01 = sig(pi*tmp);
P01 = sig(pi*m./sqrt(3*v));

function dt = myDT(ind,w,m,ts)
% linear approx to the crossing threshold time
if ind == 1
    dt = ts(1);
else
    t = (w(ind-1)-m(:,ind-1))./((m(:,ind)-m(:,ind-1))-(w(ind)-w(ind-1)));
    dt = t*ts(ind+1) + (1-t)*ts(ind);
%     hf = figure;
%     ha = axes('parent',hf,'nextplot','add');
%     plot(ha,m(ind-1:ind),'k','marker','.')
%     plot(ha,w(ind-1:ind),'r','marker','.')
%     plot(ha,1+t,w(ind-1)+(w(ind)-w(ind-1))*t,'g+')
%     pause
end


