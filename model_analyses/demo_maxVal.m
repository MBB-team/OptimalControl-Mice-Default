% demo script for the maximum value under default incentives

% close all force
clear
clc

%% eyeball quality of compact approx.
Nmc = 1e5;
for imc=1:Nmc % lop over Monte-Carlo simulations
    m = randn;
    v = randn.^2;
    R = rand;
    Pc = sig(pi*abs(m)/sqrt(3*v));
    P1 = sig(pi*m/sqrt(3*v));
    P0 = sig(-pi*m/sqrt(3*v));
    V0 = 0.5*R*rand(2,1);
    la = 0.95;
    V1 = (1-la)*V0(1)+la*R*P1;
    V2 = (1-la)*V0(2)+la*R*P0;
    V(1,imc) = max([V1,V2]);
    if (V0(1)>V0(2) && P1>P0) || (V0(1)<V0(2) && P1<P0)
        V(2,imc) = (1-la)*max(V0) + la*R*Pc;
        I(imc) = 1;
    else
        if (1-la)*abs(diff(V0))>la*R*abs(1-2*Pc)
            I(imc) = 2;
            V(2,imc) = (1-la)*max(V0) + la*R*(1-Pc);
        else
            I(imc) = 3;
            V(2,imc) = (1-la)*min(V0) + la*R*Pc;
        end
        V(2,imc) = (1-la)*min(V0) + la*R*Pc; % overrrides if/else cases
    end
end
hf = figure;
ha = axes('parent',hf','nextplot','add');
cols = 'bgr';
for i=1:3
    ind = find(I==i);
    strl{i} = [num2str(length(ind)*100/Nmc),'%'];
    plot(ha,V(1,ind),V(2,ind),'linestyle','none','marker','.','color',cols(i))
end
legend(ha,strl)


%% eyeball value profile at t=T-1
m = -2:1e-3:2; % grid

la = 0.95;
R = 1;
q00 = 0.95; % arbitrary
s2 = 1;
v0 = 1;
k = 1;
nu = 1;

% At time t=T: Q(T)
CT =  k*(1^nu); % C(T)
vT = 1/((1/v0)+(1/s2)); % v(T)
V1 = R*((1-la)*q00+la*sig(pi*m/sqrt(3*vT))) - CT; % V(default)
V0 = R*((1-la)*(1-q00)+la*sig(-pi*m/sqrt(3*vT))) - CT; % V(non-default)
QT = max([V1;V0],[],1); % optimal value
hf = figure;
ha = subplot(2,2,1,'parent',hf,'nextplot','add');
plot(m,V1,'b')
plot(m,V0,'g')
plot(m,QT,'k--')
xlabel(ha,'\mu(T)')
ylabel(ha,'net value')
legend(ha,{'default-compliant','default-overriding','Q(0,\mu(T))'})
title(ha,'at time t=T')

% At time t=T-1: E[Q(T)|mu(T-1)]
vt = 1/((1/v0)+(0.999/s2)); % v(T-1)
pit = (vt+0.999*s2)/vt.^2; % transition precision
EQt = NaN(1,length(m)); % E[Q(T)|mu(T-1)]
for i=1:length(m) % go through the mu(t) grid
    p = exp(-0.5*((m-m(i)).^2).*pit);
    p = p./sum(p);
    EQt(i) = vec(p)'*vec(QT);
end
% At time t=T-1: Q(T-1)
Ct = k*(0.999^nu); % C(T-1)
V1 = R*((1-la)*q00+la*sig(pi*m/sqrt(3*vt))) - Ct; % V(default)
V0 = R*((1-la)*(1-q00)+la*sig(-pi*m/sqrt(3*vt))) - Ct; % V(non-default)
Qt = max([V1;V0],[],1); % optimal value
% Find optimal bounds
icontinue = find(EQt>=QT); % continue to t=T
i0 = [min(icontinue),max(icontinue)]; % bounds in evidence
% 
ha = subplot(2,2,2,'parent',hf,'nextplot','add');
plot(ha,m,EQt,'k')
plot(ha,m,Qt,'k--')
% hp = patch([m(i0(1));m(i0(2));m(i0(2));m(i0(1))],[0;0;R;R],0.8*[1,1,1],'parent',ha);
% set(hp,'edgecolor','none','FaceAlpha',0.25);
hp = patch([m(1);m(i0(1));m(i0(1));m(1)],[-R;-R;R;R],'g','parent',ha);
set(hp,'edgecolor','none','FaceAlpha',0.1);
hp = patch([m(i0(2));m(end);m(end);m(i0(2))],[-R;-R;R;R],'b','parent',ha);
set(hp,'edgecolor','none','FaceAlpha',0.1);
plot(ha,m,EQt,'k')
plot(ha,m,Qt,'k--')
plot(ha,m(EQt==min(EQt))*[1,1],get(ha,'ylim'),'color',0.8*[1,1,1])
plot(ha,m(i0(1)),Qt(i0(1)),'g.','markersize',20)
text(ha,m(i0(1)),Qt(i0(1)),'\omega^-','color','g','VerticalAlignment','cap')
plot(ha,m(i0(2)),Qt(i0(2)),'b.','markersize',20)
text(ha,m(i0(2)),Qt(i0(2)),'\omega^+','color','b','VerticalAlignment','cap')

xlabel(ha,'\mu(T-1)')
ylabel(ha,'net value')
title(ha,'at time t=T-1')
w0 = max(abs(m(i0)));
set(ha,'xlim',2*w0*[-1,1],'ylim',[min(Qt)-0.05,max(EQt)+0.05])
legend(ha,{'E[Q^{\pi}(\mu(T))|\mu(T-1)]','Q(0,\mu(T-1))'})
drawnow;



%% eyeball optimal stopping policy
R = 1; % reward at stake
s2 = 1;%1e-1; % perceptual noise variance
v0 = 1e0; % prior variance
k = 1; % unitary cost of effort
nu = 1;%1/2; % cost power
H = 1; % temporal horizon scaling factor (premultiplies (R/k)^(1/nu))
la = 0.95; % 1-P(default attribution)
q00 = 0.95; % P(reward|default attribution)
T = 1e3;
tic
params = struct('R',R,'s2',s2,'s20',0,'v0',v0,'v00',0,'m0',0,'k',k,'nu',nu,'H',H,'la',la,'q00',q00,'x',0,'x0',0,'dt0',0,'T',T);
[w,mut,EQ,Qt,ts] = get_wMDP_default_fast(params);
toc
tic

[w2,mut,Pt,EQ,Qt,ts2] = get_wMDP_default(R,s2,v0,k,nu,H*(R/k)^(1/nu),la,q00,0);
toc

% eyeball evidence bounds
hf = figure;
ha = subplot(2,2,1,'parent',hf,'nextplot','add');
iel = mean(w(:,T-1)); % indecisive evidence level
w(:,T) = iel;
plot(ha,ts,w(1,:),'b')
plot(ha,ts,w(2,:),'g')
plot(ha,[0,1],iel*[1,1],'--','color',0.8*[1,1,1])
% plot(ha,[H,H]*(R/k)^(1/nu),get(ha,'ylim'),'k--')
% plot(ha,[(R/k)^(1/nu),(R/k)^(1/nu)],get(ha,'ylim'),'b--')
legend(ha,{'\omega^+ (default-compliant)','\omega^- (default-overriding)'})
xlabel(ha,'time (a.u.)')
ylabel(ha,'\omega^{+/-}')
title(ha,'critical evidence thresholds')

ha = subplot(2,2,2,'parent',hf,'nextplot','add');
plot(ha,ts,abs(w(2,:))-abs(w(1,:)),'k')
plot(ha,[H,H]*(R/k)^(1/nu),get(ha,'ylim'),'k--')
plot(ha,[(R/k)^(1/nu),(R/k)^(1/nu)],get(ha,'ylim'),'b--')
xlabel(ha,'time')
ylabel(ha,'|\omega^-| - |\omega^+|')
title(ha,'extra evidence demand')

ha = subplot(2,2,3,'parent',hf,'nextplot','add');
plot(ha,ts2,w2(1,:),'b')
plot(ha,ts2,w2(2,:),'g')
% plot(ha,[H,H]*(R/k)^(1/nu),get(ha,'ylim'),'k--')
% plot(ha,[(R/k)^(1/nu),(R/k)^(1/nu)],get(ha,'ylim'),'b--')
legend(ha,{'\omega^+ (default-compliant)','\omega^- (default-overriding)'})
xlabel(ha,'time')
ylabel(ha,'\omega^{+/-}')
title(ha,'critical evidence thresholds')

ha = subplot(2,2,4,'parent',hf,'nextplot','add');
plot(ha,ts2,abs(w2(2,:))-abs(w2(1,:)),'k')
plot(ha,[H,H]*(R/k)^(1/nu),get(ha,'ylim'),'k--')
% plot(ha,[(R/k)^(1/nu),(R/k)^(1/nu)],get(ha,'ylim'),'b--')
xlabel(ha,'time')
ylabel(ha,'|\omega^-| - |\omega^+|')
title(ha,'extra evidence demand')

%% simulate experiment with multiple (R,d) conditions

xs = fliplr(2:2:10)/10; % 1./[1:5]; % evidence strengths
Rs = [1,3]; % reward at stake


% s2 = 8e-1; % perceptual noise variance
% s20 = 8e-1;
% v0 = 5e-1; % prior variance
% v00 = 1e0;
% k = 0.2; % unitary cost of effort
% R0 = 0.1;
% nu = 2.6; % cost power
% H = 1*(max(R0+Rs)/k)^(1/nu); % temporal horizon
% la = 0.90; % 1-P(default attribution)
% q00 = 0.95; % P(reward|default attribution)
% x = 0.5;
% x0 = 10e-1;
% m0 = 0;
% dt0 = 0;
% T = 1+1e2;

s2 = 1e0; % perceptual noise variance
s20 = 1e0;
v0 = 0e0; % prior variance
v00 = 1e0;
k = 0.1; % unitary cost of effort
R0 = 0;
nu = 2; % cost power
H = 1; % temporal horizon scaling factor (premultiples *(R/k)^(1/nu))
la = 0.95; % 1-P(default attribution)
q00 = 0.95; % P(reward|default attribution)
x = 1e0;
x0 = 0e0;
m0 = 0;
dt0 = 0;
T = 1e2;

params = struct('R0',R0,'s2',s2,'s20',s20,'v0',v0,'v00',v00,'m0',m0,'k',k,'nu',nu,'H',H,'la',la,'q00',q00,'x',x,'x0',x0,'dt0',dt0,'T',T);

% params = mdp_getParams(zeros(14,1),struct('T',T,'Rs',Rs,'xs',xs));

qs = 0:10:100; % percentiles
Nmc = 2e3;
eta = randn(Nmc,T);

DT = zeros(length(qs)-1,2,length(xs),length(Rs));
CR = zeros(length(qs)-1,2,length(xs),length(Rs));
DR = zeros(length(qs)-1,2,length(xs),length(Rs));
Pc = zeros(length(qs)-1,2,length(xs),length(Rs));

% Retain trial-level predictions from the existing Monte-Carlo simulations.
results_sim = params;
results_sim.predictions.raw.dt = NaN(Nmc,2,length(xs),length(Rs));
results_sim.predictions.raw.cr = NaN(Nmc,2,length(xs),length(Rs));
results_sim.predictions.raw.dr = NaN(Nmc,2,length(xs),length(Rs));
results_sim.predictions.raw.pc = NaN(Nmc,2,length(xs),length(Rs));
hf = figure;
ii = 0;
clear w
for ir=1:length(Rs)
    for ix = 1:length(xs)
        p0 = params;
        p0.R = params.R0 + Rs(ir);
        p0.v0 = params.v0.*(xs(ix)) + params.v00;
        p0.s2 = params.s2/(xs(ix)) + params.s20;
        p0.x = params.x*xs(ix) + params.x0;
        [w(:,:,ir,ix),mut,EQ,Qt,ts] = get_wMDP_default_fast(p0);
        [DT(:,:,ix,ir),CR(:,:,ix,ir),DR(:,:,ix,ir),Pc(:,:,ix,ir),raw_sim] = get_MDP_suffStat_fast(p0,w(:,:,ir,ix),eta,qs,1);
        results_sim.predictions.raw.dt(:,:,ix,ir) = raw_sim.dt;
        results_sim.predictions.raw.cr(:,:,ix,ir) = raw_sim.cr;
        results_sim.predictions.raw.dr(:,:,ix,ir) = raw_sim.dr;
        results_sim.predictions.raw.pc(:,:,ix,ir) = raw_sim.pc;
        drawnow
        set(gcf,'name',['R=',num2str(Rs(ir)),', x=',num2str(xs(ix))]);
        ii = ii+1;
        ha = subplot(length(Rs),length(xs),ii,'parent',hf);
        plot(ha,ts,w(:,:,ir,ix)')
        set(ha,'xlim',[0,(p0.R/p0.k)^(1/p0.nu)*H],'ylim',[-8,8]*max(p0.v0.*xs + p0.v00))
        title(ha,['R=',num2str(Rs(ir)),', x=',num2str(xs(ix))])
    end
end
results_sim.predictions.DT = DT;
results_sim.predictions.CR = CR;
results_sim.predictions.DR = DR;
results_sim.predictions.Pc = Pc;
mdp_posteriorChecks(results_sim,qs,Rs,xs);

%{

%% try inversion
[results,out] = mdp_fitMDP(DT,CR,DR,Pc,qs,Rs,xs);
mdp_posteriorChecks(results,qs,Rs,xs);

%% eyeball simulated and estimated parameters
hf = figure;
ha = axes('parent',hf,'nextplot','add');
fns = fieldnames(rmfield(params,'T'));
params0 = mdp_getParams(zeros(14,1),out.options.inG); % prior values
for i=1:length(fns)
    P = getfield(params,fns{i});
    P0 = getfield(params0,fns{i});
    EP = getfield(results,fns{i});
    bar(i,P0,'parent',ha,'facecolor',0.8*[1,1,1],'edgecolor','none')
    bar(i,EP,'parent',ha,'facecolor','r','BarWidth',0.2,'edgecolor','none')
    plot(i,P,'k+','parent',ha)
    
end
set(ha,'xtick',1:length(fns),'xticklabel',fns)
set(ha,'yscale','log')

%}

%{

%% Simulate relationship btw perf and RT interferences across individuals
n = 1e2; % nb of dummy subjects
T = 2e2;
Nmc = 2e3;
qs = 0:10:100;
in = struct('T',T,'qs',qs);
dp = NaN(n,1);
drt = NaN(n,1);
h = waitbar(0,'Simulating dummy subjects..');
for i=1:n
    waitbar(i/n,h)
        P = 0*randn(14,1);
        params = mdp_getParams(P,in);
        params.R = params.R0;
        params.v0 = params.v00;
%         params.H = exp(randn);
        params.nu = exp(randn);
        [w] = get_wMDP_default_fast(params);
        eta = randn(Nmc,T);
        [DT,CR,DR,Pc,raw] = get_MDP_suffStat_fast(params,w,eta,qs,0);
        dp(i) = mean(raw.cr(:,1))-mean(raw.cr(:,2));
        drt(i) = mean(raw.dt(:,2))-mean(raw.dt(:,1));
end
close(h)
%
hf = figure('name','\DeltaP vs \Delta RT');
ha = axes('parent',hf,'nextplot','add');
inc = find(drt>0&dp>0);
VBA_plotxy(drt(inc),dp(inc),8,ha)
set(ha,'xscale','log','yscale','linear')
% inc = find(drt<1);
figure,plot(dp(inc),drt(inc),'k.')

%}

disp('Fitting empirical data...');

%% fit empirical data

fname = 'summary_data_table_allvalid_v3';%'summary_data_table_allvalid';%'summary_data_table_onlyprevalid';%'summary_data_table.mat';
qs = 0:10:100; % percentiles
[DT,CR,DR,Pc,raw,gm] = read_summaryTable(fname,qs,0);

xs = fliplr(2:2:10)/10; % 1./[1:5]; % evidence strengths
Rs = [1,3]/3; % reward at stake
[results,out] = mdp_fitMDP(DT,CR,DR,Pc,qs,Rs,xs);
disp('done.');
in = out.options.inG;
in.Nmc = 1e5;
in.eta = randn(in.Nmc,in.T);
[results.predictions] = mdp_modelPredictions(out.posterior.muPhi,in);
mdp_posteriorChecks(results,qs,Rs,xs,fname);

%% re-plot analysis results
hf = figure('name','analysis summary stats');
sc = vec(1:length(xs));
sc = 0.5+0.5*(sc-min(sc))/(max(sc)-min(sc));
colsG = vec(sc)*[0,1,0];
colsB = vec(sc)*[0,0,1];
orange = [1,2/3,0];
magenta = [255, 20, 147]./256;
colsO = vec(sc)*orange;
colsM = vec(sc)*magenta;
legR = {'low R','high R'};
for ir=1:length(Rs)
    ha = subplot(3,length(Rs),ir,'parent',hf,'nextplot','add');
    ha2 = subplot(3,length(Rs),ir+2,'parent',hf,'nextplot','add');
    ha3 = subplot(3,length(Rs),ir+4,'parent',hf,'nextplot','add');
    for ix=1:length(xs)
        % plot data against model postdiction
        plot(ha,results.predictions.DR(:,1,ix,ir),DR(:,1,ix,ir),'color',colsO(ix,:),'marker','.','linestyle','none')
        plot(ha,results.predictions.DR(:,2,ix,ir),DR(:,2,ix,ir),'color',colsM(ix,:),'marker','.','linestyle','none')
        set(ha,'ylim',[0,1],'xlim',[0,1])
        % plot model prediction
        plot(ha2,results.predictions.DT(:,1,ix,ir),results.predictions.DR(:,1,ix,ir),'color',colsO(ix,:),'marker','.')
        plot(ha2,results.predictions.DT(:,2,ix,ir),results.predictions.DR(:,2,ix,ir),'color',colsM(ix,:),'marker','.')
        % plot data
        plot(ha2,DT(:,1,ix,ir),DR(:,1,ix,ir),'color',colsO(ix,:),'marker','square','linestyle','none')
        plot(ha2,DT(:,2,ix,ir),DR(:,2,ix,ir),'color',colsM(ix,:),'marker','square','linestyle','none')
        set(ha2,'ylim',[0,1],'xlim',[0,max(vec(DT))+0.1])
        % plot optimal MDP bound
        plot(ha3,[0,max(vec(DT))+0.1],[0,0],'k')
        plot(ha3,results.ts(1,:,ir,ix),results.w(1,:,ir,ix),'color',colsB(ix,:))
        plot(ha3,results.ts(1,:,ir,ix),results.w(2,:,ir,ix),'color',colsG(ix,:))
        set(ha3,'xlim',[0,max(vec(DT))+0.1],'ylim',[-0.8,0.8])
    end
    title(ha,legR{ir})
    xlabel(ha,'P(default): model')
    ylabel(ha,'P(default): data')
    ylabel(ha2,'P(default)')
    xlabel(ha2,'time (a.u.)')
    xlabel(ha3,'time (a.u.)')
    ylabel(ha3,'optimal bound (a.u.)')
end

