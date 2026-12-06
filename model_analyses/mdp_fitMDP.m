function [results,out] = mdp_fitMDP(DT0,CR0,DR0,Pc0,qs,Rs,xs)

% lo = load('results');
% results = lo.results;

%% run model inversion
Nmc = 2e3;
T = 1+2e2;
eta = randn(Nmc,T);
y = vec([DT0,CR0,DR0,Pc0]);

in = struct('T',T,'eta',eta,'qs',qs,'Rs',Rs,'xs',xs,'Nmc',Nmc);
priors.b_sigma = var(y(~isnan(y)));
priors.SigmaPhi = 1e0*eye(14);
% tmp = vec([ones(size(DT0)),zeros(size(DT0)),zeros(size(DT0)),zeros(size(DT0))]);
% diQ = (1-tmp) + tmp*2;
% priors.iQy{1} = diag(diQ);

M = struct('dim',struct('n_phi',14),'g_fname',@g_mdp_default,'options',struct('inG',in,'priors',priors,'verbose',1));
[posterior,out] = VBA_main(y,M);
out.posterior = posterior;

disp(out);

%% eyeball model inversion

results = mdp_getParams(posterior.muPhi,in);
% in.Nmc = 1e5;
% in.eta = randn(in.Nmc,results.T);
[results.predictions,results.w,results.ts] = mdp_modelPredictions(posterior.muPhi,in);

for ir = 1:length(Rs) % loop through reward conditions
    for ix = 1:length(xs) % loop through diçfficulty conditions
        
        % eyeball inversion results at fixed reward/evidence level
        r0.w = results.w(:,:,ir,ix);
        r0.DT = results.predictions.DT(:,:,ix,ir);
        r0.CR = results.predictions.CR(:,:,ix,ir);
        r0.DR = results.predictions.DR(:,:,ix,ir);
        r0.Pc = results.predictions.Pc(:,:,ix,ir);
        r0.x = xs(ix);
        r0.R = Rs(ir);
        r0.H = (((results.R0+Rs(ir))/results.k)^(1/results.nu))*results.H;
        if isfield(r0,'eyeball'), r0.eyeball = []; end
        r0 = eyeball(results.ts(1,:,ir,ix),r0,qs);
        
        % compare with data
        results.eyeball(ix,ir).ha = r0.eyeball.ha;
        results.eyeball(ix,ir).hf = r0.eyeball.hf;
        
        plot(results.eyeball(ix,ir).ha(3),DT0(:,1,ix,ir),'g','marker','square','linestyle','--')
        plot(results.eyeball(ix,ir).ha(3),DT0(:,2,ix,ir),'r','marker','square','linestyle','--')
        
        plot(results.eyeball(ix,ir).ha(4),DT0(:,1,ix,ir),CR0(:,1,ix,ir),'g','marker','square','linestyle','--')
        plot(results.eyeball(ix,ir).ha(4),DT0(:,2,ix,ir),CR0(:,2,ix,ir),'r','marker','square','linestyle','--')
        
        plot(results.eyeball(ix,ir).ha(5),DT0(:,1,ix,ir),DR0(:,1,ix,ir),'g','marker','square','linestyle','--')
        plot(results.eyeball(ix,ir).ha(5),DT0(:,2,ix,ir),DR0(:,2,ix,ir),'r','marker','square','linestyle','--')
        
        plot(results.eyeball(ix,ir).ha(6),DT0(:,1,ix,ir),Pc0(:,1,ix,ir),'g','marker','square','linestyle','--')
        plot(results.eyeball(ix,ir).ha(6),DT0(:,2,ix,ir),Pc0(:,2,ix,ir),'r','marker','square','linestyle','--')
        
        drawnow
        
    end
end

%% eyeball MDP threshold dynamics
hf = figure('name','MDP threshold dynamics');
sc = vec(1:length(xs));
sc = 0.8*(sc-min(sc))/(max(sc)-min(sc));
cols = diag(sc)*ones(length(xs),3);
for ir=1:length(Rs)
    ha = subplot(2,length(Rs),ir,'parent',hf,'nextplot','add');
    for ic=1:2
        for ix=1:length(xs)
            plot(ha,results.ts(1,:,ir,ix),results.w(ic,:,ir,ix),'color',cols(ix,:))
            legstr{ix} = ['x=',num2str(xs(ix))];
        end
    end
    legend(ha,legstr)
    title(ha,['R=',num2str(Rs(ir))])
    ylabel(ha,'MDP threshold')
    xlabel(ha,'time')
end




function results = eyeball(ts,results,qs)
results.eyeball.hf = figure('name',['R=',num2str(results.R),', x=',num2str(results.x)]);
results.eyeball.ha(1) = subplot(3,2,1,'parent',results.eyeball.hf,'nextplot','add');
plot(results.eyeball.ha(1),ts,results.w(1,:),'g')
plot(results.eyeball.ha(1),ts,results.w(2,:),'r')
plot(results.eyeball.ha(1),[results.H,results.H],get(results.eyeball.ha(1),'ylim'),'k--')
legend(results.eyeball.ha(1),{'\omega^+ (default-congruent)','\omega^- (default-incongruent)'})
xlabel(results.eyeball.ha(1),'time')
ylabel(results.eyeball.ha(1),'\omega^{+/-}')
title(results.eyeball.ha(1),'critical evidence thresholds')

results.eyeball.ha(2) = subplot(3,2,2,'parent',results.eyeball.hf,'nextplot','add');
plot(results.eyeball.ha(2),ts,abs(results.w(2,:))-abs(results.w(1,:)),'k')
plot(results.eyeball.ha(2),[results.H,results.H],get(results.eyeball.ha(2),'ylim'),'k--')
xlabel(results.eyeball.ha(2),'time')
ylabel(results.eyeball.ha(2),'|\omega^-| - |\omega^+|')
title(results.eyeball.ha(2),'extra evidence demand')

results.eyeball.ha(3) = subplot(3,2,3,'parent',results.eyeball.hf,'nextplot','add');
plot(results.eyeball.ha(3),results.DT(:,1),'g','marker','.')
plot(results.eyeball.ha(3),results.DT(:,2),'r','marker','.')
plot(results.eyeball.ha(3),get(results.eyeball.ha(3),'xlim'),[results.H,results.H],'k--')
set(results.eyeball.ha(3),'xtick',1:(length(qs)-1));
xlabel(results.eyeball.ha(3),'decision time quantiles')
ylabel(results.eyeball.ha(3),'E[dt|quantile]')
title(results.eyeball.ha(3),'distribution of decision times')
legend(results.eyeball.ha(3),{'default-congruent evidence','default-incongruent evidence'})


results.eyeball.ha(4) = subplot(3,2,4,'parent',results.eyeball.hf,'nextplot','add');
plot(results.eyeball.ha(4),results.DT(:,1),results.CR(:,1),'g','marker','.')
plot(results.eyeball.ha(4),results.DT(:,2),results.CR(:,2),'r','marker','.')
plot(results.eyeball.ha(4),[results.H,results.H],[0,1],'k--')
set(results.eyeball.ha(4),'ylim',[0,1])
xlabel(results.eyeball.ha(4),'decision time')
ylabel(results.eyeball.ha(4),'P(correct)')
title(results.eyeball.ha(4),'correct response rate')

results.eyeball.ha(5) = subplot(3,2,5,'parent',results.eyeball.hf,'nextplot','add');
plot(results.eyeball.ha(5),results.DT(:,1),results.DR(:,1),'g','marker','.')
plot(results.eyeball.ha(5),results.DT(:,2),results.DR(:,2),'r','marker','.')
plot(results.eyeball.ha(5),[results.H,results.H],[0,1],'k--')
set(results.eyeball.ha(5),'ylim',[0,1])
xlabel(results.eyeball.ha(5),'decision time')
ylabel(results.eyeball.ha(5),'P(default)')
title(results.eyeball.ha(5),'default response rate')

results.eyeball.ha(6) = subplot(3,2,6,'parent',results.eyeball.hf,'nextplot','add');
plot(results.eyeball.ha(6),results.DT(:,1),results.Pc(:,1),'g','marker','.')
plot(results.eyeball.ha(6),results.DT(:,2),results.Pc(:,2),'r','marker','.')
plot(results.eyeball.ha(6),[results.H,results.H],[0,1],'k--')
set(results.eyeball.ha(6),'ylim',[0,1])
xlabel(results.eyeball.ha(6),'decision time')
ylabel(results.eyeball.ha(6),'confidence')
title(results.eyeball.ha(6),'reported confidence')

getSubplots


