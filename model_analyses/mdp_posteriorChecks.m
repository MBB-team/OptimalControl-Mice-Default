function mdp_posteriorChecks(results,qs,Rs,xs,fname)
% eyeball summary statistics of model predictions + mice data if provided
% function mdp_posteriorChecks(results,qs,Rs,xs,fname)
% IN:
%   - results: structure with predictions.raw.dt/cr/dr/pc (e.g. mdp_fitMDP output)
%   - qs: the vector of RT quantiles
%   - Rs: reward levels
%   - xs: evidence levels (inversely related to difficulty)
%   - fname: 'summary_data_table.mat'



if nargin < 5
    fname = [];
end
hasData = ~isempty(fname);


if isempty(results) % use prior parameters
    % get model predictions under intensive Monte-Carlo sampling
    Nmc = 1e5;
    T = 1+2e2;
    in = struct('T',T,'qs',qs,'Rs',Rs,'xs',xs,'Nmc',Nmc);
    P = zeros(14,1); % prior parameter values
    in.eta = randn(in.Nmc,T);
    [results.predictions] = mdp_modelPredictions(P,in);
end
if ~isfield(results,'predictions')
    error('mdp_posteriorChecks:MissingPredictions', ...
        'Supply simulated or fitted predictions in results.predictions.raw.');
end
dt = results.predictions.raw.dt;
cr = results.predictions.raw.cr;
dr = results.predictions.raw.dr;
pc = results.predictions.raw.pc;


% extract data summary stats
if hasData
    % fname = 'summary_data_table.mat';
    [~,~,~,~,raw,gm] = read_summaryTable(fname);
        % correct for btw-subject effects
        for i=1:raw.ns
            % correct response rate
            mcr(i) = mean(vec(gm.cr(i,:,:,:)));
            gm.cr(i,:,:,:) = gm.cr(i,:,:,:)-mcr(i);
            % default response rate
            mdr(i) = mean(vec(gm.dr(i,:,:,:)));
            gm.dr(i,:,:,:) = gm.dr(i,:,:,:)-mdr(i);
            % DT
            for idt=1:3
                mdt(i,idt) = mean(vec(gm.dt(i,:,:,:,idt)));
                gm.dt(i,:,:,:,idt) = gm.dt(i,:,:,:,idt)-mdt(i,idt);
            end
        end
        gm.cr = gm.cr + mean(mcr);
        gm.dr = gm.dr + mean(mdr);
        for idt=1:3
            gm.dt(:,:,:,:,idt) = gm.dt(:,:,:,:,idt)+ mean(mdt(:,idt));
        end
else % model-only mode: no empirical observations
    % NaN placeholders keep the shared summary calculations dimensionally valid.
    % All empirical plotting calls are disabled below in this mode.
    raw.cr = NaN(1,2,length(xs),length(Rs));
    raw.dr = NaN(1,2,length(xs),length(Rs));
    raw.dt = NaN(1,2,length(xs),length(Rs),3);
    raw.idt = 1;
    raw.ns = 0;
    gm.cr = raw.cr;
    gm.dr = raw.dr;
    gm.dt = raw.dt;
end
clear mcr mdr mdt
idt = raw.idt;

if hasData
    scf = 1.98/sqrt(raw.ns);
else
    scf = NaN;
end

hf = figure('name','posterior predictive summary stats');

%% raw rates of correct and default responses
ha = subplot(5,5,1,'parent',hf,'nextplot','add');
% plot model prediction
mcr = mean(vec(cr),1,'omitnan'); % mean rate of correct responses
mdr = mean(vec(dr),1,'omitnan'); % mean rate of correct responses
plot(1,mcr,'k.','parent',ha)
plot(2,mdr,'k.','parent',ha)
% plot data
mcr0 = mean(mean(mean(gm.cr,2),3),4); % mean rate of correct responses
mdr0 = mean(mean(mean(gm.dr,2),3),4); % mean rate of correct responses
if hasData
    errorbar(1,mean(mcr0),scf*std(mcr0),'color','k','marker','square','parent',ha)
end
if hasData
    errorbar(2,mean(mdr0),scf*std(mdr0),'color','k','marker','square','parent',ha)
end
plot(ha,[0,3],[0.5,0.5],'k--') % chance level
set(ha,'xtick',[1,2],'xlim',[0,3],'ylim',[0,1],'xticklabel',{'P(correct)','P(default)'})
title(ha,'rates of responses')
clear mcr0 mdr0 mcr mdr


legR = {'low','high'};
legD = {'10:0','9:1','8:2','7:3','6:4'};
% plot performance and default rate as a function of reward
ha = subplot(5,5,2,'parent',hf,'nextplot','add');
for ir=1:length(Rs)
    mcr(ir) = mean(mean(mean(cr(:,:,:,ir),2),3),1); % mean rate of correct responses
    mdr(ir) = mean(mean(mean(dr(:,:,:,ir),2),3),1); % mean rate of correct responses
    mcr0(:,ir) = mean(mean(gm.cr(:,:,:,ir),2),3); % mean rate of correct responses
    mdr0(:,ir) = mean(mean(gm.dr(:,:,:,ir),2),3); % mean rate of correct responses
end
% plot model predictions
plot(ha,1:length(Rs),mcr,'r.','linestyle','-','parent',ha)
plot(ha,1:length(Rs),mdr,'b.','linestyle','-','parent',ha)
% plot data
if hasData
    errorbar(ha,1:length(Rs),mean(mcr0,1),scf*std(mcr0,[],1),'marker','square','color','r','linestyle','--')
end
if hasData
    errorbar(ha,1:length(Rs),mean(mdr0,1),scf*std(mdr0,[],1),'marker','square','color','b','linestyle','--')
end
plot(ha,[0,length(Rs)+1],[0.5,0.5],'k--') % chance level
set(ha,'xtick',1:length(Rs),'xlim',[0,length(Rs)+1],'ylim',[0,1],'xticklabel',legR)
xlabel(ha,'reward')
ylabel(ha,'P(response)')
title(ha,'response rates: rew')
legend(ha,{'P(correct)','P(default)'})
clear mcr0 mcr mdr0 mdr

% plot DT as a function of reward
ha = subplot(5,5,3,'parent',hf,'nextplot','add');
for ir=1:length(Rs)
    mdt(ir) = mean(mean(mean(dt(:,:,:,ir),2),3),1); % mean DT
    mdt0(:,ir) = mean(mean(gm.dt(:,:,:,ir),2),3); % mean DT
end
% plot model predictions
plot(ha,1:length(Rs),mdt,'k.','linestyle','-','parent',ha)
% plot data
if hasData
    errorbar(ha,1:length(Rs),mean(mdt0,1),scf*std(mdt0,[],1),'marker','square','color','k','linestyle','--')
end
set(ha,'xtick',1:length(Rs),'xlim',[0,length(Rs)+1],'xticklabel',legR)
xlabel(ha,'reward')
ylabel(ha,'DT')
title(ha,'DT: rew')
clear mdt0 mdt


% plot performance and default rate as a function of difficulty
ha = subplot(5,5,4,'parent',hf,'nextplot','add');
for ix=1:length(xs)
    mcr(:,ix) = mean(mean(mean(cr(:,:,ix,:),2),4),1); % mean rate of correct responses
    mdr(:,ix) = mean(mean(mean(dr(:,:,ix,:),2),4),1); % mean rate of correct responses
    mcr0(:,ix) = mean(mean(gm.cr(:,:,ix,:),2),4); % mean rate of correct responses
    mdr0(:,ix) = mean(mean(gm.dr(:,:,ix,:),2),4); % mean rate of correct responses
end
% plot model predictions
plot(ha,1:length(xs),mcr,'r.','linestyle','-','parent',ha)
plot(ha,1:length(xs),mdr,'b.','linestyle','-','parent',ha)
% plot data
if hasData
    errorbar(ha,1:length(xs),mean(mcr0,1),scf*std(mcr0,[],1),'marker','square','color','r','linestyle','--')
end
if hasData
    errorbar(ha,1:length(xs),mean(mdr0,1),scf*std(mdr0,[],1),'marker','square','color','b','linestyle','--')
end
plot(ha,[0,length(xs)+1],[0.5,0.5],'k--') % chance level
set(ha,'xtick',1:length(xs),'xlim',[0,length(xs)+1],'ylim',[0,1],'xticklabel',legD)
xlabel(ha,'difficulty')
ylabel(ha,'P(correct)')
title(ha,'performance: diff')
legend(ha,{'P(correct)','P(default)'})
clear mcr0 mcr mdr0 mdr

% plot DT as a function of difficulty
ha = subplot(5,5,5,'parent',hf,'nextplot','add');
for ix=1:length(xs)
    mdt(:,ix) = mean(mean(mean(dt(:,:,ix,:),2),4),1); % mean rate of correct responses
    mdt0(:,ix) = mean(mean(gm.dt(:,:,ix,:),2),4); % mean rate of correct responses
end
% plot model predictions
plot(ha,1:length(xs),mdt,'k.','linestyle','-','parent',ha)
% plot data
if hasData
    errorbar(ha,1:length(xs),mean(mdt0,1),scf*std(mdt0,[],1),'marker','square','color','k','linestyle','--')
end
set(ha,'xtick',1:length(xs),'xlim',[0,length(xs)+1],'xticklabel',legD)
xlabel(ha,'difficulty')
ylabel(ha,'DT')
title(ha,'DT: diff')
clear mdt0 mdt


% % pattern of performance across task conditions
% ha = subplot(5,4,2,'parent',hf,'nextplot','add');
% cols = 'rb';
% mcr0 = [];
% mcr = [];
% for ir=1:length(Rs)
%     for ix=1:length(xs)
%         mcr0(:,ix,ir) = mean(gm.cr(:,:,ix,ir),2); % mean rate of correct responses
%         mcr(ix,ir)= mean(vec(cr(:,:,ix,ir)),1,'omitnan'); % mean rate of correct responses
%     end
% end
% % plot model prediction
% for ir=1:length(Rs)
%     plot(ha,1:5,mcr(:,ir),'marker','.','color',cols(ir))
% end
% % plot data
% for ir=1:length(Rs)
%     errorbar(ha,[1:5]+(-1+2*(ir-1))*0.1,mean(mcr0(:,:,ir),1),scf*std(mcr0(:,:,ir),[],1),'marker','square','color',cols(ir),'linestyle','--')
% end
% plot(ha,[0,length(xs)+1],[0.5,0.5],'k--') % chance level
% set(ha,'xtick',1:length(xs),'xlim',[0,length(xs)+1],'ylim',[0,1])
% xlabel(ha,'difficulty')
% ylabel(ha,'P(correct)')
% title(ha,'performance: rew*diff')
% legend(ha,{'low R','high R'})
% clear mcr0 mcr
% 
% % pattern of default rates across task conditions
% ha = subplot(5,4,3,'parent',hf,'nextplot','add');
% cols = 'rb';
% mdr0 = [];
% mdr = [];
% for ir=1:length(Rs)
%     for ix=1:length(xs)
%         mdr0(:,ix,ir) = mean(gm.dr(:,:,ix,ir),2); % mean rate of correct responses
%         mdr(ix,ir)= mean(vec(dr(:,:,ix,ir)),1,'omitnan'); % mean rate of correct responses
%     end
% end
% % plot model prediction
% for ir=1:length(Rs)
%     plot(ha,mdr(:,ir),'marker','.','color',cols(ir))
% end
% % plot data
% for ir=1:length(Rs)
%     errorbar(ha,[1:5]+(-1+2*(ir-1))*0.1,mean(mdr0(:,:,ir),1),scf*std(mdr0(:,:,ir),[],1),'marker','square','color',cols(ir),'linestyle','--')
% end
% plot(ha,[0,length(xs)+1],[0.5,0.5],'k--') % chance level
% set(ha,'xtick',1:length(xs),'xlim',[0,length(xs)+1],'ylim',[0,1])
% xlabel(ha,'difficulty')
% ylabel(ha,'P(default)')
% title(ha,'Default rate: rew*diff')
% legend(ha,{'low R','high R'})
% clear mdr mdr0
% 
% % pattern of DT acros task conditions
% ha = subplot(5,4,4,'parent',hf,'nextplot','add');
% cols = 'rb';
% mdt0 = [];
% mdt = [];
% for ir=1:length(Rs)
%     for ix=1:length(xs)
%         mdt0(:,ix,ir) = mean(gm.dt(:,:,ix,ir,idt),2); % mean DT
%         mdt(ix,ir) = mean(vec(dt(:,:,ix,ir)),1,'omitnan'); % mean DT
%     end
% end
% % plot model predictions
% for ir=1:length(Rs)
%     plot(ha,mdt(:,ir),'marker','.','color',cols(ir))
% end
% % plot data
% for ir=1:length(Rs)
%     errorbar(ha,[1:5]+(-1+2*(ir-1))*0.1,mean(mdt0(:,:,ir),1),scf*std(mdt0(:,:,ir),[],1),'marker','square','color',cols(ir),'linestyle','--')
% end
% set(ha,'xtick',1:length(xs),'xlim',[0,length(xs)+1])
% xlabel(ha,'difficulty')
% ylabel(ha,'E[DT] (a.u.)')
% title(ha,'DT: rew*diff')
% legend(ha,{'low R','high R'})
% clear mdt mdt0

%% raw inteference effects: rate of correct responses
ha = subplot(5,5,6,'parent',hf,'nextplot','add');
% plot model predictions
mcrc = mean(vec(cr(:,1,:,:)),1,'omitnan'); % mean rate of correct responses: congruent cond
mcri = mean(vec(cr(:,2,:,:)),1,'omitnan'); % mean rate of correct responses: incongruent cond
plot([1,2],[mcrc,mcri],'k.','linestyle','-','parent',ha)
% plot data
mcrc0 = mean(mean(gm.cr(:,1,:,:),3),4); % mean rate of correct responses: congruent cond
mcri0 = mean(mean(gm.cr(:,2,:,:),3),4); % mean rate of correct responses: incongruent cond
tmp = [mcrc0,mcri0];
if hasData
    errorbar([1,2],mean(tmp,1),scf*std(tmp,[],1),'color','k','marker','square','linestyle','--','parent',ha)
end
plot(ha,[0,3],[0.5,0.5],'k--') % chance level
set(ha,'xtick',[1,2],'xlim',[0,3],'ylim',[0,1],'xticklabel',{'congruent','incongruent'})
title(ha,'P(correct): congruent vs incongruent')
clear mcrc mcri mcrc0 mcri0

% raw inteference effects: rate of default responses
ha = subplot(5,5,7,'parent',hf,'nextplot','add');
% plot model predictions
mdrc = mean(vec(dr(:,1,:,:)),1,'omitnan'); % mean rate of correct responses: congruent cond
mdri = mean(vec(dr(:,2,:,:)),1,'omitnan'); % mean rate of correct responses: incongruent cond
plot([1,2],[mdrc,mdri],'k.','linestyle','-','parent',ha)
% plot data
mdrc0 = mean(mean(gm.dr(:,1,:,:),3),4); % mean rate of correct responses: congruent cond
mdri0 = mean(mean(gm.dr(:,2,:,:),3),4); % mean rate of correct responses: incongruent cond
tmp = [mdrc0,mdri0];
if hasData
    errorbar([1,2],mean(tmp,1),scf*std(tmp,[],1),'color','k','marker','square','linestyle','--','parent',ha)
end
plot(ha,[0,3],[0.5,0.5],'k--') % chance level
set(ha,'xtick',[1,2],'xlim',[0,3],'ylim',[0,1],'xticklabel',{'congruent','incongruent'})
title(ha,'P(default): congruent vs incongruent')
clear mdrc mdri mdrc0 mdri0

% raw inteference effects: DT
ha = subplot(5,5,8,'parent',hf,'nextplot','add');
% plot model predictions
mdtc = mean(vec(dt(:,1,:,:)),1,'omitnan'); % mean rate of correct responses: congruent cond
mdti = mean(vec(dt(:,2,:,:)),1,'omitnan'); % mean rate of correct responses: incongruent cond
plot([1,2],[mdtc,mdti],'k.','linestyle','-','parent',ha)
% plot data
mdtc0 = mean(mean(gm.dt(:,1,:,:,idt),3),4); % mean rate of correct responses: congruent cond
mdti0 = mean(mean(gm.dt(:,2,:,:,idt),3),4); % mean rate of correct responses: incongruent cond
tmp = [mdtc0,mdti0];
if hasData
    errorbar([1,2],mean(tmp,1),scf*std(tmp,[],1),'color','k','marker','square','linestyle','--','parent',ha)
end
set(ha,'xtick',[1,2],'xlim',[0,3],'xticklabel',{'congruent','incongruent'})
title(ha,'DT: congruent vs incongruent')
clear mdtc mdti mdtc0 mdti0

% DT: split by correct/wrong
ha = subplot(5,5,9,'parent',hf,'nextplot','add');
cs = [1;0]; % correct or not
mdt0 = [];
mdt = [];
crs0 = vec(raw.cr);
dts0 = vec(raw.dt(:,:,:,:,idt));
crs = vec(cr);
dts = vec(dt);
for ic=1:2
    ind0 = find(crs0==cs(ic));
    mdt0(ic) = mean(dts0(ind0),1,'omitnan'); % mean DT for each response type
    ind = find(crs==cs(ic));
    mdt(ic) = mean(dts(ind),1,'omitnan'); % mean DT for each response type
end
% plot model predictions
plot(mdt,'color','k','marker','.','parent',ha)
% plot data
if hasData
    plot(mdt0,'color','k','marker','square','linestyle','--','parent',ha)
end
set(ha,'xtick',[1,2],'xlim',[0,3],'xticklabel',{'correct','wrong'})
title(ha,'DT: correct vs wrong')
clear mdt mdt0

% DT: split by default/non-default
ha = subplot(5,5,10,'parent',hf,'nextplot','add');
ds = [1;0]; % correct or not
mdt0 = [];
mdt = [];
drs0 = vec(raw.dr);
dts0 = vec(raw.dt(:,:,:,:,idt));
drs = vec(dr);
dts = vec(dt);
for ic=1:2
    ind0 = find(drs0==ds(ic));
    mdt0(ic) = mean(dts0(ind0),1,'omitnan'); % mean DT for each response type
    ind = find(drs==ds(ic));
    mdt(ic) = mean(dts(ind),1,'omitnan'); % mean DT for each response type
end
% plot model predictions
plot(mdt,'color','k','marker','.','parent',ha)
% plot data
if hasData
    plot(mdt0,'color','k','marker','square','linestyle','--','parent',ha)
end
set(ha,'xtick',[1,2],'xlim',[0,3],'xticklabel',{'default','non-default'})
title(ha,'DT: default vs non-default')
clear mdt mdt0

%% interference effects: variability across individuals
ha = subplot(5,5,11,'parent',hf,'nextplot','add');
dp = mean(mean(gm.cr(:,1,:,:),3),4)-mean(mean(gm.cr(:,2,:,:),3),4); % P(correct|c)-P(correct|ic)
drt = mean(mean(gm.dt(:,2,:,:,idt),3),4)-mean(mean(gm.dt(:,1,:,:,idt),3),4); % E(DT|ic)-E(DT|c)
if hasData
    plot(ha,drt,dp,'.','color','k','linestyle','none');
else
    text(ha,0.5,0.5,'Empirical data required','Units','normalized', ...
        'HorizontalAlignment','center');
end
title(ha,'\Delta P vs \Delta RT')
xlabel(ha,'\Delta E[RT]')
ylabel(ha,'\Delta P(correct)')


%% interference effects on perf: effect of difficulty
ha = subplot(5,5,12,'parent',hf,'nextplot','add');
for ix=1:length(xs)
    mcrc0 = mean(gm.cr(:,1,ix,:),4); % mean rate of correct responses: congruent cond
    mcri0 = mean(gm.cr(:,2,ix,:),4); % mean rate of correct responses: incongruent cond
    dmcr0(:,ix) = mcrc0-mcri0;
    mcrc = mean(vec(cr(:,1,ix,:)),1,'omitnan'); % mean rate of correct responses: congruent cond
    mcri = mean(vec(cr(:,2,ix,:)),1,'omitnan'); % mean rate of correct responses: incongruent cond
    dmcr(ix) = mcrc-mcri;
end
% plot model predictions
plot(ha,dmcr,'marker','.','color','k')
% plot data
if hasData
    errorbar(ha,mean(dmcr0),scf*std(dmcr0),'marker','square','linestyle','--','color','k')
end
set(ha,'xtick',[1:length(xs)],'xlim',[0,length(xs)+1],'xticklabel',legD)
title(ha,'P(correct|congruent)-P(correct|incongruent): diff')
xlabel(ha,'difficulty')
ylabel(ha,'\Delta P(correct)')
clear dmcr0 dcmr

% interference effects on perf: effect of reward
ha = subplot(5,5,13,'parent',hf,'nextplot','add');
dmcr0 = [];
dmcr = [];
for ir=1:length(Rs)
    mcrc0 = mean(gm.cr(:,1,:,ir),3); % mean rate of correct responses: congruent cond
    mcri0 = mean(gm.cr(:,2,:,ir),3); % mean rate of correct responses: incongruent cond
    dmcr0(:,ir) = mcrc0-mcri0;
    mcrc = mean(vec(cr(:,1,:,ir)),1,'omitnan'); % mean rate of correct responses: congruent cond
    mcri = mean(vec(cr(:,2,:,ir)),1,'omitnan'); % mean rate of correct responses: incongruent cond
    dmcr(ir) = mcrc-mcri;
end
% plot model predictions
plot(ha,dmcr,'marker','.','color','k')
% plot data
if hasData
    errorbar(ha,mean(dmcr0),scf*std(dmcr0),'marker','square','linestyle','--','color','k')
end
set(ha,'xtick',[1:length(Rs)],'xlim',[0,length(Rs)+1],'xticklabel',legR)
title(ha,'P(correct|congruent)-P(correct|incongruent): rew')
xlabel(ha,'reward')
ylabel(ha,'\Delta P(correct)')
clear dmcr0 dcmr

% inteference effects on DT: effect of difficulty
ha = subplot(5,5,14,'parent',hf,'nextplot','add');
for ix=1:length(xs)
    mdtc0 = mean(gm.dt(:,1,ix,:,idt),4); % mean DT: congruent cond
    mdti0 = mean(gm.dt(:,2,ix,:,idt),4); % mean DT: incongruent cond
    dmdt0(:,ix) = mdti0-mdtc0;
    mdtc = mean(vec(dt(:,1,ix,:)),1,'omitnan'); % mean DT: congruent cond
    mdti = mean(vec(dt(:,2,ix,:)),1,'omitnan'); % mean DT: incongruent cond
    dmdt(ix) = mdti-mdtc;
end
% plot model predictions
plot(ha,dmdt,'marker','.','color','k')
% plot data
if hasData
    errorbar(ha,mean(dmdt0),scf*std(dmdt0),'marker','square','linestyle','--','color','k')
end
set(ha,'xtick',[1:length(xs)],'xlim',[0,length(xs)+1],'xticklabel',legD)
title(ha,'E[DT|incongruent]-E[DT|congruent]: diff')
xlabel(ha,'difficulty')
ylabel(ha,'\Delta E[DT]')
clear dmdt dmdt0

% inteference effects on DT: effect of reward
ha = subplot(5,5,15,'parent',hf,'nextplot','add');
dmdt0 = [];
dmdt = [];
for ir=1:length(Rs)
    mdtc0 = mean(gm.dt(:,1,:,ir,idt),3); % mean DT: congruent cond
    mdti0 = mean(gm.dt(:,2,:,ir,idt),3); % mean DT: incongruent cond
    dmdt0(:,ir) = mdti0-mdtc0;
    mdtc = mean(vec(dt(:,1,:,ir)),1,'omitnan'); % mean DT: congruent cond
    mdti = mean(vec(dt(:,2,:,ir)),1,'omitnan'); % mean DT: incongruent cond
    dmdt(ir) = mdti-mdtc;
end
% plot model predictions
plot(ha,dmdt,'marker','.','color','k')
% plot data
if hasData
    errorbar(ha,mean(dmdt0),scf*std(dmdt0),'marker','square','linestyle','--','color','k')
end
set(ha,'xtick',[1:length(Rs)],'xlim',[0,length(Rs)+1],'xticklabel',legR)
title(ha,'E[DT|incongruent]-E[DT|congruent]: rew')
xlabel(ha,'reward')
ylabel(ha,'\Delta E[DT]')
clear dmdt dmdt0

%% DT: split by correct/wrong, impact of difficulty
ha = subplot(5,5,16,'parent',hf,'nextplot','add');
cs = [1;0]; % correct or not
cols = 'rb';
mdt0 = [];
mdt = [];
for ix=1:length(xs)
    crs0 = vec(raw.cr(:,:,ix,:));
    dts0 = vec(raw.dt(:,:,ix,:,idt));
    crs = vec(cr(:,:,ix,:));
    dts = vec(dt(:,:,ix,:));
    for ic=1:2
        ind0 = find(crs0==cs(ic));
        mdt0(ix,ic) = mean(dts0(ind0),1,'omitnan'); % mean DT for each response type
        ind = find(crs==cs(ic));
        mdt(ix,ic) = mean(dts(ind),1,'omitnan'); % mean DT for each response type
    end
end
% plot model predictions
for ic=1:2
    plot(ha,mdt(:,ic),'marker','.','color',cols(ic))
end
% plot data
for ic=1:2
    if hasData
        plot(ha,mdt0(:,ic),'marker','square','linestyle','--','color',cols(ic))
    end
end
set(ha,'xtick',[1:length(xs)],'xlim',[0,length(xs)+1],'xticklabel',legD)
title(ha,'DT: correct vs wrong: diff.')
xlabel(ha,'difficulty')
ylabel(ha,'E[DT]')
legend(ha,{'correct','wrong'})
clear mdt mdt0

% DT: split by default/nondefault, impact of difficulty
ha = subplot(5,5,17,'parent',hf,'nextplot','add');
mdt0 = [];
mdt = [];
for ix=1:length(xs)
    drs0 = vec(raw.dr(:,:,ix,:));
    dts0 = vec(raw.dt(:,:,ix,:,idt));
    drs = vec(dr(:,:,ix,:));
    dts = vec(dt(:,:,ix,:));
    for ic=1:2
        ind0 = find(drs0==cs(ic));
        mdt0(ix,ic) = mean(dts0(ind0),1,'omitnan'); % mean DT for each response type
        ind = find(drs==cs(ic));
        mdt(ix,ic) = mean(dts(ind),1,'omitnan'); % mean DT for each response type
    end
end
% plot model predictions
for ic=1:2
    plot(ha,mdt(:,ic),'marker','.','color',cols(ic))
end
% plot data
for ic=1:2
    if hasData
        plot(ha,mdt0(:,ic),'marker','square','linestyle','--','color',cols(ic))
    end
end
set(ha,'xtick',[1:length(xs)],'xlim',[0,length(xs)+1],'xticklabel',legD)
title(ha,'DT: default vs non-default: diff.')
xlabel(ha,'difficulty')
ylabel(ha,'E[DT]')
legend(ha,{'default','non-default'})
clear mdt mdt0

% DT: split by correct/wrong, impact of reward
ha = subplot(5,5,18,'parent',hf,'nextplot','add');
cs = [1;0]; % correct or not
lss = {'-','--'};
mdt0 = [];
mdt = [];
for ir=1:length(Rs)
    crs0 = vec(raw.cr(:,:,:,ir));
    dts0 = vec(raw.dt(:,:,:,ir,idt));
    crs = vec(cr(:,:,:,ir));
    dts = vec(dt(:,:,:,ir));
    for ic=1:2
        ind0 = find(crs0==cs(ic));
        mdt0(ir,ic) = mean(dts0(ind0),1,'omitnan'); % mean DT for each response type
        ind = find(crs==cs(ic));
        mdt(ir,ic) = mean(dts(ind),1,'omitnan'); % mean DT for each response type
    end
end
% plot model predictions
for ic=1:2
    plot(ha,mdt(:,ic),'marker','.','color',cols(ic))
end
% plot data
for ic=1:2
    if hasData
        plot(ha,mdt0(:,ic),'marker','square','linestyle','--','color',cols(ic))
    end
end
set(ha,'xtick',[1:length(Rs)],'xlim',[0,length(Rs)+1],'xticklabel',legR)
title(ha,'DT: correct vs wrong: rew.')
xlabel(ha,'reward')
ylabel(ha,'E[DT]')
legend(ha,{'correct','wrong'})
clear mdt mdt0

% DT: split by default/nondefault, impact of reward
ha = subplot(5,5,19,'parent',hf,'nextplot','add');
mdt0 = [];
mdt = [];
for ir=1:length(Rs)
    drs0 = vec(raw.dr(:,:,:,ir));
    dts0 = vec(raw.dt(:,:,:,ir,idt));
    drs = vec(dr(:,:,:,ir));
    dts = vec(dt(:,:,:,ir));
    for ic=1:2
        ind0 = find(drs0==cs(ic));
        mdt0(ir,ic) = mean(dts0(ind0),1,'omitnan'); % mean DT for each response type
        ind = find(drs==cs(ic));
        mdt(ir,ic) = mean(dts(ind),1,'omitnan'); % mean DT for each response type
    end
end
% plot model predictions
for ic=1:2
    plot(ha,mdt(:,ic),'marker','.','color',cols(ic))
end
% plot data
for ic=1:2
    if hasData
        plot(ha,mdt0(:,ic),'marker','square','linestyle','--','color',cols(ic))
    end
end
set(ha,'xtick',[1:length(Rs)],'xlim',[0,length(Rs)+1],'xticklabel',legR)
title(ha,'DT: default vs non-default: rew.')
xlabel(ha,'reward')
ylabel(ha,'E[DT]')
legend(ha,{'default','non-default'})


%% Impact of DT: correct vs default response rate
ha = subplot(5,5,20,'parent',hf,'nextplot','add');
n = 8;
% plot model predictions
out = VBA_plotxy(vec(dt),vec(cr),n,ha,1);
set(out.he,'color','r','marker','.')
out = VBA_plotxy(vec(dt),vec(dr),n,ha,1);
set(out.he,'color','b','marker','.')
% plot data
if hasData
    out = VBA_plotxy(vec(raw.dt(:,:,:,:,idt)),vec(raw.cr),n,ha,1);
    set(out.he,'color','r','marker','square','linestyle','--')
end
if hasData
    out = VBA_plotxy(vec(raw.dt(:,:,:,:,idt)),vec(raw.dr),n,ha,1);
    set(out.he,'color','b','marker','square','linestyle','--')
end
title(ha,'impact of DT: perf and P(default)')
legend(ha,{'P(correct)','P(default)'})
xlabel(ha,'DT')
ylabel(ha,'P(resp.type)')
set(ha,'ylim',[0,1])

% Impact of DT: correct response rate for congruent vs incongruent trials
ha = subplot(5,5,21,'parent',hf,'nextplot','add');
% plot model predictions
out = VBA_plotxy(vec(dt(:,1,:,:)),vec(cr(:,1,:,:)),n,ha,1);
set(out.he,'color',[1,2/3,0]','marker','.')
out = VBA_plotxy(vec(dt(:,2,:,:)),vec(cr(:,2,:,:)),n,ha,1);
set(out.he,'color',[255, 20, 147]./256,'marker','.')
% plot data
if hasData
    out = VBA_plotxy(vec(raw.dt(:,1,:,:,idt)),vec(raw.cr(:,1,:,:)),n,ha,1);
    set(out.he,'color',[1,2/3,0]','marker','square','linestyle','--')
end
if hasData
    out = VBA_plotxy(vec(raw.dt(:,2,:,:,idt)),vec(raw.cr(:,2,:,:)),n,ha,1);
    set(out.he,'color',[255, 20, 147]./256,'marker','square','linestyle','--')
end
title(ha,'impact of DT: P(correct|cond)')
legend(ha,{'P(correct|congruent)','P(correct|incongruent)'})
xlabel(ha,'DT')
ylabel(ha,'P(correct)')
set(ha,'ylim',[0,1])

% Impact of DT: correct vs default response rate (rew and diff controlled)
ha = subplot(5,5,22,'parent',hf,'nextplot','add');
n = 8;
% plot model predictions
out = VBA_plotxy(mycorrectDV(dt),mycorrectDV(cr),n,ha,1);
set(out.he,'color','r','marker','.')
out = VBA_plotxy(mycorrectDV(dt),mycorrectDV(dr),n,ha,1);
set(out.he,'color','b','marker','.')
% plot data
if hasData
    out = VBA_plotxy(mycorrectDV(raw.dt(:,:,:,:,idt)),mycorrectDV(raw.cr),n,ha,1);
    set(out.he,'color','r','marker','square','linestyle','--')
end
if hasData
    out = VBA_plotxy(mycorrectDV(raw.dt(:,:,:,:,idt)),mycorrectDV(raw.dr),n,ha,1);
    set(out.he,'color','b','marker','square','linestyle','--')
end
title(ha,'impact of DT: corrected perf and P(default)')
legend(ha,{'P(correct)','P(default)'})
xlabel(ha,'DT')
ylabel(ha,'P(resp.type)')
set(ha,'ylim',[0,1])

% Impact of DT: correct response rate for congruent vs incongruent trials (rew and diff controlled)
ha = subplot(5,5,23,'parent',hf,'nextplot','add');
% plot model predictions
out = VBA_plotxy(mycorrectDV(dt(:,1,:,:)),mycorrectDV(cr(:,1,:,:)),n,ha,1);
set(out.he,'color',[1,2/3,0]','marker','.')
out = VBA_plotxy(mycorrectDV(dt(:,2,:,:)),mycorrectDV(cr(:,2,:,:)),n,ha,1);
set(out.he,'color',[255, 20, 147]./256,'marker','.')
% plot data
if hasData
    out = VBA_plotxy(mycorrectDV(raw.dt(:,1,:,:,idt)),mycorrectDV(raw.cr(:,1,:,:)),n,ha,1);
    set(out.he,'color',[1,2/3,0]','marker','square','linestyle','--')
end
if hasData
    out = VBA_plotxy(mycorrectDV(raw.dt(:,2,:,:,idt)),mycorrectDV(raw.cr(:,2,:,:)),n,ha,1);
    set(out.he,'color',[255, 20, 147]./256,'marker','square','linestyle','--')
end
title(ha,'impact of DT: corrected P(correct|cond)')
legend(ha,{'P(correct|congruent)','P(correct|incongruent)'})
xlabel(ha,'DT')
ylabel(ha,'P(correct)')
set(ha,'ylim',[0,1])



getSubplots


function CDV = mycorrectDV(DV)
vDV = vec(DV);
ntot = length(vDV);
i0 = find(isnan(vDV));
if isequal(length(i0),ntot)
    CDV = NaN(length(i0),1);
    return
end

vDV(i0) = [];
mDV = nanmean(vDV);
nr = size(DV,4);
nx = size(DV,3);

uX = zeros(size(DV));
ic = 0;
for ir = 1:nr
    for ix = 1:nx
        ic = ic +1;
        uX(:,:,ix,ir) = ic;
    end
end
X = vec(uX);

X0 = zeros(numel(DV),nr*nx);
for ic=1:(nx*nr)
    inds = find(X==ic);
    X0(inds,ic) = 1;
end
X0(i0,:) = [];

b0 = pinv(X0'*X0)*X0'*vDV;
cDV = vDV - X0*b0;
cDV = cDV + mDV;

CDV = NaN(ntot,1);
CDV(setdiff(1:ntot,i0)) = cDV;

