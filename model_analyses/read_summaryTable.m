function [DT,CR,DR,Pc,raw,gm] = read_summaryTable(fname,qs,verbose)
% extract mice data from Kris' summary table (see 'summary_data_table.mat')
% function [DT,CR,DR,Pc,raw] = read_summaryTable(fname,qs,verbose)
% The summary table is a 6-D array, whose dimentions are: mice, trial
% difficulty level (from small to high), trial reward (from small to high),
% trial congruence (incongruent and congruent), outcome variables
% (performance, default-following, raw RT, mean-corrected RT, response and 
% cue side-corrected RT) and trial.

try,fname;catch,fname=[];end
try,qs;catch,qs=0:20:100;end
try,verbose;catch,verbose=0;end

if isempty(fname)
    % fname = 'summary_data_table.mat';
    DT = [];
    CR = [];
    DR = [];
    Pc = [];
    raw = [];
    return
end

% fname = 'summary_data_table.mat';
lo = load(fname); 
data = lo.summary_data_array;

raw.ns = size(data,1); % nb of mice
raw.nt = size(data,6); % nb of trials
raw.idt = 2; % 1:raw RT, 2:mean-corrected RT, 3:response and cue side-corrected RT
maxRT = Inf;%20; % RT threshold (RT>maxRT are set to NaNs!)
removeRate = []; % store rate of RT>maxRT for each mouse

% pre-allocate raw data variables
raw.cr = zeros(raw.ns*raw.nt,2,5,2); % correct/incorrect
raw.dr = zeros(raw.ns*raw.nt,2,5,2); % default/nondefault
raw.dt = zeros(raw.ns*raw.nt,2,5,2,3); % decision time

% pre-allocate mean data variable (per individual)
gm.cr = zeros(raw.ns,2,5,2); % correct/incorrect
gm.dr = zeros(raw.ns,2,5,2); % correct/incorrect
gm.dt = zeros(raw.ns,2,5,2,3); % correct/incorrect

% loop over task conditions
for ic=1:2 % default-incongruent versus default congruent evidence
    for ir=1:2 % reward conditions
        for id = 1:5 % difficulty conditions
            raw.cr(:,3-ic,id,ir) = vec(data(:,id,ir,ic,1,:));
            raw.dr(:,3-ic,id,ir) = vec(data(:,id,ir,ic,2,:));
            gm.cr(:,3-ic,id,ir) = mean(data(:,id,ir,ic,1,:),6,'omitnan');
            gm.dr(:,3-ic,id,ir) = mean(data(:,id,ir,ic,2,:),6,'omitnan');
            for idt=1:3
                tmp = data(:,id,ir,ic,idt+2,:);
                ind0 = find(tmp>maxRT);
                if ~isempty(ind0)
                    tmp(ind0) = NaN;
                    removeRate = [removeRate;length(ind0)/numel(tmp)];
                end
                raw.dt(:,3-ic,id,ir,idt) = vec(tmp);
                gm.dt(:,3-ic,id,ir,idt) = mean(tmp,6,'omitnan');
            end
            tmp = raw.dt(:,3-ic,id,ir,raw.idt);
            inan = find(isnan(tmp));
            raw.cr(inan,3-ic,id,ir) = NaN;
            raw.dr(inan,3-ic,id,ir) = NaN;
        end
    end
end

if ~isempty(removeRate)
    disp(['Warning: removed about ',num2str(mean(removeRate*100),3),'% of data!'])
end

% renormalize decision time
raw.H = max(vec(raw.dt));
raw.dt = raw.dt./raw.H;
gm.dt = gm.dt./raw.H;

% extract RT-quantile averages
ntot = size(raw.dt,1);
Rs = [1,3];
ds = [1:5];

for ir=1:2 % reward conditions
    for id = 1:5 % difficulty conditions
        [DT(:,:,id,ir),CR(:,:,id,ir),DR(:,:,id,ir),Pc(:,:,id,ir),N(:,:,id,ir)] = mdp_getQuantiles(raw.dt(:,:,id,ir,raw.idt),raw.cr(:,:,id,ir),raw.dr(:,:,id,ir),NaN(ntot,2),qs);
        if verbose
            eyeball(DT(:,:,id,ir),CR(:,:,id,ir),DR(:,:,id,ir),Pc(:,:,id,ir),qs,Rs(ir),ds(id),1)
        end
    end
end

if ~verbose
    return
end
cols = 'gr';
tlbs = {'raw','mean-corrected','side-corrected'};
hf = figure;
for it=1:3
    ha = subplot(3,2,1+(it-1)*2,'parent',hf,'nextplot','add');
    nbins = 8;
    for ic=1:2
        out = VBA_plotxy(vec(raw.dt(:,ic,:,:,it)),vec(raw.cr(:,ic,:,:)),nbins,ha,1);
        set(out.he,'color',cols(ic))
    end
    xlabel(ha,'time (secs)')
    ylabel(ha,'P(correct|time)')
    title(ha,['correct response rate (',tlbs{it},')'])
    legend(ha,{'default-congruent evidence','default-incongruent evidence'})
    set(ha,'ylim',[0,1])
    ha = subplot(3,2,2+(it-1)*2,'parent',hf,'nextplot','add');
    for ic=1:2
        out = VBA_plotxy(vec(raw.dt(:,ic,:,:,it)),vec(raw.dr(:,ic,:,:)),nbins,ha,1);
        set(out.he,'color',cols(ic))
    end
    xlabel(ha,'time (secs)')
    ylabel(ha,'P(default|time)')
    title(ha,['default response rate (',tlbs{it},')'])
    legend(ha,{'default-congruent evidence','default-incongruent evidence'})
    set(ha,'ylim',[0,1])
end


function eyeball(DT,CR,DR,Pc,qs,R,d,H)

hf = figure('name',['R=',num2str(R),', d=',num2str(d)]);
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


