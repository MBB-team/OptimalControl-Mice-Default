function handles = VBA_displayRecovery(results)
% display results from VBA recovery analysis [see VBA_recovery.m]
% handles = VBA_displayRecovery(results)
% IN:
%   - results: output structure from VBA_recovery.m
% OUT:
%   - handles: structure containing the handles of the created graphical
%   objects.

% intialize figure data
ud.results = results;

% create summary string
str{1} = sprintf(['Date: ',datestr(results.date)]);
str{2} = sprintf(['Number of MC simulations: ',num2str(results.in.Nmc)]);
str{3} = sprintf(['Dimensions of the model:','\n ',...
    '    - data: p=',num2str(results.in.dim.p),'\n ',...
    '    - time samples: t=',num2str(results.in.dim.n_t),'\n ',...
    '    - hidden states: n=',num2str(results.in.dim.n),'\n ',...
    '    - evolution parameters: n_theta=',num2str(results.in.dim.n_theta),'\n ',...
    '    - observation parameters: n_phi=',num2str(results.in.dim.n_phi)]);
if results.in.options.binomial
    tmp = ' (binomial data)';
else
    tmp = [];
end
if results.in.dim.n >= 1
    if isinf(results.in.options.priors.a_alpha) && isequal(results.in.options.priors.b_alpha,0)
        str{4} = sprintf(['This was a deterministic dynamical system']);
    else
        str{4} = sprintf(['This was a stochastic dynamical system']);
    end
    if isa(results.in.g_fname,'function_handle')
        gfn = func2str(results.in.g_fname);
    else
        gfn = results.in.g_fname;
    end
    if isa(results.in.f_fname,'function_handle')
        ffn = func2str(results.in.f_fname);
    else
        ffn = results.in.f_fname;
    end
    str{4} = sprintf([str{4},'\n ',...
        '    - observation function: ',gfn,tmp,'\n ',...
        '    - evolution function: ',ffn]);
else
    str{4} = ['The model was static (no hidden states)','\n '];
    if isa(results.in.g_fname,'function_handle')
        gfn = func2str(results.in.g_fname);
    else
        gfn = results.in.g_fname;
    end
    str{4} = sprintf([str{4},'    - observation function: ',gfn,tmp]);
end
VBA_disp(str)

% create graphical objects
pos0 = get(0,'screenSize');
pos = [0.21*pos0(3),0.15*pos0(4),0.3*pos0(3),0.8*pos0(4)];
handles.hf = figure('color',[1 1 1],'position',pos,'menubar','none','name','Parameter recovery analysis');
handles.ha(1) = axes('parent',handles.hf,'nextplot','add','position',[0.1,0.4,0.6,0.3]);
handles.ha(2) = axes('parent',handles.hf,'nextplot','add','position',[0.75,0.4,0.2,0.3]);
handles.ha(3) = axes('parent',handles.hf,'nextplot','add','position',[0.15,0.15,0.7,0.15]);
handles.hb(1) = uicontrol('parent',handles.hf,'style','slider','units','normalized','position',[0.1,0.05,0.8,0.03],'callback',@doReg,'max',0.99,'min',0);
handles.ht(1) = uicontrol('parent',handles.hf,'style','text','units','normalized','position',[0.1,0.02,0.8,0.02],'string','no R2 threshold (all Monte-Carlo simulations)','backgroundcolor',[1,1,1]);
handles.ht(2) = uicontrol('parent',handles.hf,'style','text','units','normalized','position',[0.1,0.75,0.8,0.25],'string',str,'HorizontalAlignment','left','backgroundcolor',[1,1,1]);

% store relevant results
ud.handles = handles;
set(handles.hf,'userdata',ud);
% call display code
updateDisplay(handles.hf);



function [] = doReg(i1,i2)
ud = get(get(i1,'parent'),'userdata');
tR2 = get(i1,'value');
indMC = find(ud.results.raw.R2>=tR2);
if length(indMC)< size(ud.results.raw.Y,2)
    str = ['Warning: not enough MC simulations for  R2 threshold = ',num2str(tR2,2),'!'];
    disp(str)
    try
        tR2 = ud.results.reg.tR2;
    catch
        tR2 = 0;
    end
    set(i1,'value',tR2)
    return
end
ud.results.reg.tR2 = tR2;
ud.results.reg.indMC = indMC;
ud.results = regressXY(ud.results);
set(ud.handles.hf,'userdata',ud);
set(ud.handles.hf,'userdata',ud);
updateDisplay(ud.handles.hf);
p = 100*length(ud.results.reg.indMC)/size(ud.results.raw.X,1);
set(ud.handles.ht(1),'string',['R2 threshold = ',num2str(ud.results.reg.tR2,2),' (',num2str(p,3),'% of Monte-Carlo simulations)']);


function results = regressXY(results)
Y = results.raw.Y(results.reg.indMC,:);
X = results.raw.X(results.reg.indMC,:);
iok = results.raw.iok;
zY = zscore(Y);
% perform regression
zX = zscore(X);
[pv,stat,df,all] = GLM_contrast(zX,zY(:,iok),eye(size(zX,2)),'F',1,[],cellstr(num2str(vec(iok))));
try
    p = 100*length(results.reg.indMC)/size(results.raw.X,1);
    namestr = ['Parameter recovery analysis: R2 threshold = ',num2str(results.reg.tR2,2)];
catch
    namestr = ['Parameter recovery analysis: no threshold on R2'];
end
set(all.handles.hf,'name',namestr);
if isequal(iok,vec(1:size(Y,2)))
    b = all.b;
    pv = all.pv;
else
    b = NaN(size(Y,2),size(Y,2));
    pv = NaN(size(Y,2),size(Y,2));
    b(:,iok) = all.b;
    pv(:,iok) = all.pv;
end
% correct for multiple comparisons
s = pv<(0.05./(length(iok)*size(zX,2)));
% collect explained variance
R = NaN(size(zY,2),1);
for i=1:length(iok)
    yhat = zX*b(:,iok(i));
    R(iok(i)) = 1 - sum((zY(:,iok(i))-yhat).^2)./(size(zY,1)-1);
end
% store results
results.reg.b = b;
results.reg.pv = pv;
results.reg.s = s;
results.reg.R = R;



function [tick,ltick,ticklabel] = getTicks(dim)
tick = 0;
ltick = [];
ticklabel = cell(0,0);
if dim.n_phi > 0
    ltick = [ltick,tick(end)+dim.n_phi/2];
    tick = [tick,dim.n_phi];
    ticklabel{end+1} = 'phi';
end
if dim.n_theta > 0
    ltick = [ltick,tick(end)+dim.n_theta/2];
    tick = [tick,tick(end)+dim.n_theta];
    ticklabel{end+1} = 'theta';
end
if dim.n > 0 %&& out.options.updateX0
    ltick = [ltick,tick(end)+dim.n/2];
    tick = [tick,tick(end)+dim.n];
    ticklabel{end+1} = 'x0';
end
tick = tick +0.5;
tick = tick(2:end-1);
ltick = ltick + 0.5;


function updateDisplay(hf)

ud = get(hf,'userdata');
Y = ud.results.raw.Y;
X = ud.results.raw.X;
iok = ud.results.raw.iok;
b = ud.results.reg.b;
pv = ud.results.reg.pv;
s = ud.results.reg.s;
R = ud.results.reg.R;
dim = ud.results.in.dim;
ha = ud.handles.ha;
try
    tR2 = ud.results.reg.tR2;
catch
    tR2 = 0;
end

cla(ha(1))
imagesc(b','parent',ha(1))
axis(ha(1),'tight')
set(ha(1),'clim',[-1,1])
colorbar('peer',ha(1))
xlabel(ha(1),'simulated params')
ylabel(ha(1),'estimated params')
title(ha(1),'normalized REG coeff')
for i=1:size(Y,2)
    for j=1:size(Y,2)
        if ~isnan(pv(i,j))
            if s(i,j)
                plot(ha(1),i,j,'ko')
            end
        end
    end
end
[tick,ltick,ticklabel] = getTicks(dim);
set(ha(1),'xtick',ltick,'ytick',ltick,'xticklabel',ticklabel,'yticklabel',ticklabel,'box','off');
try % matlab version
    set(ha(1),'YTickLabelRotation',90);
end
for i=1:length(tick)
    plot(ha(1),[0.5 size(Y,2)+0.5],[tick(i) tick(i)],'color',[1 1 1])
    plot(ha(1),[tick(i) tick(i)],[0.5 size(Y,2)+0.5],'color',[1 1 1])
end
grid(ha(1),'off')

% plot total explained variance
cla(ha(2))
for i=1:length(iok)
    plot(ha(2),[0,R(iok(i))],[iok(i),iok(i)],'r')
    plot(ha(2),R(iok(i)),iok(i),'ro')
end
set(ha(2),'ylim',[0,size(X,2)]+0.5,'xlim',[0,1],'xtick',[0,1],'xticklabel',{'0%','100%'},'ytick',[],'XAxisLocation','top')
title(ha(2),'explained VAR')

% plot model fit accuracy distribution
cla(ha(3))
centers = [0:5e-2:1];
[nr,xr] = hist(ud.results.raw.R2,centers);
pr = 100*nr/sum(nr);
bar(xr,pr,'facecolor',0.8*[1 1 1],'parent',ha(3))
plot(ha(3),[tR2,tR2],get(ha(3),'ylim'),'r--');
xlabel(ha(3),'model fit accuracy (R2)')
ylabel(ha(3),'%age of MC simulations')
set(ha(3),'xlim',[-1e-2,1+1e-2])


