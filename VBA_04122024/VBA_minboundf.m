function [Xmin,out] = VBA_minboundf(funh,inF,n,options)
% numerical minimization of cost function on bounded domain
% function [Xmin] = VBA_minboundf(funh,inF,n,options)
% Let X and funh(X) be a ND-vector and a scalar function of X,
% respectively. In what follows, we refer to funh as the "cost function",
% which has to conform to the following i/o constraint:
% cx = funh(x,inF)
% where x is the optimization-relevant argument of the cost function and
% inF is some additional (optional) input argument.
% VBA_minboundf will find the global minimizer of funh, over some
% prespecified ND cubic domain. The minimization is a two-steps process:
% (i) evaluate the cost function on a bounded ND domain, and (ii) use a
% modified Gauss-Newton procedure to finesse the global minimizer position
% on the domain. Note: the Gauss-Newton procedure relies upon a smart
% wrapper of the cost function, which inserts range constraints on the
% state space! 
% IN:
%   - funh: handle of the cost function to be minimized
%   - P: vector of parameters
%   - n: dimension of the state vector
%   - options: structure containing the following subfields:
%       .np: number of point per X dimension (default such that grid:1e4 in total)
%       .lb: ND vector of lower bounds for the cubic ND domain (default=0)
%       .ub: ND vector of upper bounds for the cubic ND domain (default=1)
%       .skipStep1: flag for skipping step 1 (default=0)
%       .Xmin0: initial minimizer for step 2 if step 1 is skipped
%       .maxIter: max number of iterations (default=1)
%       .tolX: minimum relative change in X (default=1e-4)
%       .eyeball: visual check of the 2-steps optimization procedure
% OUT:
%   - Xmin: minimizer (nX1 state vector)
%   - out: structure with the following subfields:
%       .Xmin0: minimizer found on the ND grid (at step 1)
%       .itGN: number of Gauss-Newton iterations
%       .clocks: computation times (in sec) for step 1 and 2


%% check options
try np = options.np; catch, np = round(exp(log(1e4)/n)); end % number of points per dimension
try lb = vec(options.lb); catch, lb = zeros(n,1); end % upper bounds on X
try ub = vec(options.ub); catch, ub = ones(n,1); end % upper bounds on X
try skipStep1 = options.skipStep1; catch, skipStep1 = 0; end % upper bounds on X
try options.Xmin0; catch, options.Xmin0 = 0.5*(lb+ub); end % optional initial minimizer
try maxIter = options.maxIter; catch, maxIter = 100; end % max number of iterations
try tolX = options.tolX; catch, tolX = 1e-2; end % min relative change in X
try eyeball = options.eyeball; catch, eyeball = 0; end % eyeball optimization results
try
    feval(funh,[lb';ub'],inF);
catch
    disp('Error: VBA_minboundf: cannot evaluate cost function on the domain''s bounds!')
    Xmin = NaN(n,1);
    out = [];
    return
end

%% step 1: ND grid search
t0 = tic;
if ~skipStep1 && ~isequal(lb,ub)
    % construct grid
    X = NaN(np,n);
    dx = NaN(n,1);
    strO = '[';
    strI = '=ndgrid(';
    strR = 'vfx = reshape(FX,';
    for i=1:n
        dx(i) = (ub(i)-lb(i))./(np-1);
        X(:,i) = lb(i):dx(i):ub(i);
        strO = [strO,'X',num2str(i),','];
        strI = [strI,'X(:,',num2str(i),'),'];
        strR = [strR,'np,'];
    end
    strO = [strO(1:end-1),']'];
    strI = [strI(1:end-1),');'];
    strR = [strR(1:end-1),');'];
    eval([strO,strI]);
    bigX = NaN(np^n,n);
    for i=1:n
        eval(['bigX(:,',num2str(i),')=vec(X',num2str(i),');'])
    end
    % evaluate function on the grid
    FX = feval(funh,bigX',inF);
    % find minimum on the grid
    [minF,Imin] = min(FX);
    Xmin0 = bigX(Imin,:)';
else
    if skipStep1
        Xmin0 = options.Xmin0;
    else
        Xmin0 = 0.5*(lb+ub); % domain's center of mass
    end
end
out.Xmin0 = Xmin0;
out.clocks(1) = toc(t0);


%% step 2: finesse minimum search with Gauss-Newton scheme
t0 = tic;
for i=1:n % first deal with domain bounds
    if Xmin0(i)==lb(i)
        Xmin0(i) = lb(i) + dx(i);
    elseif Xmin0(i)==ub(i)
        Xmin0(i) = ub(i) - dx(i);
    end
end
in.wrap.U = ub;
in.wrap.L = lb;
in.wrap.funh = funh;
in.inF = inF;
in.wrap.x0 = mean([lb,ub],2); % center of bounded domain
uXmin0 =  myiSig(Xmin0,in.wrap); % bounded to unbounded domain
itGN = 0;
stop = 0;
out.cGN = [];
while ~stop
    itGN = itGN + 1;
    % evaluate gradient and Hessian
    [H,J] = numericDiff(@numericDiff,3,@smartWrapper,1,uXmin0,in);
    if isweird(H)
        keyboard
    end
    % modified Gauss-Newton scheme
    duX = -2*pinv(H)*J; % Gauss-Newton step
    cX0 = smartWrapper(uXmin0,in); % initial cost function
    cutHalf = 1;
    while cutHalf
        duX = 0.5.*duX; % halve Gauss-Newton step
        dc = smartWrapper(uXmin0 + duX,in) - cX0; % cost decrement
        out.cGN = [out.cGN;dc+cX0];
        if dc<0 % cost function has decreased
            cutHalf = 0;
        elseif (abs(dc./(eps+cX0)))<tolX % cost function has not moved
            cutHalf = 0;
        end
    end
    uXmin = uXmin0 + duX;
    % check convergence
    if itGN >= maxIter || mean(abs(uXmin-uXmin0)./abs(uXmin+uXmin0+eps)) <=tolX
        stop = 1;
    else
        uXmin0 = uXmin; % for next Gauss-Newton step
    end
end
Xmin = mySig(uXmin,in.wrap); % unbounded to bounded domain
out.clocks(2) = toc(t0);
out.itGN = itGN;
out.in = in;

% F1 = feval(funh,out.Xmin0,inF);
% F2 = feval(funh,Xmin,inF);
% if F2>F1
%     keyboard
% end

%% eyeball function minimization (for 2D landscapes only)
if eyeball && ~skipStep1 && ~isequal(lb,ub)
    if isequal(n,2)
        eval(strR);
        tag = ['VBA_minboundf:',func2str(funh)];
        out.handles.ha = findobj('tag',tag);
        if isempty(out.handles.ha)
            out.handles.hf = figure('name','VBA_minboundf');
            out.handles.ha = axes('parent',out.handles.hf,'nextplot','add','tag',tag);
        else
            cla(out.handles.ha)
        end
        imagesc(log(vfx'-min(vfx(:))),'parent',out.handles.ha)
        [x2,y2] = transform2plot(out.Xmin0(1),out.Xmin0(2),X(:,1),X(:,2));
        plot(x2,y2,'o','color',[1 1 1],'parent',out.handles.ha)
        [x2,y2] = transform2plot(Xmin(1),Xmin(2),X(:,1),X(:,2));
        plot(x2,y2,'+','color',[1 1 1],'parent',out.handles.ha)
        axis(out.handles.ha,'tight')
        legend(out.handles.ha,{'grid','GN'},'color',0.8*[1 1 1])
        if mean(abs(Xmin-out.Xmin0)./dx)>5
            keyboard
        else
            pause(0.1)
        end
    elseif isequal(n,1)
%         eval(strR);
        vfx = FX;
        tag = ['VBA_minboundf:',func2str(funh)];
        out.handles.ha = findobj('tag',tag);
        if isempty(out.handles.ha)
            out.handles.hf = figure('name','VBA_minboundf');
            out.handles.ha = axes('parent',out.handles.hf,'nextplot','add','tag',tag);
        else
            cla(out.handles.ha)
        end
        plotf = vfx;%log(vfx'-min(vfx(:)));
        plot(X,plotf,'parent',out.handles.ha)
        plot(out.Xmin0*[1;1],get(out.handles.ha,'ylim'),'r','parent',out.handles.ha)
        plot(Xmin*[1;1],get(out.handles.ha,'ylim'),'g--','parent',out.handles.ha)
%         axis(out.handles.ha,'tight')
        legend(out.handles.ha,{'grid','GN'},'color',0.8*[1 1 1])
        if mean(abs(Xmin-out.Xmin0)./dx)>5
            keyboard
        else
            pause%(0.1)
        end
    end
    
end

%% subfunctions
function scx = smartWrapper(ux,in)
% estimate cost function on the unbounded (mapped) space
x = mySig(ux,in.wrap); % unbounded to bounded domain
scx = feval(in.wrap.funh,x,in.inF);

function x = mySig(ux,wrap)
% map from unbounded to bounded space
ux0 = log((wrap.U-wrap.x0)./(wrap.x0-wrap.L));
x = wrap.L + (wrap.U-wrap.L)./(1+exp(-(ux-ux0)));

function ux = myiSig(x,wrap)
% map from bounded to unbounded space
ux0 = log((wrap.U-wrap.x0)./(wrap.x0-wrap.L));
ux = ux0 + log((x-wrap.L)./(wrap.U-x));

function [x2,y2] = transform2plot(x,y,gx,gy)
x2 = (x-min(gx))./(max(gx)-min(gx));
x2 = 1 + x2*(length(gx)-1);
y2 = (y-min(gy))./(max(gy)-min(gy));
y2 = 1 + y2*(length(gy)-1);




