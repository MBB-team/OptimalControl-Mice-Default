function [eta,Z,handles] = VBA_UPGMA(y,K,options)
% UPGMA = Unweighted Pair Group Method with Arithmetic Mean
% FORMAT: function [eta,Z] = VBA_UPGMA(y,K,options)
% This function operates a simple agglomerative (bottom-up) hierarchical
% clustering method, which stops whenever the desired number of clusters is
% attained. This is used for initializing the components' modes in
% VBA_MOG.m.
% IN:
%   - y : the pxn data matrix, where n is the number of 'observations' to be
%   classified, and p is the dimension of each of these observations
%   - K : the number of classes
%   - options: structure containing the following fields:
%       .verbose: flag for verbose data
%       .DisplayWin: flag for displaying the corresponding clustering
%       dendogram (along with inter- and intra- cluster variances, through
%       clustering iterations).
% OUT:
%   - eta: pxK matrix of clusters' centres (means)
%   - Z: nxK attribution matrix

try, options; catch, options=[]; end
if ~isfield(options,'verbose')
    options.verbose = 1;
end
if ~isfield(options,'DisplayWin')
    options.DisplayWin = 1;
end

n = size(y,2);
Z = eye(n);
eta = y;
if options.verbose
    fprintf(1,'Initialing components'' modes (hierarchical clustering)...');
    fprintf(1,'%6.2f %%',0)
end
d = -dist(eta);

intraV = zeros(n-K+1);
interV = zeros(n-K+1);
interV(1) = sum(var(eta,[],2));

if options.DisplayWin
    hf = figure('color',[1 1 1],'menubar','none','name','VBA: hierarchical UPGMA clustering');
    ha = subplot(2,1,1,'parent',hf,'nextplot','add');
    pos = (1:n)';
    allpos = pos;
    X = zeros(n,1);
    plot(ha,X,pos,'k.')
    set(ha,'ylim',[0,n+1],'ytick',[])
    xlabel(ha,'cluster distances')
    title(ha,'dendogram')
    ha2 = subplot(2,1,2,'parent',hf,'nextplot','add');
    plot(ha2,0,intraV(1),'b.')
    plot(ha2,0,interV(1),'r.')
    xlabel(ha2,'clustering iterations')
    title(ha2,'intra- VS inter- cluster variances')
    legend(ha2,{'intra','inter'})
end
for i = 1:n-K
    [i1,i2] = maxMat(d-diag(Inf*ones(size(eta,2),1)));
    newZ = eye(size(eta,2));
    newZ(min([i1,i2]),max([i1,i2])) = 1;
    newZ(max([i1,i2]),:) = [];
    
    if options.DisplayWin
        pos1 = pos(i1);
        pos2 = pos(i2);
        newpos = mean([pos1,pos2]);
        if ismember(newpos,allpos) % for display purposes
            dp = abs(pos1-pos2)./4;
            newpos = newpos-dp/2 + rand*dp;
        end
        newX = sqrt(-d(i1,i2));
        for j=1:length(X)
            plot(ha,[X(j),newX],pos(j)*[1,1],'b')
        end
        plot(ha,[newX,newX],[pos1,pos2],'b')
        plot(ha,newX,newpos,'b.')
        text(newX,newpos+0.5,num2str(i),'color','k','parent',ha)
        sZ = sum(newZ,2);
        ic = find(sZ==2);
        X = newZ*X;
        X(ic) = newX;
        pos = newZ*pos;
        pos(ic) = newpos;
        allpos = unique([allpos;pos]);
    end
    
    Z = newZ*Z;
    eta = y*Z'*diag(sum(Z,2).^-1);
    
    interV(i+1) = sum(var(eta,[],2));
    tmp = zeros(size(Z,1),1);
    for j=1:size(Z,1)
        ind = find(Z(j,:)==1);
        tmp(j) = sum(var(y(:,ind),[],2));
    end
    intraV(i+1) = mean(tmp);
    if options.DisplayWin
        delete(get(ha2,'children'))
        plot(ha2,0:i,intraV(1:i+1),'b','marker','.')
        plot(ha2,0:i,interV(1:i+1),'r','marker','.')
    end
    
    tmp = repmat(eta(:,min([i1,i2])),1,size(eta,2)) - eta;
    tmp = -sum(tmp.^2,1);
    d(:,max([i1,i2])) = [];
    d(max([i1,i2]),:) = [];
    d(:,min([i1,i2])) = tmp';
    d(min([i1,i2]),:) = tmp;
    if options.verbose
        fprintf(1,repmat('\b',1,8))
        fprintf(1,'%6.2f %%',100*i/(n-K))
    end
end
if options.verbose
    fprintf(1,repmat('\b',1,8))
    fprintf(' OK.')
    fprintf('\n')
end

if options.DisplayWin
    try, getSubplots; end
end

if options.DisplayWin
    handles.hf = hf;
    handles.ha = ha;
    handles.ha2 = ha2;
end

function [iy,ix,Max] = maxMat(A)
% finds the x/y indices of the max value of a matrix
[my,iyx] = max(A,[],1);
[Max,ix] = max(my);
iy = iyx(ix);

function d = dist(y)
n = size(y,2);
d = zeros(n,n);
for i=1:n
    tmp = repmat(y(:,i),1,n) - y;
    tmp = tmp.^2;
    d(i,:) = sum(tmp,1);
end
