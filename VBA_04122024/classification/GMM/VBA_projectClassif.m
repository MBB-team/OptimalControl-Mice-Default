function [handles] = VBA_projectClassif(yc,Xc,all)
% eyeball classification on a 2D eigen-projection
% [handles] = VBA_projectClassif(yc,Xc)

%% construct dummy MoG classification
ind{1} = find(yc==1);
ind{2} = find(yc==0);

w = all.out.posterior.muPhi;
Xw = Xc*w;
C = var(Xw);

[n,p] = size(Xc);
p0.muEta = NaN(p,2);
p0.SigmaEta = cell(2,1);
p0.z = zeros(2,n);
p0.b_gamma = NaN(2,1);
p0.a_gamma = NaN(2,1);
for i=1:2
    p0.muEta(:,i) = mean(Xc(ind{i},:)',2);
    p0.SigmaEta{i} = zeros(p,p);
    p0.b_gamma(i) = C;
    p0.a_gamma(i) = 1;
    p0.z(i,ind{i}) = 1;
end

%% visualize dummy MoG classification
out = [];
out.F = NaN;
out.options.normalize = 0;
[handles] = VBA_projectMoG(p0,out,Xc');

set(handles.hf,'name','2D eigen-projection of labelled data')
xlabel(handles.ha,'1st eigenmode (%)')
ylabel(handles.ha,'2nd eigenmode (%)')
title(handles.ha,'')

