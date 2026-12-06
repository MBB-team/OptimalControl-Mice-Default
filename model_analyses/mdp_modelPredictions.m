function [predictions,w,ts] = mdp_modelPredictions(P,in)
% evaluate optimal bounds and DT-quantile averages of DT, CR, DR, and Pc
% function [predictions,w,ts] = mdp_modelPredictions(P,in)
% IN:
%   - P: a 14x1 vector of parameters (see mdp_getParams)
%   - in: a structure with the following fields:
%       .T: the nb of temporal sampling events within the temporal horizon
%       .eta: preset random noise matrix
%       .qs: vector of quantiles
%       .Rs: reward levels
%       .xs: evidence levels
% OUT:
%   - gx: vectorized DT-quantile averages of DT, CR, DR, and Pc
%   - dgdx: []
%   - dgdP: gradient of gx wrt parameters

params = mdp_getParams(P,in);
nxs = length(in.xs); % nb of difficulty conditions
nrs = length(in.Rs); % nb of reward conditions
nqs = length(in.qs); % nb of DT quantiles

predictions.raw.dt = zeros(in.Nmc,2,nxs,nrs); % decision times
predictions.raw.cr = zeros(in.Nmc,2,nxs,nrs); % binary correctness outcome (1 vs 0)
predictions.raw.dr = zeros(in.Nmc,2,nxs,nrs); % vdefault compliance outcome (1 vs 0)
predictions.raw.pc = zeros(in.Nmc,2,nxs,nrs); % reported confidence (on the [0,1] range)
predictions.DT = zeros(nqs-1,2,nxs,nrs);
predictions.CR = zeros(nqs-1,2,nxs,nrs);
predictions.DR = zeros(nqs-1,2,nxs,nrs);
predictions.Pc = zeros(nqs-1,2,nxs,nrs);

w = zeros(2,in.T,nrs,nxs); % optimal bounds
ts = zeros(1,in.T,nrs,nxs); % temporal grid on optimal bounds

for ir = 1:nrs % loop through reward conditions
    for ix = 1:nxs % loop through diçfficulty conditions

        % modify basic param structure for model simulation
        p0 = params;
        p0.R = 1*(in.Rs(ir)) + params.R0; % effective reward
        p0.s2 = params.s2/(in.xs(ix)) + params.s20; % effective perceptual signal variance
        p0.v0 = params.v0*(in.xs(ix)) + params.v00; % effective prior variance
        p0.x = params.x*(in.xs(ix)) + params.x0; % effective perceptual signal strength
        
        % derive MDP double threshold
        [w(:,:,ir,ix),mut,EQ,Qt,ts(1,:,ir,ix)] = get_wMDP_default_fast(p0);
        
        % simulate outcome variables
        [DT,CR,DR,PC,raw] = get_MDP_suffStat_fast(p0,w(:,:,ir,ix),in.eta,in.qs,0);
        
        % wrap-up Monte-Carlo simulation outputs
        predictions.DT(:,:,ix,ir) = DT;
        predictions.CR(:,:,ix,ir) = CR;
        predictions.DR(:,:,ix,ir) = DR;
        predictions.Pc(:,:,ix,ir) = PC;
        predictions.raw.dt(:,:,ix,ir) = raw.dt;
        predictions.raw.cr(:,:,ix,ir) = raw.cr;
        predictions.raw.dr(:,:,ix,ir) = raw.dr;
        predictions.raw.pc(:,:,ix,ir) = raw.pc;
        
    end
end
