function params = mdp_getParams(P,in,revert)
% obtain MDP parameters from native VBA parameters
% function params = mdp_getParams(P,T)
% IN:
%   - P: vector of native VBA parameters
%   - in: a structure with the following fields:
%       .T: nb of time samples for MDP threshold derivation
% OUT:
%   - params: a structure with the following fields:
%       .T: nb of sampling events within the temporal horizon (pre-specified)
%       .H: temporal horizon
%       .k: unitary cost of effort
%       .nu: effort cost power
%       .la: P(default attribution)
%       .q00: P(reward|default attribution)
%       .dt0: non-decision time
%       .m0: prior mean
%       .R0: base decision importance
%       .x0: base perceptual signal strength
%       .x: evidence-dependent perceptual signal strength
%       .s20: base perceptual signal variance
%       .s2: evidence-dependent perceptual signal variance
%       .v0: evidence-dependent prior variance
%       .v00: base prior variance

try,revert;catch,revert=0;end

if ~revert
    params.T = in.T;
    params.H = exp(0*P(9));
    params.s2 = exp(P(1));
    params.v0 = 0.*exp(P(2));
    params.R0 = exp(P(3));
    params.k = exp(P(4));
    params.nu = exp(P(5));
    params.la = mysig(P(6)+3);
    params.q00 = mysig(P(7)+3);
    params.x = exp(P(8));
    params.x0 = exp(P(10));
    params.s20 = exp(P(11));
    params.v00 = exp(P(12));
    params.dt0 = 0*P(13);
    params.m0 = 0.*P(14);
else
    params = [  log(P.s2);
                0;
                log(P.R0);
                log(P.k);
                log(P.nu);
                -3 + log(P.la./(1-P.la));
                -3 + log(P.q00./(1-P.q00));
                log(P.x);
                log(P.H);
                log(P.x0);
                log(P.s20);
                log(P.v00);
                0;
                0  ];
end

function sx = mysig(x)
sx = 1./(1+exp(-x));
