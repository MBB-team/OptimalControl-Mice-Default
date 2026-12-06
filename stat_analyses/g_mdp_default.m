function [gx,dgdx,dgdP] = g_mdp_default(x,P,u,in)
% evaluate DT-quantile averages of DT, CR, DR, and Pc (+numerical gradients)
% function [gx,dgdx,dgdP] = g_mdp_default(x,P,u,in)
% IN:
%   - x: [useless]
%   - P: a 14x1 vector of parameters (see mdp_getParams)
%   - u: [useless]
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

% evaluate DT-quantile averages of DT, CR, DR, and Pc (at P)
P0 = P;
[predictions] = mdp_modelPredictions(P0,in);
g0 = vec([predictions.DT,predictions.CR,predictions.DR,predictions.Pc]);

% evaluate numerical gradient
dgdP = zeros(size(g0,1),length(P0));
dP = 1e-1;
for i=1:length(P0)
    P = P0;
    P(i) = P(i) + dP;
    if ~isequal(mdp_getParams(P,in),mdp_getParams(P0,in)) % is P(i) free?
        % DT-quantile averages of DT, CR, DR, and Pc (at P+dP)
        [predictions] = mdp_modelPredictions(P,in);
        gi = vec([predictions.DT,predictions.CR,predictions.DR,predictions.Pc]);
        % numerical gradient wrt model parameters
        dgdP(:,i) = (gi-g0)./dP;
    end
end

% wrap up
gx = g0;
dgdx = [];
dgdP = dgdP';

if VBA_isweird({gx,dgdP}) || sum(vec(dgdP))==0
    keyboard
end


