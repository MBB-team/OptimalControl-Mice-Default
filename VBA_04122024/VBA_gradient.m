function [G,g] = VBA_gradient(fname,XPflag,EXt,EP,ut,in,VXt,VP)
% VBA's numerical evaluation of gradient
% G = VBA_gradient(gf_fname,PXflag,posterior)
% This function evaluates numerically the gradients of VBA's evolution or
% observation functions. 
% IN:
%   - fname: a variable which refers to the observation or evolution
%   function to be differentiated, ie either its name or a function handle.
%   - XPflag: a flag for the type argument to differentiate the function
%   with (either 'X' or 'P')
%   - Ext: the current posterior mode of states
%   - EP: posterior mode of evolution/observation parameters
%   - ut: current input
%   - in: optional observation/evolution input argument
%   - VXt: current posterior variance on states
%   - VP: posterior variance on evolution/observation parameters
% OUT:
%   - G: an mxp matrix containing the numerical differentiation
%   of the evolution/observation function at the posterior mode
%   - g: the evolution/observation function evaluated at the posterior mode
%
% NB: posterior variances are used to set the step size in the numerical
% derivation procedure

%-- evaluate function fname at the specified argument (at x)  --%
g = feval(fname,EXt,EP,ut,in);

%-- evaluate the perturbation df of the function fname in the
% neighbourhood of the specified argument (ie at x + dx) and
% calculate the derivative wrt x                              --%

% pre-allocate the variables
switch XPflag
    case 'X'
        m = size(EXt,1);
    case 'P'
        m = size(EP,1);
end
G = NaN(m,size(g,1));
for i = 1:m % loop over the dimension of X/P
    X = EXt;
    P = EP;
    switch XPflag
        case 'X'
            dxp = sqrt(VXt(i));
            X(i) = X(i) + dxp;
        case 'P'
            dxp = sqrt(VP(i));
            P(i) = P(i) + dxp;
    end
    G(i,:) = (vec(feval(fname,X,P,ut,in)) - g)'./dxp;
end

