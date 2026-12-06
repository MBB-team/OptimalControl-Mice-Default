function [fx,J,dfdP] = VBA_smartEvalFun(flagFun,posterior,u,options,dim,t)
% smart wrapper for evolution and observation functions
% function [fx,J,dfdP] = VBA_smartEvalFun(flagFun,posterior,u,options,dim,t)
%
% This function evaluates the evolution or observation function (eof) at
% the mode of the posterior densities of hidden states and parameters. It
% also outputs the derivatives wrt the states, the parameters, and the
% double derivatives wrt the states and the parameters (if necessary).
% NB: If the eof does not ouput the derivatives, VBA_evalFun calls a
% numerical derivation routine for evaluating it. You can specify variable
% output for the eof to be evaluated, ie [fx], [fx,dfdx], [fx,dfdx,dfdp] or
% [fx,dfdx,dfdp,d2fdxdp]. VBA_evalFun checks the existence of the output
% and numerically computes the missing derivatives.
%
% IN:
%   - flagFun: 'g' (observation) or 'f' (evolution).
%   - Xt: the hidden states value at which the eof is evaluated
%   - P: the parameters value at which the eof is evaluated
%   - ut: the matrix of inputs to the system
%   - options: the options structure (this contains the eof names)
%   - dim: the dim structure
%   [ see VBA_NLStateSpaceModel.m ]
% OUT:
%   - fx: the eof evaluated at posterior.muX(:,t) and
%   posterior.muTheta/posterior.muPhi
%   - J: Jacobian (derivatives of the eof wrt to hidden states)
%   - dfdP: the derivatives of the eof wrt the parameters


% Number of output arguments?
nout0 = nargout;

% Get input arguments of the eof
switch flagFun
    case 'f'
        fname = options.f_fname;
        in = options.inF;
        d = [dim.n,dim.n_theta,dim.n];
        nout = options.f_nout;
        N = options.decim;
        EP = posterior.muTheta;
        VP = diag(posterior.SigmaTheta);
        if t~=0 && options.skipf(t)
            [fx,J,dfdP] = f_Id(Xt,P,ut,in);
            return
        end
    case 'g'
        fname = options.g_fname;
        in = options.inG;
        d = [dim.n,dim.n_phi,dim.p];
        nout = options.g_nout;
        N = 1;
        EP = posterior.muPhi;
        VP = diag(posterior.SigmaPhi);
        if t~=0 && all(options.isYout(:,t)) && ~isequal(fname,@VBA_odeLim)
            [fx] = feval(fname,Xt,P,ut,in);
            J = zeros([d(1),d(3)]);
            dfdP = zeros([d(2),d(3)]);
            return
        end
end

ut = u(:,t);
if dim.n>0
    if t==0
        EXt = posterior.muX0;
        VXt = diag(posterior.SigmaX0);
    else
        EXt = posterior.muX(:,t);
        VXt = diag(posterior.SigmaX.current{t});
    end
else
    EXt = [];
    VXt = [];
end

% Evaluate function, Jacobian and gradients
[fx,J,dfdP] = EvalFunN(fname,EXt,EP,ut,in,dim,nout,nout0,options,d,N,VXt,VP);

% Check Jacobian and gradients?
if options.checkGrads && ~isequal(fname,@VBA_odeLim)
    mayPause = 0;
    if ~isempty(EXt) %&& nout > 1
        J2 = numericDiff(@EvalFunN,2,fname,EXt,EP,ut,in,dim,nout,nout0,options,d,N,VXt,VP);
        [hf(1)] = VBA_displayGrads(J,J2,'Jacobian',fname,flagFun);
        mayPause = 1;
    end
    if ~isempty(P) %&& nout > 2
        dfdP2 = numericDiff(@EvalFunN,3,fname,EXt,EP,ut,in,dim,nout,nout0,options,d,N,VXt,VP);
        if ~VBA_isweird(dfdP2)
            [hf(2)] = VBA_displayGrads(dfdP,dfdP2,'Gradients wrt parameters',fname,flagFun);
            mayPause = 1;
        else
            VBA_disp('VBA check_grads: Warning: weird numerical gradients!!!')
        end
    end
    if mayPause
        pause
        close(setdiff(hf,0))
    end
end


function [fx,J,dfdP] = EvalFunN(fname,EXt,EP,ut,in,dim,nout,nout0,options,d,N,VXt,VP)
% loops over micro-time and evaluates function, Jacobian and gradients
if options.microU && N > 1
    ut = reshape(ut,dim.u,N);
else
    ut = repmat(ut,1,N);
end
[fx,J,dfdP] = EvalFun(fname,EXt,EP,ut(:,1),in,dim,nout,nout0,d,VXt,VP);
for i=2:N
    [fx,dfdx,dfdp] = EvalFun(fname,fx,EP,ut(:,i),in,dim,nout,nout0,d,VXt,VP);
    if ~isempty(dfdx)
        J = J*dfdx;
    end
    if ~isempty(dfdp)
        dfdP = dfdp + dfdP*dfdx;
    end
end


function [fx,dfdx,dfdp] = EvalFun(fname,EXt,EP,ut,in,dim,nout,nout0,d,VXt,VP)
% evaluates function, Jacobian and gradients (numerically if necessary)
dfdx = [];
dfdp = [];
deriv = [1 1 1];
switch nout
    case {3,4}
        [fx,dfdx,dfdp] = feval(fname,EXt,EP,ut,in);
        if isempty(dfdx)
            deriv(1) = 0;
        end
        if isempty(dfdp)
            deriv(2) = 0;
        end
    case 2
        [fx,dfdx] = feval(fname,EXt,EP,ut,in);
        deriv(2) = 0;
        if isempty(dfdx)
            deriv(1) = 0;
        end
    case 1
        [fx] = feval(fname,EXt,EP,ut,in);
        deriv(1:2) = 0;
end
if ~deriv(1) && dim.n>0 && nout0>=2
    dfdx = VBA_gradient(fname,'X',EXt,EP,ut,in,VXt,VP);
end
if d(2) > 0 && ~deriv(2) && nout0==3
    dfdp = VBA_gradient(fname,'P',EXt,EP,ut,in,VXt,VP);
end



