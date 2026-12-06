function [error,errstr] = VBA_checkBasics(y,u,f_fname,g_fname,dim,options)
% check and reports VBA basic errors
% function [error,errstr] = VBA_checkBasics(y,u,f_fname,g_fname,dim,options)
% This function checks the inputs to the main VBA inversion scheme, and
% returns an actionable error msg in case some issue is found.
% IN:
%   - y,u,f_fname,g_fname,dim,options: inputs to the main VBA inversion
%   scheme (see VBA_NLStateSpaceModel.m)
% OUT:
%   - error: error flag (0 if no issue is found)
%   - errstr: error message

error = 0; % default = no error
errstr = {'VBA: model seems to be appropriately set :)'};

% complete dim structure if needs to be
dim = VBA_check_struct(dim, ...
    'n'       ,0          , ... % nb of states
    'n_theta' ,0          , ... % nb of evolution parameters
    'n_phi'   ,0          , ... % nb of observation parameters
    'n_t'     ,size(y,2)  , ... % nb of time samples
    'p'       ,size(y,1)  , ... % nb of data dimensions
    'u'       ,size(u,1)    ... % nb of input dimensions
    ) ;

% complete mandatory options structure if needs to be
options = VBA_check_struct(options, ...
    'g_fname'    , g_fname              , ... % observation function
    'f_fname'    , f_fname              , ... % evolution function
    'checkGrads' , 0                    , ... % for analytical gradients
    'decim'      , 1                    , ... % Micro-time resolution
    'microU'     , 0                    , ... % Micro-resolution input
    'inF'        , []                   , ... % Optional evolution inputs
    'inG'        , []                   , ... % Optional observation inputs
    'isYout'     , zeros(dim.p,dim.n_t) , ... % excluded data
    'skipf'      , zeros(1,dim.n_t)       ... % steady evolution
    ) ;



% 1- check setting of parameter dimensions
if dim.n+dim.n_theta+dim.n_phi==0
    error = 1;
    errstr = {'VBA: error: according to the ''dim'' structure, there is no parameter to fit!'};
    return
end
if dim.n_theta>0 && dim.n==0
    error = 1;
    errstr = {'VBA: error: dim.n_theta>0 but dim.n=0 (cannot have evolution parameters without hidden states)!'};
    return
end

% 2- check time samples in u
if size(u,1)>0
    if options.microU
        nu = dim.n_t*options.decim;
    else
        nu = dim.n_t;
    end
    if size(u,2)<nu
        error = 1;
        errstr = {'VBA: error: not enough time samples in u!'};
        return
    end
end


% 3- check whether there is data to fit
if ~isequal(size(options.isYout),size(y))
    error = 1;
    errstr = {'VBA: error: options.isYout has wrong size (needs to be size(y))!'};
    return
end

% 4- check skipped calls to the evolution function
if size(options.skipf,2)<size(y,2)
    error = 1;
    errstr = {'VBA: error: size(options.skipf,2) is wrong (needs to be at least size(y,2))!'};
    return
else
    tt = find(options.skipf==0,1);
    if isempty(tt)
        error = 1;
        errstr = {'VBA: error: options.skipf has wrong size (needs to be size(y))!'};
        return
    end
end


% 5- check dimensions of priors
% check whether prior is weird
% set default dummy state, parameter and input values
dummy.U = u(:,tt);
dummy.X = zeros(dim.n,1); % will be replaced by priors.muX0 if dim is correct
dummy.Phi = zeros(dim.n_phi,1); % will be replaced by priors.muPhi if dim is correct
dummy.Theta = zeros(dim.n_theta,1); % will be replaced by priors.muTheta if dim is correct
if isfield(options,'priors')
    belief = options.priors;
    beliefType = 'priors';
    [error,errstr,dummy] = mycheckBeliefStructure(belief,dim,error,errstr,beliefType,dummy);
    if error
        return
    end
end


% 5bis- check dimensions of initial posterior
if isfield(options,'initialPosterior')
    belief = options.initialPosterior;
    beliefType = 'initialPosterior';
    [error,errstr,dummy] = mycheckBeliefStructure(belief,dim,error,errstr,beliefType,dummy);
    if error
        return
    end
end


% 6- check that observation function can be evaluated
if isempty(g_fname) || (~isa(g_fname,'function_handle')&&~ischar(g_fname))
    error = 1;
    errstr = {'VBA: error: observation function name/handle M.g_fname is weird!';...
        'Please check M.g_fname!'};
    return
end
try
    options.g_nout = nargout(g_fname);
catch ME
    error = 1;
    errstr = {'VBA: error: cannot evaluate observation function';...
        ['MATLAB says: ',ME.message];...
        'Note: possible issues include:';...
        ' - wrong function name/handle';...
        ' - function file is not on the matlab path';...
        ' - matlab syntax error in the observation function'};...
        return
end
try
    feval(g_fname,dummy.X,dummy.Phi,dummy.U,options.inG);
catch ME
    error = 1;
    errstr = {'VBA: error: evaluation error in the observation function!';...
        ['MATLAB says: file ',ME.stack(1).name,' (line ',num2str(ME.stack(1).line),'): ',ME.message];...
        'Note: possible issues include:';...
        ' - mathematical error in the observation function';...
        ' - pb with system''s input ''u''';...
        ' - pb with ''options.inG'' optional input';...
        ' - misspecified ''dim'' structure'};
    return
end

% 7- check that evolution function can be evaluated
if dim.n>0 && (isempty(f_fname)||(~isa(f_fname,'function_handle')&&~ischar(f_fname)))
    error = 1;
    errstr = {'VBA: error: evolution function name/handle M.f_fname is weird!';...
        'Please check M.f_fname!'};
    return
elseif ~isempty(f_fname)
    if dim.n==0
        error = 1;
        errstr = {'VBA: error: evolution function is specified but dim.n=0!'};
        return
    end
    try
        options.f_nout = nargout(f_fname);
    catch ME
        error = 1;
        errstr = {'VBA: error: cannot evaluate evolution function';...
            ['MATLAB says: ',ME.message];...
            'Note: possible issues include:';...
            ' - wrong function name/handle';...
            ' - function file is not on the matlab path';...
            ' - matlab syntax error in the evolution function'};...
            return
    end
    try
        feval(f_fname,dummy.X,dummy.Theta,dummy.U,options.inF);
    catch ME
        error = 1;
        errstr = {'VBA: error: evaluation error in the evolution function!';...
            ['MATLAB says: file ',ME.stack(1).name,' (line ',num2str(ME.stack(1).line),'): ',ME.message];...
            'Note: possible issues include:';...
            ' - mathematical error in the evolution function';...
            ' - pb with system''s input ''u''';...
            ' - pb with ''options.inF'' optional input';...
            ' - misspecified ''dim'' structure'};
        return
    end
end


% 8- check output dimensions of observation function and its gradients
try
    [gx,dgdx,dgdp] = VBA_evalFun('g',dummy.X,dummy.Phi,dummy.U,options,dim,1);
    if ~isequal(size(gx),[size(y,1),1])
        error = 1;
        errstr = {'VBA: error: observation function has wrong output dimension (size needs to be [size(y,1),1])!'};
        return
    end
    if dim.n>0 && ~isequal(size(dgdx),[dim.n,size(y,1)])
        error = 1;
        errstr = {'VBA: error: observation function has wrong gradient dimension (size of dg/dx needs to be [dim.n,size(y,1)])!';...
            'Note: possible issues include:';...
            ' - wrong gradient calculation';...
            ' - misspecified ''dim'' structure'};
        return
    end
    if dim.n_phi>0 && ~isequal(size(dgdp),[dim.n_phi,size(y,1)])
        error = 1;
        errstr = {'VBA: error: observation function has wrong gradient dimension (size of dg/dp needs to be [dim.n_phi,size(y,1)])!';...
            'Note: possible issues include:';...
            ' - wrong gradient calculation';...
            ' - misspecified ''dim'' structure'};
        return
    end
    if VBA_isweird({gx,dgdx,dgdp})
        error = 1;
        errstr = {'VBA: error: observation function outputs weird numerical values (at least with current priors)!';...
            'Please check for imaginary values, NaNs or Infs...'};
        return
    end
catch ME
    error = 1;
    errstr = {'VBA: error: pb with gradients of the observation function!';...
        ['MATLAB says: ',ME.stack(1).name,' (line ',num2str(ME.stack(1).line),'): ',ME.message]};
    return
end

% 9- check output dimensions of evolution function and its gradients
if dim.n>0
    try
        [fx,dfdx,dfdp] = VBA_evalFun('f',dummy.X,dummy.Theta,dummy.U,options,dim,tt);
        if ~isequal(size(fx),[dim.n,1])
            error = 1;
            errstr = {'VBA: error: evolution function has wrong output dimension (size needs to be [dim.n,1])!'};
            return
        end
        if ~isequal(size(dfdx),[dim.n,dim.n])
            error = 1;
            errstr = {'VBA: error: evolution function has wrong gradient dimension (size of df/dx needs to be [dim.n,dim.n])!';...
                'Note: possible issues include:';...
                ' - wrong gradient calculation';...
                ' - misspecified ''dim'' structure'};
            return
        end
        if dim.n_theta>0 && ~isequal(size(dfdp),[dim.n_theta,dim.n])
            error = 1;
            errstr = {'VBA: error: evolution function has wrong gradient dimension (size of df/dp needs to be [dim.n_theta,dim.n])!';...
                'Note: possible issues include:';...
                ' - wrong gradient calculation';...
                ' - misspecified ''dim'' structure'};
            return
        end
        if VBA_isweird({fx,dfdx,dfdp})
            error = 1;
            errstr = {'VBA: error: evolution function outputs weird numerical values (at least with current priors)!';...
                'Please check for imaginary values, NaNs or Infs...'};
            return
        end
    catch ME
        error = 1;
        errstr = {'VBA: error: pb with gradients of the evolution function!';...
            ['MATLAB says: ',ME.stack(1).name,' (line ',num2str(ME.stack(1).line),'): ',ME.message]};
        return
    end
end



function [error,errstr,dummy] = mycheckBeliefStructure(belief,dim,error,errstr,beliefType,dummy)
% check dimensions of belief structure and return dummy
if isfield(belief,'muPhi')
    if ~isequal(size(belief.muPhi),[dim.n_phi,1])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.muPhi has wrong size (needs to be [dim.n_phi,1])!'];...
            'Note: possible issues include:';...
            [' - misspecified ',beliefType,'.muPhi'];...
            ' - misspecified ''dim'' structure'};
        return
    else
        dummy.Phi = belief.muPhi;
    end
end
if isfield(belief,'SigmaPhi')
    if ~isequal(size(belief.SigmaPhi),[dim.n_phi,dim.n_phi])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.SigmaPhi has wrong size (needs to be [dim.n_phi,dim.n_phi])!'];...
            'Note: possible issues include:';...
            [' - misspecified ',beliefType,'.SigmaPhi'];...
            ' - misspecified ''dim'' structure'};
        return
    end
end
if isfield(belief,'muTheta')
    if ~isequal(size(belief.muTheta),[dim.n_theta,1])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.muTheta has wrong size (needs to be [dim.n_theta,1])!'];...
            'Note: possible issues include:';...
            [' - misspecified ',beliefType,'.muTheta'];...
            ' - misspecified ''dim'' structure'};
        return
    else
        dummy.Theta = belief.muTheta;
    end
end
if isfield(belief,'SigmaTheta')
    if ~isequal(size(belief.SigmaTheta),[dim.n_theta,dim.n_theta])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.SigmaTheta has wrong size (needs to be [dim.n_theta,dim.n_theta])!'];...
            'Note: possible issues include:';...
            [' - misspecified ',beliefType,'.SigmaTheta'];...
            ' - misspecified ''dim'' structure'};
        return
    end
end
if isfield(belief,'muX0')
    if ~isequal(size(belief.muX0),[dim.n,1])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.muX0 has wrong size (needs to be [dim.n,1])!'];...
            'Note: possible issues include:';...
            [' - misspecified ',beliefType,'.muX0'];...
            ' - misspecified ''dim'' structure'};
        return
    else
        dummy.X = belief.muX0;
    end
end
if isfield(belief,'SigmaX0')
    if ~isequal(size(belief.SigmaX0),[dim.n,dim.n])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.SigmaX0 has wrong size (needs to be [dim.n,dim.n])!'];...
            'Note: possible issues include:';...
            [' - misspecified ',beliefType,'.SigmaX0'];...
            ' - misspecified ''dim'' structure'};
        return
    end
end
if isfield(belief,'a_sigma')
    if ~isequal(size(belief.a_sigma),[1,1])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.a_sigma has wrong size (needs to be a scalar)!']};
        return
    end
end
if isfield(belief,'b_sigma')
    if ~isequal(size(belief.b_sigma),[1,1])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.b_sigma has wrong size (needs to be a scalar)!']};
        return
    end
end
if isfield(belief,'a_alpha')
    if ~isequal(size(belief.a_alpha),[1,1])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.a_alpha has wrong size (needs to be a scalar)!']};
        return
    end
end
if isfield(belief,'b_alpha')
    if ~isequal(size(belief.b_alpha),[1,1])
        error = 1;
        errstr = {['VBA: error: ',beliefType,'.b_alpha has wrong size (needs to be a scalar)!']};
        return
    end
end
if isfield(belief,'iQy')
    for t=1:dim.n_t
        if ~isequal(size(belief.iQy{t}),[size(y,1),size(y,1)])
            error = 1;
            errstr = {['VBA: error: ',beliefType,'.iQy{',num2str(t),'} has wrong size (needs to be [size(y,1),size(y,1)])!']};
            return
        end
    end
end
if isfield(belief,'iQx')
    for t=1:dim.n_t
        if ~isequal(size(belief.iQx{t}),[dim.n,dim.n])
            error = 1;
            errstr = {['VBA: error: ',beliefType,'.iQy{',num2str(t),'} has wrong size (needs to be [dim.n,dim.n])!']};
            return
        end
    end
end
