function [posterior,out] = VBA_main(y,M)
% VBA inversion of (possibly nonlinear, state-space) model M given data y
% function [posterior,out] = VBA_main(y,M)
% This function provides a plug-and-play model inversion routine, which
% starts with basic checks on the model specification. Recall that in the
% context of VBA, a model is first specified in terms of evolution and
% observation functions:
% https://mbb-team.github.io/VBA-toolbox/wiki/VBA-model-inversion-in-4-steps/#step-1-defining-observationevolution-functions
% One then needs to set a few inversion options (in particular, the 'dim'
% structure, see below). Finally, one may have to provide the system's
% input (see below). That's it (for a basic model setting), folks :)
% Note for VBA power users: this is simply a simplified wrapper on
% VBA_NLStateSpaceModel.m (please have a look at its header)!
% IN:
%   - y: observed data matrix
%   - M: model structure, with fields:
%       .f_fname: handle of the evolution mapping (can be left unspecified)
%       .g_fname: handle of the observation mapping (always required!)
%       .dim: structure of model dimensions. Have look here:
%       https://mbb-team.github.io/VBA-toolbox/wiki/VBA-model-inversion-in-4-steps/#step-2--setting-model-inversion-options
%       .u: input to the system (can be left unspecified)
%       .options: structure containing VBA's inversion options (can be left
%       unspecified). Have a look here:
%       https://mbb-team.github.io/VBA-toolbox/wiki/Controlling-the-inversion-using-VBA-options/
%       Note that this structure can contain a .priors field:
%       https://mbb-team.github.io/VBA-toolbox/wiki/VBA-model-inversion-in-4-steps/#step-3--defining-priors
% OUT:
%   - posterior: posterior structure variable. Have a look here:
%   https://mbb-team.github.io/VBA-toolbox/wiki/VBA-output-structure/#posterior-density-on-model-unknown-variables
%   - out: VBA's output structure variable. Have a look there:
%   https://mbb-team.github.io/VBA-toolbox/wiki/VBA-output-structure/#model-quality-metrics
%   https://mbb-team.github.io/VBA-toolbox/wiki/VBA-output-structure/#inversion-diagnostics

% fill model structure with defaults
M = VBA_check_struct(M, ...
    'u'       , [], ... % system's inputs
    'f_fname' , [], ... % handle of the evolution mapping
    'g_fname' , [], ... % handle of the observation mapping
    'dim'     , [], ... % model dimensions
    'options' , []  ... % VBA's inversion options
    ) ;
% fill dummy input if required
if isempty(M.u)
    M.u = NaN(0,1);
end

% fill dim structure with defaults
M.dim = VBA_check_struct(M.dim, ...
    'n'       ,0          , ... % nb of states
    'n_theta' ,0          , ... % nb of evolution parameters
    'n_phi'   ,0          , ... % nb of observation parameters
    'n_t'     ,size(y,2)  , ... % nb of time samples
    'p'       ,size(y,1)    ... % nb of data dimensions
    ) ;


% check possible issue with specified inputs to VBA_main
str2disp = cat(1,repmat('_',1,70),{['VBA: checking model and data (starts ',datestr(clock),')...']});
VBA_disp(str2disp,M.options);
[error,errstr] = VBA_checkBasics(y,M.u,M.f_fname,M.g_fname,M.dim,M.options);

% DEBUG: stop immediately if model validation fails
if error
    disp('VBA MODEL VALIDATION FAILED:');
    disp(errstr);
    keyboard;
end
if ~isfield(M.options,'verbose') || error
    M.options.verbose = 1;
end
VBA_disp(errstr,M.options); % display error msg if required

% run VBA inversion code
if ~error
    % check for NaNs in the data
    inan = find(isnan(y));
    if ~isempty(inan)
        y(inan) = 0; % zero-pad NaN entries
        if ~isfield(M.options,'isYout')
            M.options.isYout = zeros(size(y));
        end
        M.options.isYout(inan) = 1;
        pnan = length(inan)./numel(y);
        strnan = ['VBA: warning: zero-padding NaN entries in the data (',num2str(100*pnan,2),'%)!']; 
        VBA_disp(strnan,M.options);
    end
    % call main VBA inversion routine
    if ~isfield(M.options,'initialPosterior')
        [posterior,out] = VBA_NLStateSpaceModel(y,M.u,M.f_fname,M.g_fname,M.dim,M.options);
    else % if initialPosterior is specified
        % initialize VBA sufficient statistics
        [M.options,M.u,M.dim] = VBA_check(y,M.u,M.f_fname,M.g_fname,M.dim,M.options);
        MaxIterInit0 = M.options.MaxIterInit; % for book keeping
        M.options.MaxIterInit = 0;
        [posterior,suffStat,M.options] = VBA_Initialize(y,M.u,M.dim,M.options);
        suffStat.F = [suffStat.F,M.options.init.F];
        % fill posterior structure with initialized posterior
        posterior = VBA_check_struct(M.options.initialPosterior,posterior);
        % wrapup input structure
        M.options.MaxIterInit = MaxIterInit0;
        M.options.tStart = tic;
        out = struct('dim',M.dim,'options',M.options,'u',M.u,'suffStat',suffStat,'it',0);
        in = struct('posterior',posterior,'out',out);
        % run inversion
        [posterior,out] = VBA_NLStateSpaceModel(y,M.u,M.f_fname,M.g_fname,M.dim,M.options,in); 
    end
else % if error, then return empty outputs
    posterior = [];
    out = [];
end
VBA_disp({repmat('_',1,70),' '},M.options);



