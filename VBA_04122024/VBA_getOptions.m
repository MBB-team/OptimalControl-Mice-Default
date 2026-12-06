function options = VBA_getOptions(options,dim)
% get default VBA options
% function options = VBA_getOptions(option,dims)
% This function fills-in the default VBA options structure.
% IN:
%   - options: pre-specified options structure (can be left empty). All
%   remaining sufelds will be filled...
%   - dim: VBA 'dim' structure
% OUT:
%   - options: default options structure

options = VBA_check_struct(options, ...
    'decim'      , 1     , ...     % Micro-time resolution
    'microU'     , 0     , ...     % Micro-resolution input
    'inF'        , []    , ...     % Optional (internal) parameters of the evolution function
    'inG'        , []    , ...     % Optional (internal) parameters of the observation function
    'checkGrads' , 0     , ...     % Check analytical gradients against numerical gradients
    'updateX0'   , 1     , ...     % Flag for initial conditions update
    'updateHP'   , 1     , ...     % Flag for hyperparameters update
    'initHP'     , 1     , ...     % Flag for hyperparameters initialization
    'backwardLag', 1     , ...     % time lag of the short-sighted backward-pass
    'MaxIter'    , 32    , ...     % Maximum number of iterations
    'MaxIterInit', 32    , ...     % Maximum number of iterations for the initialization
    'MinIter'    , 0     , ...     % Minimum number of iterations
    'TolFun'     , 2e-2  , ...     % Minimum change in the free energy
    'DisplayWin' , 1     , ...     % VB display window
    'gradF'      , 0     , ...     % Gauss-Newton ascent on free (1) or variational (0) energy
    'GnMaxIter'  , 32    , ...     % Gauss-Newton coordinate ascent maximum number of iterations:
    'GnTolFun'   , 1e-5  , ...     % Gauss-Newton coordinate ascent threshold on relative variational energy:
    'GnFigs'     , 0     , ...     % Gauss-Newton inner-loops figures
    'verbose'    , 1     , ...     % matlab window messages
    'OnLine'     , 0     , ...     % On-line version (true when called from VBA_OnLineWrapper.m)
    'delays'     , []    , ...     % delays
    'binomial'   , 0     , ...     % not binomial data
    'kernelSize' , 16    , ...     % max lag of Volterra kernels
    'nmog'       , 1     , ...     % split-Laplace VB?
    'UNL'        , 0     , ...     % un-normalized likelihood?
    'UNL_width'  , 4     , ...     % for partition function estimation
    'UNL_ng'     , 64    , ...     % for partition function estimation
    'isYout'     , zeros(dim.p,dim.n_t) , ... % excluded data
    'skipf'      , zeros(1,dim.n_t) ,     ... % steady evolution
    'smartGradient', 0                    ... % smart gradient evaluation
) ;
                     
options.backwardLag = min([max([floor(round(options.backwardLag)),1]),dim.n_t]);
options.kernelSize  = min([dim.n_t,options.kernelSize]);


