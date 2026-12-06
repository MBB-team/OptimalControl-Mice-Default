function [in] = VBA_getInfromOut(posterior,out)
% sets the 'in' input structure to skip VBA initialization
% [in] = VBA_getInfromOut(posterior,out)
% NB: This code can be modified to change, eg., the part of the posterior
% pdf that one wants to use udring the initialization. This can be done
% because all the fields that have to be specified are in the 'in'
% structure ar elisted here...
% IN:
%   - posterior/out: VBA output structures [see VBA_NLStateSpaceModel.m]
% OUT:
%   - in: VBA input structure

% initialize 'dim' structure
in.out.dim.n = out.dim.n;
in.out.dim.n_theta = out.dim.n;
in.out.dim.n_phi = out.dim.n;
in.out.dim.p = out.dim.n;
in.out.dim.n_t = out.dim.n;
in.out.dim.u = out.dim.u;
in.out.options.dim = in.out.dim;

% initialize 'posterior' structure (all posterior fields are required)
in.posterior = posterior;

% set priors
in.out.options.binomial = out.options.binomial;
in.out.options.priors = VBA_priors(in.out.dim,in.out.options);
in.out.options.params2update.phi = 1:out.dim.n_phi;
in.out.options.params2update.theta = 1:out.dim.n_theta;
in.out.options.params2update.x0 = 1:out.dim.n;
in.out.options.isYout = out.options.isYout;

% set optional observation/evolution argument
in.out.options.inG = out.options.inG;
in.out.options.inF = out.options.inF;

% initialize 'suffStat' structure
try,out.suffStat;catch,out.suffStat=[];end
in.out.suffStat = VBA_getSuffStat(in.out.options,out.suffStat);
in.out.it = length(out.suffStat.F);

% set observation/evolution functions
in.out.options.g_fname = out.options.g_fname;
in.out.options.f_fname = out.options.f_fname;

% set VBA options
in.out.options = VBA_getOptions(out.options,in.out.dim);
in.out.options.isYout = out.options.isYout;
in.out.u = out.u;




