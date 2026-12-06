function [Ez,qz,T,around] = VBA_Boltzmann_softmax(z,Vz)
% Boltzmann soft-maximizer of value function
% function [Eqz,qz,T,around] = VBA_Boltzmann_softmax(Vz,z)
% This function finds the soft-maximizer of a value function, according to
% a Boltzmann pseudo-probability distribution function.
% Let V(z) be the value function of some argument z.
% The Boltzmann soft-maximizer z* of V(z) is defined as:
% z* = E_q[z]
% where E_q is the expectation under Boltzmann's pseudo-probability
% distribution q(z):
% q(z) = exp( V(z)/T ) /Zb
% Here, T and Zb are Boltzmann's temperature and normalization constants.
% Note: The temperature is adapted to the shape of the value function, such
% that Boltzmann's distribution has a unique probability mass, spanning a
% fixed-sized neighborhood of the hard-maximizer of the value-function.
% IN:
%   - z: argument of the value function (evaluated on a grid)
%   - Vz: value function for each z
% OUT:
%   - Ez: the Boltzmann soft-maximizer of the value function
%   - qz: Boltzmann's pseudo-distribution evaluated on the grid
%   - T: Boltzmann's temperature
%   - around: the indices of the hardmax neighborhood

% Derive hard-maximizer
imax = find(Vz==max(Vz),1,'first'); % index of effort hard-maximizer

% Derive Boltzmann's temperature
nn = 16; % size of q(z)'s probability mass around the hard-maximizer
dr = nn; % exponential decay rate of q(z) around the hard-maximizer
Uz = Vz - Vz(imax); % normalized value is such that V(imax) = 0
Uz(isnan(Uz)) = -Inf; % Inf-pad NaN values
around = (imax-ceil(nn/2)):(imax+ceil(nn/2)); % hardmax neighborhood
around(around<1|around>length(z)) = []; % remove points outside the grid
around(find(isinf(Uz(around)))) = []; % remove infinite values
T = max(-Uz(around))/dr; % Boltzmann temperature
T(T==0) = 1; % in case the value function is flat :)

% Derive Boltzmann's pseudo-probability density function
qz = zeros(size(z)); % zero-pad Boltzmann probability distribution
qz(around) = exp(Uz(around)/T); % Boltzmann's q(z)
Zb = sum(qz); % Boltzmann's normalization constant
qz = qz./Zb; % re-normalize Boltzmann distribution

% Derive soft-maximizer
Ez = sum(qz.*z); % z* = E_q[z]
