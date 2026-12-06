function VBA_disp(str,options)
% Conditional display of a string or cell array of strings.

% Initialize the verbosity option if unspecified.
if nargin < 2 || ~isstruct(options) || ...
        ~isfield(options,'verbose')
    verbose = 1;
else
    verbose = options.verbose;
end

% Conditional display function.
if verbose
    if iscell(str)
        n = length(str);
        for i = 1:n
            disp(str{i});
        end
    else
        disp(str);
    end
end

end