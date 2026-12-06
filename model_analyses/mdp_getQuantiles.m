function [DT,CR,DR,PC,N] = mdp_getQuantiles(dt,cr,dr,pc,qs)
% obtain dt-quantiles of outcome variables 
% function [DT,CR,DR,PC,N] = mdp_getQuantiles(dt,cr,dr,pc,qs)
% This function first identifies the quantiles of decision times, having
% separated evidence conditions (default-congruent versus
% default-incongruent). Then, it evaluates the mean decision time, correct
% response rate, default response rate and reported confidence level for
% each dt-quantile.
% IN:
%   - dt: (Nx2) matrix of trial-by-trial decision times (for both
%   default-congruent and default-incongruent evidence conditions).
%   - cr: (Nx2) matrix of trial-by-trial correctness
%   - dr: (Nx2) matrix of trial-by-trial compliance with the default
%   - pc: (Nx2) matrix of trial-by-trial reported confidence level
%   - qs: (px1) vector of percentage thresholds for percentiles
% OUT:
%   - DT: (px2) matrix of quantile-by-quantile decision times
%   - CR: (px2) matrix of quantile-by-quantile correctness
%   - DR: (px2) matrix of quantile-by-quantile compliance with the default
%   - PC: (px2) matrix of quantile-by-quantile reported confidence level


p = length(qs)-1;
DT = NaN(p,2);
CR = NaN(p,2);
DR = NaN(p,2);
PC = NaN(p,2);
N = NaN(p,2); % nb of data points
for i=1:2 % default-congruent evidence versus default-incongruent evidence
    qts = prctile(dt(:,i),qs);
    for j=1:p % loop through bins
        ind = find(dt(:,i)>=qts(j)&dt(:,i)<=qts(j+1)); % trials that belong to j^th quantile
        DT(j,i) = mean(dt(ind,i),1,'omitnan'); % mean decision time
        CR(j,i) = mean(cr(ind,i),1,'omitnan'); % mean correct response rate
        DR(j,i) = mean(dr(ind,i),1,'omitnan'); % mean default response rate
        PC(j,i) = mean(pc(ind,i),1,'omitnan'); % mean confidence report
        N(j,i) = length(ind); % nb of data points within the j^th bin
    end
end


