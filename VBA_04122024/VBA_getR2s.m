function R2s = VBA_getR2s(posterior,out)
% derives standard R2 per data channel
% function R2s = VBA_getR2s(posterior,out)
% IN:
%   - posterior/out: output structures of VBA_NLStateSpaceModel.m
% OUT:
%   - R2s: px1 vector of R2 values (where p is the number of rows in the
%   data matrix)

R2s = NaN(out.dim.p,1);
for i=1:out.dim.p
    indIn = (find(out.options.isYout(i,:)==0));
    y = vec(out.y(i,indIn));
    gx = vec(out.suffStat.gx(i,indIn));
    SS_tot = sum((y-mean(y)).^2);
    SS_err = sum((y-gx).^2);
    R2s(i) = 1-(SS_err/SS_tot);
end