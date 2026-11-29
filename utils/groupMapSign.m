function [muMap, sg, nIter] = groupMapSign(M, iCz)
% Sign-free group map for aligning subjects' GED maps.
%   M : subjects x channels, iCz : index of Cz
%   muMap : group map (positive at Cz), sg : +1/-1 per subject, nIter : iterations
M = M - mean(M, 2);
M = M ./ vecnorm(M, 2, 2);
[~, ~, Vp] = svd(M, 'econ');
sg = sign(M * Vp(:,1)); sg(sg == 0) = 1;
for nIter = 1:100
    muMap = mean(M .* sg, 1);
    sgNew = sign(M * muMap'); sgNew(sgNew == 0) = 1;
    if isequal(sgNew, sg), break; end
    sg = sgNew;
end
if muMap(iCz) < 0, muMap = -muMap; sg = -sg; end
end
