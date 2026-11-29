function [goodFgLoc, goodFgAbs] = digitEpochMap(data, All, goodBgAbs)
% Digit epochs of the good trials, mapped by marker.
%   goodFgLoc : indices into data(1).erpFore (3 per good complete trial)
%   goodFgAbs : absolute digit numbers (3*(trial-1) + digit position)
nOn = arrayfun(@(d) numel(d.backOn), data);
dTrialAbs = []; dDigit = [];
for b = 1:numel(data)
    comp = setdiff(1:nOn(b), data(b).badTrials);
    dTrialAbs = [dTrialAbs, repelem(All(sum(nOn(1:b-1)) + comp), 3)]; %#ok<AGROW>
    dDigit    = [dDigit, repmat(1:3, 1, numel(comp))]; %#ok<AGROW>
end
assert(numel(dTrialAbs) == size(data(1).erpFore,3), ...
    'digitEpochMap: %d digit epochs for %d complete trials x 3', size(data(1).erpFore,3), numel(dTrialAbs)/3);
goodFgLoc = find(ismember(dTrialAbs, goodBgAbs)).';
goodFgAbs = 3*(dTrialAbs(goodFgLoc).' - 1) + dDigit(goodFgLoc).';
end
