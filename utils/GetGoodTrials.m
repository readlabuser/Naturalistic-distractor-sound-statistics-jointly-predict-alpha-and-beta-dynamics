function [All,Bad,missing] = GetGoodTrials(data)

% This function outputs two arrays of indices, All & Bad. All includes
% indices for all the non-missing trials of every subject. Bad
% includes, from those selected available trials, all those with a uV
% threshold below the 95th percentile.
%
% As a result, the intersection (idx = intersect(All,Bad)) provides indices
% for every good & available trial. This can be used to index trial
% type as well speech sounds for calculating temporal response
% functions.
%
% Written Tylor J Harlow 2/4/2025

% Setup idx
All = 1:600;
missing = [];

% Clear badTrials
for i = 1:length(data)
    data(i).badTrials = [];

    % Get difference
    d = 150 - length(data(i).backOn);

    if d == 0

        % Move on
        continue

    elseif (i == 1) & (d ~= 0)

        % Send off bad Trials
        if d > 75
            missing = cat(2,missing,1:150); % If a lot remove all trials
        else
            missing = cat(2,missing,(150 - d + 1:150) + (i - 1) * 150);  % If less assume recording cut out
        end

    elseif (i ~= 1) & (d ~= 0)

        % Send off bad Trials
        missing = cat(2,missing,(1:d) + (i - 1) * 150); % For later blocks assume delayed recording onset

    end
end

% Remove missing trials from good trials idx
All(missing) = [];

% Find trial maximums
m = max(max(abs(data(1).erpBack)));
m = zscore(m);

% Find trials above
Bad = find(m > 1.645);

end
