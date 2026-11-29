%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026 and Laila Almotwaly 11/29/2026

% Housekeeping
clear
clc

% Set directory bases
base = './data2/';
base2 = './preprocessed2/';

% Grab files of interest
basedir = append(base2,'final/');
files = dir(basedir);
files = files(3:end);

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
IDs = names(:,1:7);

% Get excluded indices
load(fullfile(base2,'Exclude.mat'))
inc = setdiff(1:size(IDs,1),exclude);
IDs = IDs(inc,:);

% Prep parallel pool
nWrkrs = 8;

%% Process all data

% Intiialize group data structure
trfGED = struct();

% Loop through participants
for sub = 1:length(IDs)

    % Load dataset %
    % Loop ID
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to load
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'postGEIG/%s.mat'),data(1).ID);
    load(str);

    % Get foreground-only model predictions.
    foreOnly = stackDs;
    for tr = 1:numel(foreOnly)
        foreOnly{tr}(:, 1) = 0;
        wFore = squeeze(mdl.w(2, :, :)).';
    end
    fPred = mTRFpredict(foreOnly, eegDs, mdl);

    nT = length(fPred);
    C  = size(eegDs{1}, 2);

    T_min = min(cellfun(@(x) size(x,1), eegDs));
    eegT  = zeros(nT, C, T_min);
    foreT = zeros(nT, C, T_min);
    for tr = 1:nT
        eegT(tr,:,:)  = eegDs{tr}(1:T_min,:).';
        foreT(tr,:,:) = fPred{tr}(1:T_min,:).';
    end

    % Build ged params
    params.thresh = 2.31;
    params.gamma  = 1e-2;
    [V, L, Af, muS, muR] = ged(foreT, eegT, params);

    K      = 5;
    rng(sub);
    cvp    = cvpartition(nT, 'KFold', K);
    r2     = nan(K, 1);
    foldId = nan(nT, 1);
    for k = 1:K
        trIdx = training(cvp, k);
        teIdx = test(cvp, k);
        foldId(teIdx) = k;

        % Independent GEDs on the two partitions
        [Va, ~, ~, muSa, ~] = ged(foreT(trIdx,:,:), eegT(trIdx,:,:), params);
        [Vb, ~, ~, muSb, ~] = ged(foreT(teIdx,:,:), eegT(teIdx,:,:), params);

        map_a = (Va(:,1)' * muSa).';
        map_b = (Vb(:,1)' * muSb).';

        r2(k) = corr(map_a, map_b)^2;
    end

    proj  = (wFore.' * V(:,1)).';
    tLag  = mdl.t;

    trfGED(sub).S       = muS;
    trfGED(sub).R       = muR;
    trfGED(sub).V       = V;
    trfGED(sub).map     = V(:,1)' * muS;
    trfGED(sub).proj    = proj;
    trfGED(sub).erp     = wFore;
    trfGED(sub).t       = tLag;
    trfGED(sub).foldId  = foldId;
    trfGED(sub).r2      = r2;
    trfGED(sub).r2mean  = mean(r2);
    trfGED(sub).filp    = 0;

    fprintf('  nT=%d, T_min=%d, mean R^2(5-fold) = %.3f\n', nT, T_min, mean(r2));
end

nSub = numel(trfGED);
C    = numel(trfGED(1).map);

% Load channel locations
load('Chanlocs.mat')

iCz = find(strcmpi({chanlocs.labels}, 'Cz'), 1); assert(~isempty(iCz), 'no Cz in Chanlocs.mat');
muMap = groupMapSign(cat(1, trfGED(:).map), iCz);

for s = 1:nSub
    V_s   = trfGED(s).V;
    Smu_s = trfGED(s).S;
    erp_s = trfGED(s).erp;

    map_1  = V_s(:,1).' * Smu_s;
    proj_1 = (erp_s.' * V_s(:,1)).';

    r = corr(map_1.', muMap.');
    flipS = (r < 0);
    if flipS
        map_1  = -map_1;
        proj_1 = -proj_1;
        trfGED(s).V(:,1) = -trfGED(s).V(:,1);
    end

    trfGED(s).map   = map_1;
    trfGED(s).proj  = proj_1;
    trfGED(s).bestR = abs(r);
    trfGED(s).filp  = double(flipS);
end

fprintf('Topographic match: mean=%.3f, min=%.3f\n', ...
        mean([trfGED.bestR]), min([trfGED.bestR]));

projAll = cat(1, trfGED(:).proj);
tAxis   = trfGED(1).t;
projMu  = mean(projAll, 1);
projSE  = std(projAll, 0, 1) ./ sqrt(size(projAll,1));

save(fullfile(base2,'/GEDbyTRF_eNeuro.mat'), ...
    'trfGED','projAll','projMu','projSE','tAxis','-v7.3')

%% Figures

% Group-mean aligned TRF (mean ± SEM)
figure()
fill([tAxis fliplr(tAxis)], [projMu+projSE fliplr(projMu-projSE)], ...
     [0 0.4470 0.7410], 'EdgeColor','none', 'FaceAlpha', 0.3); hold on
plot(tAxis, projMu, 'LineWidth', 2, 'Color', [0 0.4470 0.7410])
xline(0,'k--'); yline(0,'k:')
xlabel('Lag (ms)'); ylabel('GED-projected TRF amplitude')
title(sprintf('Group-mean aligned TRF (n=%d, first component)', size(projAll,1)))
box off

mapAll   = cat(1, trfGED(:).map);
mapGroup = mean(zscore(mapAll,[],2), 1);

figure()
topoplot(zscore(mapGroup), chanlocs, 'electrodes','on','plotrad',0.65); hold on
colormap(bwr())
title(sprintf('Aligned topography (n = %d)', size(mapAll,1)))

r2kfold = [trfGED.r2mean].';
r2grp   = [trfGED.bestR].'.^2;

figure()
al_goodplot([r2kfold, r2grp], [1 2], 0.5, ...
    [0 0.4470 0.7410; 0.6350 0.0780 0.1840], 'left', [], [], 0.15);
xticks([1 2]); xticklabels({'K-fold','Group mean'})
ylabel('R^2'); ylim([0 1])
title('Topographic consistency')
box off
xlim([0.5 2.5])
