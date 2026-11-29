%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026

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

% Load GED/TRF data
load('./preprocessed2/AlphaBetaFOOOFclusters_eNeuro.mat')

% Unpack cluster indices of interest
w1 = results(1); w2 = results(2);
lA = w1.AlphaIDs; lB = w1.BetaIDs;
CL = load('Chanlocs.mat','chanlocs');
lA = lA(~endsWith(lower({CL.chanlocs(lA).labels}),'z'));

% Load GED/TRF data
load('./preprocessed2/GEDbyTRF_eNeuro.mat')

%% Get projections and build table

% Initialize GAM table
tbl = table([],[],[],[],[],[],'VariableNames', ...
    {'Subject','Alpha','Beta','N300','Trial','Digit'});

% Loop through participants
for sub = 1:size(IDs,1)

    % Load dataset %
    % Loop ID
    tic
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to load
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
    load(str,'data');

    % Unpack vector
    wComp = trfFilter(trfGED(sub), IDs(sub,:), base2);

    % Filter and epoch
    data(1).epoch = "both";
    data(1).bWin = [3 3.5];
    data(1).fWin = [-0.75 1];
    data = epoch(data);
    t = data(1).tFore;

    % Good background IDs (absolute trial labels)
    [All,Bad,~] = GetGoodTrials(data);
    goodBgAbs = setdiff(All,Bad,'stable');

    % Map absolute good trial IDs -> LOCAL index in All (this is epoch index base)
    [tf, bgLoc] = ismember(goodBgAbs, All);
    bgLoc = bgLoc(tf);
    goodBgAbs = goodBgAbs(tf);

    % Foreground indices in erpFore local space
    [goodFgLoc, goodFgAbs] = digitEpochMap(data, All, goodBgAbs);

    % Clip foreground
    fDat = double(data(1).erpFore);
    assert(all(goodFgLoc>=1 & goodFgLoc<=size(fDat,3)));
    fDat = fDat(:,:,goodFgLoc);
    induced = fDat - mean(fDat,3);

    % Build wavelet parameters
    nsteps = 35;
    frange = [1 50];
    ncycles = [3 12];
    frex = linspace(frange(1),frange(2),nsteps);

    % Get frequencies indices
    aidx = find(frex >= 7 & frex <= 13);
    bidx = find(frex >= 15 & frex <= 25);

    % Pre projection
    C = size(fDat,1); T = size(fDat,2); N = size(fDat,3);
    baseIdx = t >= -0.25 & t < 0;

    % Time windows of interest
    aWin = find(t > 0.5);
    bWin = find(t > 0 & t < 0.25);
    nWin = find(t > 0.25 & t < 0.5);

    % Loop through trials
    LA = []; LB = []; N3 = [];
    parfor tr = 1:N

        % Get induced
        X = squeeze(induced(:,:,tr));

        % Transform
        tmp = wavecwt(X', data(1).fs, frange, ncycles, nsteps,'lin');

        % Parse into clusters
        respla = squeeze(mean(abs(tmp(aidx,lA,:)).^2,[2 1]));
        resplb = squeeze(mean(abs(tmp(bidx,lB,:)).^2,[2 1]));
        respla = respla - mean(respla(baseIdx));
        resplb = resplb - mean(resplb(baseIdx));

        % Get foreground response
        X = squeeze(fDat(:,:,tr)).';
        X = X - mean(X,1);
        y = X * wComp;
        y = y - mean(y(baseIdx));

        % Snatch responses of interest
        LA(tr) = mean(respla(aWin));
        LB(tr) = mean(resplb(bWin));
        N3(tr) = mean(y(nWin));

    end

    % Build long-format columns (trial-major with time within trial)
    subjCol  = repmat({IDs(sub,:)}, N, 1);

    % Export table
    trialCol = ceil(goodFgAbs(:)/3);
    digitCol = mod(goodFgAbs(:)-1, 3) + 1;
    smltbl = table(subjCol,LA(:),LB(:),N3(:),trialCol,digitCol, ...
        'VariableNames', {'Subject','Alpha','Beta','N300','Trial','Digit'});
    tbl = [tbl; smltbl];

end

% Save important stuff
writetable(tbl,'./preprocessed2/AlphaBetN300_eNeuro.csv')
save('./preprocessed2/AlphaBetaN300_eNeuro.mat','-v7.3')

%% Setup regression

% Make Subject categorical (this is the grouping variable in the model)
tbl.Subject = categorical(tbl.Subject);

% Formulas
tbl.Trial = categorical(tbl.Trial);
tbl.zBeta = (tbl.Beta - mean(tbl.Beta,'omitnan')) ./ std(tbl.Beta,'omitnan');
tbl.zN300 = (tbl.N300 - mean(tbl.N300,'omitnan')) ./ std(tbl.N300,'omitnan');
f1 = 'N300 ~ 1 + Digit + zBeta + (1|Subject) + (1|Trial)';
f2 = 'Alpha ~ 1 + Digit + zN300 + zBeta + (1|Subject) + (1|Trial)';

% Fit GLME models with Gaussian identity
mdl1 = fitglme(tbl, f1, ...
    'Distribution','Normal', ...
    'Link','identity', ...
    'FitMethod','Laplace');

mdl2 = fitglme(tbl, f2, ...
    'Distribution','Normal', ...
    'Link','identity', ...
    'FitMethod','Laplace');

fprintf('\n===== REPRODUCTION (eNeuro Table 4 models, original fixed windows) =====\n');
disp(mdl1); disp(mdl2)

T4 = table();
for m = {mdl1, mdl2}
    c = m{1}.Coefficients; ci = coefCI(m{1});
    for k = 2:numel(c.Name)
        T4 = [T4; {string(m{1}.ResponseName), string(c.Name{k}), c.Estimate(k), ci(k,1), ci(k,2), ...
            c.tStat(k), c.pValue(k), m{1}.ModelCriterion.AIC, m{1}.ModelCriterion.BIC}]; %#ok<AGROW>
    end
end
T4.Properties.VariableNames = {'Outcome','Predictor','Estimate','CI_low','CI_high','t','p','AIC','BIC'};
disp(T4);

save('./preprocessed2/AlphaBetaN300_eNeuro_models.mat','mdl1','mdl2','T4','-v7.3')
