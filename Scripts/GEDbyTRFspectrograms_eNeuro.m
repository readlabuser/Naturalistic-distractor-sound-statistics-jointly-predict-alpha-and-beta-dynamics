%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026

%% Housekeeping
clear
clc

% Set directory bases
base = './data2/';
base2 = './preprocessed2/';

% Grab files of interest
basedir = append(base2,'postGEIG/');
files = dir(basedir);
files = files(3:end);
addpath('./utils'); files = keepIncluded(files, pwd);

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
IDs = names(:,1:7);

% Get excluded indices
ex = [];
inc = setdiff(1:size(IDs,1),ex);
IDs = IDs(inc,:);

% Load GED/TRF data
load('./preprocessed2/GEDbyTRF_eNeuro.mat')

%% Projections & get spectrograms

% Loop through participants
for sub = 1:length(IDs)

    % Load dataset %
    % Loop ID
    tic
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to load
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
    load(str,'data')

    % Unpack vector
    wComp = trfFilter(trfGED(sub), IDs(sub,:), base2);

    % Filter and epoch
    data(1).filtType = "band";
    data(1).bWin = [0 3.5];
    data(1).fWin = [-0.5 0.9];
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
    [goodFgLoc, goodFgAbs] = digitEpochMap(data, All, goodBgAbs); %#ok<ASGLU>

    % Clip foreground
    fDat = double(data(1).erpFore);
    assert(all(goodFgLoc>=1 & goodFgLoc<=size(fDat,3)));
    fDat = fDat(:,:,goodFgLoc);
    erp = (mean(fDat,3));
    induced = fDat - erp;

    % Build wavelet parameters
    nsteps = 35;
    frange = [1 50];
    ncycles = [3 12];

    % Get evoked spectrogram
    ind = []; evo = [];
    [evo,f] = wavecwt((wComp' * erp)', data(1).fs, frange, ncycles, nsteps,'lin');
    evo = squeeze(abs(evo).^2);

    % Loop through trials
    parfor tr = 1:size(induced,3)
        % Get induced
        X = squeeze(induced(:,:,tr));
        X = wComp' * X;

        % Transform
        ind(tr,:,:) = wavecwt(X', data(1).fs, frange, ncycles, nsteps,'lin');
    end

    % Average
    ind = squeeze(mean(abs(ind).^2));

    % Trim
    trimIdx = find(t > -0.25 & t < 0.7);
    t = t(trimIdx);
    ind = ind(:,trimIdx);
    evo = evo(:,trimIdx);

    % Normalization idx
    baseIdx = t >= -0.25 & t < 0;

    % Export
    Evo(sub,:,:) = 10 * log10(evo ./ mean(evo(:,baseIdx),2));
    Ind(sub,:,:) = 10 * log10(ind ./ mean(ind(:,baseIdx),2));

end

%% Post process

% Get time
t = data(1).tFore;
t = t(trimIdx)

% Initialize figure
f0 = figure;

subplot(1,2,1)
contourf(t,f,squeeze(mean(Evo)),50,'linecolor','none')
colormap jet
box off
xticks([-0.2 : 0.2 : 0.7])
pbaspect([2 1 1])
colorbar
caxis([-3 3])

subplot(1,2,2)
contourf(t,f,squeeze(mean(Ind)),50,'linecolor','none')
colormap jet
box off
xticks([-0.2 : 0.2 : 0.7])
pbaspect([2 1 1])
colorbar
caxis([-0.2 0.2])
