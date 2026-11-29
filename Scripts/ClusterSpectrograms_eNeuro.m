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

files = dir(fullfile(base2,'final','sub_*.mat')); names = sort({files.name});
load(fullfile(base2,'Exclude.mat'),'exclude')
IDs = char(erase(names(setdiff(1:numel(names), exclude)), '.mat'));

% Load GED/TRF data
load('./preprocessed2/AlphaBetaFOOOFclusters_eNeuro.mat')

% Unpack cluster indices of interest
aROI = results(1).AlphaIDs; bROI = results(1).BetaIDs;
aROIL = intersect(aROI, results(1).Left); aROIR = intersect(aROI, results(1).Right);
bROIL = intersect(bROI, results(1).Left); bROIR = intersect(bROI, results(1).Right);
Lc = load('Chanlocs.mat','chanlocs'); mid = find(endsWith(lower({Lc.chanlocs.labels}),'z'));
aROIL = setdiff(aROIL, mid); aROIR = setdiff(aROIR, mid); bROIL = setdiff(bROIL, mid); bROIR = setdiff(bROIR, mid);

%% Projections & get spectrograms

% Initialize GAM table
tbl = table([],[],[],[],[],[],[],[],[],[],[],[],'VariableNames', ...
    {'Subject','Trial','Time','Alpha','AlphaL','AlphaR','Beta','BetaL','BetaR','Stat','Dist','ARStart'});

% Load sound statistics file
load('./preprocessed2/DistancesDigit_eNeuro.mat');
m = m'; v = v';
distAll = m(:);
statAll = v(:);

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

     % Filter and epoch
    data(1).filtType = "band";
    data(1).bWin = [0 3.5];
    data(1).fWin = [-0.75 1.00];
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
    erp = (mean(fDat,3));
    induced = fDat - erp;

    % Build wavelet parameters
    nsteps = 35;
    frange = [1 50];
    ncycles = [3 12];
    frex = linspace(frange(1),frange(2),nsteps);

    % Get frequencies indices
    aidx = find(frex >= 7 & frex <= 13);
    bidx = find(frex >= 15 & frex <= 25);

    % Pre projection
    C = size(induced,1); T = size(induced,2); N = size(induced,3);
    respA = zeros(T,N); respB = zeros(T,N); respAL = zeros(T,N); respAR = zeros(T,N); respBL = zeros(T,N); respBR = zeros(T,N);

    % Loop through trials
    parfor tr = 1:N
        % Get induced
        X = squeeze(induced(:,:,tr));

        % Transform
        tmp = wavecwt(X', data(1).fs, frange, ncycles, nsteps,'lin');

        % Parse into clusters
        SA(tr,:,:) = squeeze(mean(abs(tmp(:,aROI,:)).^2,2));
        SAL(tr,:,:) = squeeze(mean(abs(tmp(:,aROIL,:)).^2,2));
        SAR(tr,:,:) = squeeze(mean(abs(tmp(:,aROIR,:)).^2,2));
        SB(tr,:,:) = squeeze(mean(abs(tmp(:,bROI,:)).^2,2));
        SBL(tr,:,:) = squeeze(mean(abs(tmp(:,bROIL,:)).^2,2));
        SBR(tr,:,:) = squeeze(mean(abs(tmp(:,bROIR,:)).^2,2));

        % Clip into frequencies of interest for GAMM
        respa = squeeze(mean(abs(tmp(aidx,aROI,:)).^2,[2 1]));
        respal = squeeze(mean(abs(tmp(aidx,aROIL,:)).^2,[2 1]));
        respar = squeeze(mean(abs(tmp(aidx,aROIR,:)).^2,[2 1]));
        respb = squeeze(mean(abs(tmp(bidx,bROI,:)).^2,[2 1]));
        respbl = squeeze(mean(abs(tmp(bidx,bROIL,:)).^2,[2 1]));
        respbr = squeeze(mean(abs(tmp(bidx,bROIR,:)).^2,[2 1]));

        % Baseline normalize frequency specific activity
        baseIdx = find(t > -0.25 & t < 0);
        respA(:,tr) = respa - mean(respa(baseIdx));
        respAL(:,tr) = respal - mean(respal(baseIdx));
        respAR(:,tr) = respar - mean(respar(baseIdx));
        respB(:,tr) = respb - mean(respb(baseIdx));
        respBL(:,tr) = respbl - mean(respbl(baseIdx));
        respBR(:,tr) = respbr - mean(respbr(baseIdx));

    end

    % Average
    sa = squeeze(mean(SA)); sb = squeeze(mean(SB)); sal = squeeze(mean(SAL)); sar = squeeze(mean(SAR));
    sbl = squeeze(mean(SBL)); sbr = squeeze(mean(SBR));
    clear SA SB SAL SAR SBL SBR

    % Trim
    trimIdx = find(t > -0.25 & t < 0.7);
    t = t(trimIdx);
    sa = sa(:,trimIdx); sb = sb(:,trimIdx); sal = sal(:,trimIdx); sar = sar(:,trimIdx); sbl = sbl(:,trimIdx); sbr = sbr(:,trimIdx);

    % Export spectrograms
    AlphaSpec(sub,:,:) = 10 * log10(sa ./ mean(sa,2));
    AlphaLSpec(sub,:,:) = 10 * log10(sal ./ mean(sal,2));
    AlphaRSpec(sub,:,:) = 10 * log10(sar ./ mean(sar,2));
    BetaSpec(sub,:,:)  = 10 * log10(sb ./ mean(sb,2));
    BetaLSpec(sub,:,:) = 10 * log10(sbl ./ mean(sbl,2));
    BetaRSpec(sub,:,:) = 10 * log10(sbr ./ mean(sbr,2));

    % Align statistics for GAMM table
    T = length(t);
    distFg = distAll(goodFgAbs);
    statFg = statAll(goodFgAbs);

    % Build long-format columns (trial-major with time within trial)
    subjCol  = repmat({IDs(sub,:)}, T*N, 1);
    trialCol = repelem(goodFgAbs(:), T, 1);
    timeCol  = repmat(t(:), N, 1);

    % Keep sign convention from your old code (negated stat/dist)
    statCol  = repelem(-statFg(:), T, 1);
    distCol  = repelem(distFg(:), T, 1);

    % Get Auto regressive start
    arCol    = repmat([1; zeros(T-1,1)], N, 1);

    % Trim collapsed responses
    respA = respA(trimIdx,:); respA = respA(:);
    respAL = respAL(trimIdx,:); respAL = respAL(:);
    respAR = respAR(trimIdx,:); respAR = respAR(:);
    respB = respB(trimIdx,:); respB = respB(:);
    respBL = respBL(trimIdx,:); respBL = respBL(:);
    respBR = respBR(trimIdx,:); respBR = respBR(:);

    % Export table
    smltbl = table(subjCol,trialCol,timeCol,respA,respAL,respAR,respB,respBL,respBR,statCol,distCol,arCol, ...
        'VariableNames', {'Subject','Trial','Time','Alpha','AlphaL','AlphaR','Beta','BetaL','BetaR','Stat','Dist','ARStart'});
    tbl = [tbl; smltbl];

end

% Save
writetable(tbl,'./preprocessed2/AlphaBetaGAMM_eNeuro.csv')
save('./preprocessed2/ClustersSpectrograms_eNeuro.mat','-v7.3')
save('./preprocessed2/SpectrogramsGroup_eNeuro.mat','AlphaSpec','AlphaLSpec','AlphaRSpec','BetaSpec','BetaLSpec','BetaRSpec', ...
    't','frange','nsteps','aROIL','aROIR','bROIL','bROIR')

%% Post process

% prep
frex = linspace(frange(1),frange(2),nsteps);

% Subject averages
Amu = squeeze(mean(AlphaSpec)); Bmu = squeeze(mean(BetaSpec));

%% Basic figure

f0 = figure;

subplot(211)
contourf(t,frex,zscore(Amu,0,2),30,'linecolor','none')
hold on
plot([0 0],[2 50],'--','color',[0.5 0.5 0.5],'linewidth',2)
title('Alpha ROI')
colormap jet
box off
pbaspect([2 1 1])
xlabel('Time (s)')
ylabel('Frequency (Hz)')
colorbar
caxis([-2 2])

subplot(212)
contourf(t,frex,zscore(Bmu,0,2),30,'linecolor','none')
hold on
plot([0 0],[2 50],'--','color',[0.5 0.5 0.5],'linewidth',2)
title('Beta ROI')
colormap jet
box off
pbaspect([2 1 1])
xlabel('Time (s)')
ylabel('Frequency (Hz)')
colorbar
caxis([-2 2])

%% Post R GAMM figures

% Setup directory for R exports
rdir = append(base2,'R_exports/');

% Load R GAMM exports
gamm = readtable(append(rdir,'AlphaBeta_Stat_effect_curves_long.csv'));

% Setup desired cluster order
bandOrder = ["Alpha","Beta"];
bandNames = ["Alpha ROI","Beta ROI"];

% Get level values and sort numerically
lvlNum = str2double(string(gamm.Level));
uLvl = unique(lvlNum(~isnan(lvlNum)));
uLvl = sort(uLvl,'ascend');

% Build red palette for alpha (left/right alpha)
cLightR = [0.90 0.72 0.76];
cDarkR  = [0.6350 0.0780 0.1840];
w = linspace(0,1,numel(uLvl))';
monoRed = cLightR.*(1-w) + cDarkR.*w;

% Build blue palette for beta (left/frontal beta)
cLightB = [0.78 0.88 0.96];
cDarkB  = [0.0000 0.4470 0.7410];
monoBlue = cLightB.*(1-w) + cDarkB.*w;

% Plot
f1 = figure;
for b = 1:numel(bandOrder)

    subplot(numel(bandOrder),1,b)
    hold on

    % Get cluster rows
    idxBand = string(gamm.Band) == bandOrder(b);

    % Alpha panels red, beta panels blue
    if b == 1
        pal = monoRed;
    else
        pal = monoBlue;
    end

    % Loop through stationarity levels
    for k = 1:numel(uLvl)

        idx = idxBand & (lvlNum == uLvl(k));

        % Grab time series and sort
        tt = gamm.Time(idx);
        ff = gamm.fit(idx);
        lo = gamm.ci_lo(idx);
        hi = gamm.ci_hi(idx);
        [tt,ord] = sort(tt);
        ff = ff(ord); lo = lo(ord); hi = hi(ord);

        % Plot confidence interval and mean fit
        fill([tt; flipud(tt)], [lo; flipud(hi)], pal(k,:), ...
            'FaceAlpha',0.20,'EdgeColor','none');
        plot(tt,ff,'color',pal(k,:),'LineWidth',2.2);
    end

    % Basic formatting
    plot([0 0],[-10 10],'--','color',[0.5 0.5 0.5 0.6],'LineWidth',1.5)
    plot([min(gamm.Time) max(gamm.Time)],[0 0],'--','color',[0.5 0.5 0.5 0.6],'LineWidth',1.5)
    box off
    grid off
    xlim([-0.25 0.70])
    if b == 1
        ylim([-1.25 0.5])
        yticks([-1:0.5:0.5])
    else
        ylim([-0.25 0.1])
        yticks([-0.2:0.1:0.1])
    end
    xlabel('Time (s)')
    ylabel('Power (|\muV|^2)')
    title(char(bandNames(b)))
    pbaspect([2 1 1])

end

% One legend for all panels
lgd = legend({'',num2str(uLvl(1),'%0.2f'),'',num2str(uLvl(2),'%0.2f'),'',num2str(uLvl(end),'%0.2f')});
lgd.Title.String = 'Stationarity Quantile';
sgtitle('Conditional Effect of Stationarity (GAMM)')

% Save
