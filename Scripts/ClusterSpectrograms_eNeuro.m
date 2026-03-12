%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026

% Housekeeping
clear
clc

% Set directory bases
base = './data2/';          % Change "data" to "data2" to process longer ISI recordings
base2 = './preprocessed2/'; % Same here

% Grab files of interest
basedir = append(base2,'postGEIG/');
files = dir(basedir);
files = files(5:end); % CHANGE LATER TO ADD OTHER FILES

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
% dates = names(:,11:16);
IDs = names(:,1:7);

% Get excluded indices
ex = [];
inc = setdiff(1:size(IDs,1),ex);
IDs = IDs(inc,:);

% Load GED/TRF data
load('./preprocessed2/AlphaBetaFOOOFclusters_eNeuro.mat')

% Unpack cluster indices of interest
w1 = results(1); w2 = results(2);
lA = intersect(w1.AlphaIDs,w1.Left);
rA = intersect(w1.AlphaIDs,w1.Right);
lB = intersect(w1.BetaIDs,w1.Left);
fB = intersect(w2.BetaIDs,setdiff(1:64,[lB ; 53])); % Left temporal electrodes and CPz

%% Projections & get spectrograms

% Initialize GAM table 
tbl = table([],[],[],[],[],[],[],[],[],[],'VariableNames', ...
    {'Subject','Trial','Time','lAlpha','rAlpha','lBeta','fBeta','Stat','Dist','ARStart'});

% Load sound statistics file
load('DistancesDigit_eNeuro.mat');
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
    goodFgAbs = reshape([3*goodBgAbs(:)-2, 3*goodBgAbs(:)-1, 3*goodBgAbs(:)].',[],1); % absolute
    goodFgLoc = reshape([3*bgLoc(:)-2,     3*bgLoc(:)-1,     3*bgLoc(:)].',[],1);     % local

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
    bidx = find(frex >= 15 & frex <= 30);

    % Pre projection
    C = size(induced,1); T = size(induced,2); N = size(induced,3);
    resplA = zeros(T,N); resprA = zeros(T,N);
    resplB = zeros(T,N); respfB = zeros(T,N);

    % Loop through trials
    parfor tr = 1:N
        % Get induced
        X = squeeze(induced(:,:,tr));    
        
        % Transform
        tmp = wavecwt(X', data(1).fs, frange, ncycles, nsteps,'lin');

        % Parse into clusters
        LA(tr,:,:) = squeeze(mean(abs(tmp(:,lA,:)).^2,2));  
        RA(tr,:,:) = squeeze(mean(abs(tmp(:,rA,:)).^2,2)); 
        LB(tr,:,:) = squeeze(mean(abs(tmp(:,lB,:)).^2,2));  
        FB(tr,:,:) = squeeze(mean(abs(tmp(:,fB,:)).^2,2));  

        % Clip into frequencies of interest for GAMM
        respla = squeeze(mean(abs(tmp(aidx,lA,:)).^2,[2 1]));
        respra = squeeze(mean(abs(tmp(aidx,rA,:)).^2,[2 1]));
        resplb = squeeze(mean(abs(tmp(bidx,lB,:)).^2,[2 1]));
        respfb = squeeze(mean(abs(tmp(bidx,fB,:)).^2,[2 1]));

        % Baseline normalize frequency specific activity
        baseIdx = find(t > -0.25 & t < 0);
        resplA(:,tr) = respla - mean(respla(baseIdx));
        resprA(:,tr) = respra - mean(respra(baseIdx));
        resplB(:,tr) = resplb - mean(resplb(baseIdx));
        respfB(:,tr) = respfb - mean(respfb(baseIdx));
        
    end

    % Average
    la = squeeze(mean(LA));
    ra = squeeze(mean(RA));
    lb = squeeze(mean(LB));
    fb = squeeze(mean(FB));

    % Trim
    trimIdx = find(t > -0.25 & t < 0.7);
    t = t(trimIdx);
    la = la(:,trimIdx);
    ra = ra(:,trimIdx);
    lb = lb(:,trimIdx);
    fb = fb(:,trimIdx);

    % Export spectrograms
    lAlpha(sub,:,:) = 10 * log10(la ./ mean(la,2));
    rAlpha(sub,:,:) = 10 * log10(ra ./ mean(ra,2));
    lBeta(sub,:,:) = 10 * log10(lb ./ mean(lb,2));
    fBeta(sub,:,:) = 10 * log10(fb ./ mean(fb,2));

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
    resplA = resplA(trimIdx,:); resplA = resplA(:);
    resprA = resprA(trimIdx,:); resprA = resprA(:);
    resplB = resplB(trimIdx,:); resplB = resplB(:);
    respfB = respfB(trimIdx,:); respfB = respfB(:);

    % Export table
    smltbl = table(subjCol,trialCol,timeCol,resplA,resprA,resplB,respfB,statCol,distCol,arCol, ...
        'VariableNames', {'Subject','Trial','Time','lAlpha','rAlpha','lBeta','fBeta','Stat','Dist','ARStart'});
    tbl = [tbl; smltbl];

end

% Save
writetable(tbl,'./preprocessed2/AlphaBetaGAMM_eNeuro.csv')
save('./preprocessed/ClustersSpectrograms_eNeuro.mat','-v7.3')

%% Post process

% prep
frex = linspace(frange(1),frange(2),nsteps);

% Subject averages
lAmu = squeeze(mean(lAlpha));
rAmu = squeeze(mean(rAlpha));
lBmu = squeeze(mean(lBeta));
fBmu = squeeze(mean(fBeta));

%% Basic figure

f0 = figure;

subplot(221)
contourf(t,frex,zscore(lAmu,0,2),30,'linecolor','none')
hold on
plot([0 0],[2 50],'--','color',[0.5 0.5 0.5],'linewidth',2)
title('Left Alpha')
colormap jet
box off
pbaspect([2 1 1])
xlabel('Time (s)')
ylabel('Frequency (Hz)')
colorbar
caxis([-2 2])

subplot(222)
contourf(t,frex,zscore(rAmu,0,2),30,'linecolor','none')
hold on
plot([0 0],[2 50],'--','color',[0.5 0.5 0.5],'linewidth',2)
title('Right Alpha')
colormap jet
box off
pbaspect([2 1 1])
xlabel('Time (s)')
ylabel('Frequency (Hz)')
colorbar
caxis([-2 2])

subplot(223)
contourf(t,frex,zscore(lBmu,0,2),30,'linecolor','none')
hold on
plot([0 0],[2 50],'--','color',[0.5 0.5 0.5],'linewidth',2)
title('Left Beta')
colormap jet
box off
pbaspect([2 1 1])
xlabel('Time (s)')
ylabel('Frequency (Hz)')
colorbar
caxis([-2 2])

subplot(224)
contourf(t,frex,zscore(fBmu,0,2),30,'linecolor','none')
hold on
plot([0 0],[2 50],'--','color',[0.5 0.5 0.5],'linewidth',2)
title('Frontal Beta')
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
bandOrder = ["lAlpha","rAlpha","lBeta","fBeta"];
bandNames = ["Left Alpha","Right Alpha","Left Beta","Frontal Beta"];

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
for b = 1:4

    subplot(2,2,b)
    hold on

    % Get cluster rows
    idxBand = string(gamm.Band) == bandOrder(b);

    % Alpha panels red, beta panels blue
    if b <= 2
        pal = monoRed;   % lAlpha, rAlpha
    else
        pal = monoBlue;  % lBeta, fBeta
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
    if b <= 2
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
lgd = legend({'',num2str(uLvl(1),'%0.2f'),'','0','',num2str(uLvl(end),'%0.2f')});
lgd.Title.String = 'Stationarity Quantile';
sgtitle('Conditional Effect of Stationarity (GAMM)')

% Save
saveas(f1,append(rdir,'AlphaBeta_StatEffect_GAMM.png'))
