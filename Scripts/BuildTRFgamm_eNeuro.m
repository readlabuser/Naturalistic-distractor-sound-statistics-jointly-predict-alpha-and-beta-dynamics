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
basedir = append(base2,'final/');
files = dir(basedir);
files = files(4:end); % CHANGE LATER TO ADD OTHER FILES

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
% dates = names(:,11:16);
IDs = names(:,1:7);

% Get excluded indices
ex = [];
inc = setdiff(1:size(IDs,1),ex);
IDs = IDs(inc,:);

% Load GED/TRF data
load('./preprocessed2/GEDbyTRF_eNeuro.mat')

%% Get projections and build table 
 
% Initialize GAM table 
tbl = table([],[],[],[],[],[],[],[],'VariableNames', ...
      {'Subject','Trial','Time','Correct','TRF','Stat','Dist','ARStart'});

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

    % Grab trial labels and idx for bad eeg 
    % Process correct/incorrect trials
    data(1).digit = 1;
    data(1).blocks = 1:4;
    data(1).dir = base;
    data = processSNRTrials(data);
    crct = data(1).idx;

    % Check if previous version exists
    str = sprintf(append(base2,'postGEIG/%s.mat'),data(1).ID);
    load(str)

    % Unpack vector
    wComp = trfGED(sub).V(:);
    
    % Filter and epoch
    data(1).filtType = "band";
    data(1).bWin = [0 3.5];
    data(1).fWin = [-0.25 0.75];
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

    % Pre projection
    C = size(fDat,1); T = size(fDat,2); N = size(fDat,3);
    assert(numel(wComp)==C,'GED weight length mismatch');
    respTRF = zeros(T,N);
    baseIdx = t >= -0.25 & t < 0;

    % Loop through trials
    parfor tr = 1:N
        X = squeeze(fDat(:,:,tr)).';    
        X = X - mean(X,1);
        y = X * wComp;
        y = y - mean(y(baseIdx));
        respTRF(:,tr) = y;
    end

    % Align statistics for GAMM
    distFg = distAll(goodFgAbs);
    statFg = statAll(goodFgAbs);
    isCorrectFg = ismember(goodFgAbs, crct(:));

    % Safety
    assert(max(goodFgAbs) <= numel(distAll), 'goodFgAbs exceeds Distances length');
    assert(numel(distFg)==N && numel(statFg)==N && numel(isCorrectFg)==N, 'Alignment size mismatch');

    % Build long-format columns (trial-major with time within trial)
    subjCol  = repmat({IDs(sub,:)}, T*N, 1);
    trialCol = repelem(goodFgAbs(:), T, 1);         
    timeCol  = repmat(t(:), N, 1);
    corrCol  = repelem(double(isCorrectFg(:)), T, 1);
    trfCol   = respTRF(:);

    % Keep sign convention from your old code (negated stat/dist)
    statCol  = repelem(-statFg(:), T, 1);
    distCol  = repelem(distFg(:), T, 1);

    % Get Auto regressive start
    arCol    = repmat([1; zeros(T-1,1)], N, 1);

    % Export table
    smltbl = table(subjCol,trialCol,timeCol,corrCol,trfCol,statCol,distCol,arCol, ...
        'VariableNames', {'Subject','Trial','Time','Correct','TRF','Stat','Dist','ARStart'});
    tbl = [tbl; smltbl];

end

% Save necessary data
writetable(tbl, './preprocessed2/GEDgamByTRF_eNeuro.csv');
save('./preprocessed2/trfGEDtable_eNeuro.mat', 'tbl', '-v7.3');

%% Topographic projection

% Basic 
f0 = figure;
mu = mean(cat(1,trfGED(:).map))';
topoplot(mu,chanlocs)
colormap jet

%% Plot GAMM time series 

% Setup directory for R exports
rdir = append(base2,'R_exports/');

% Load R exports
trfR = readtable(append(rdir,'GED_TRF_curves_long.csv'));
ppcR = readtable(append(rdir,'GED_PPC_density_curves.csv'));

% Get stat levels and sort numerically
lvlStr = string(trfR.StatLevel);
lvlNum = str2double(lvlStr);
uLvl = unique(lvlNum(~isnan(lvlNum)));
uLvl = sort(uLvl,'ascend');

% Build blue -> dark blue palette
cLight = [0.90 0.72 0.76];   
cDark  = [0.6350 0.0780 0.1840]; 
w = linspace(0,1,numel(uLvl))';
monoBlue = cLight.*(1-w) + cDark.*w;

% Plot
f1 = figure;
hold on
for i = 1:numel(uLvl)

    % Get level-specific rows
    idx = lvlNum == uLvl(i);
    tt  = trfR.Time(idx);
    ff  = trfR.fit(idx);
    lo  = trfR.ci_lo(idx);
    hi  = trfR.ci_hi(idx);

    % Sort by time
    [tt,ord] = sort(tt);
    ff = ff(ord); lo = lo(ord); hi = hi(ord);

    % Plot CI and fit
    fill([tt; flipud(tt)], [lo; flipud(hi)], monoBlue(i,:), ...
         'FaceAlpha',0.20,'EdgeColor','none');
    plot(tt,ff,'color',monoBlue(i,:),'LineWidth',2.2);
end

% Basic formatting
plot([0 0],[-10 10],'--','color',[0.5 0.5 0.5 0.6],'LineWidth',1.5)
plot([min(trfR.Time) max(trfR.Time)],[0 0],'--','color',[0.5 0.5 0.5 0.6],'LineWidth',1.5)
box off
grid off
xlim([-0.25 0.70])
ylim([-0.4 0.4])
xlabel('Time (s)')
ylabel('TRF (a.u.)')
title('GAMM Fit by Stationarity')
lgd = legend({'','-1.69','','0.15','','0.97'})
lgd.Title.String = 'Stationarity Quantile';
pbaspect([2 1 1])


%% Plot PPC density check

% Split observed and replicated curves
curveType = string(ppcR.curve);
obs = ppcR(curveType=="obs",:);
rep = ppcR(curveType=="rep",:);

% Plot all replicated curves
f2 = figure;
hold on
uDraw = unique(rep.draw);

for d = 1:numel(uDraw)
    idx = rep.draw == uDraw(d);
    xd = rep.x(idx);
    yd = rep.density(idx);
    [xd,ord] = sort(xd);
    yd = yd(ord);

    % Light blue simulated draws
    plot(xd,yd,'-','color',cLight,'LineWidth',0.7);
end

% Plot observed curve on top
[xObs,ord] = sort(obs.x);
yObs = obs.density(ord);
plot(xObs,yObs,'-','color',cDark,'LineWidth',2.8);

% Basic formatting
box off
grid on
xlim([-10 10])
xticks([-10 : 5 :  10])
ylim([0 0.15])
yticks([0 : 0.05 :  0.15])
xlabel('TRF (a.u.)')
ylabel('Density')
title('Posterior Predictive Check')
axis square