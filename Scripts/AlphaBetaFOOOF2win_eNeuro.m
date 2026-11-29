%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026 and Laila Almotwaly 11/29/2026

%% Housekeeping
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

% % Get excluded indices
load(fullfile(base2,'Exclude.mat'))

% Get reduced
inc = setdiff(1:size(IDs,1),exclude);
IDs = IDs(inc,:);

fooofFile = './preprocessed2/AlphaBetaFOOOF_eNeuro.mat';
% Prep python version
pe = pyenv('Version','/opt/anaconda3/envs/DIN/bin/python', ...
            'ExecutionMode','OutOfProcess') ;

%% Process all data

% Compute spectrums on induced data
induced = 1;
rmv1oof = 1;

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
    chanlocs = data(1).EEG.chanlocs;
    data(1).epoch = "both";
    data(1).bWin = [-0.50  3.50];
    data(1).fWin = [-0.10  0.10];
    data = epoch(data);

    % Get time windows of interest
    t = data(1).tBack;
    tWin = [0 0.7; 0.7 3.0];
    tBase = find(t < 0);
    tIdx1 = find(t > 0 & t <= 0.7);
    tIdx2 = find(t > 0.7 & t <= 3.0);

    % Grab bad trials
    [All,Bad,~] = GetGoodTrials(data);
    good = setdiff(All,Bad);

    % Keep or and map to eeg
    trials = 1:600;
    trials_orig = trials(ismember(trials,good));
    [inAll,trials_eeg] = ismember(trials_orig,All);
    trials_orig = trials_orig(inAll);
    trials_eeg  = trials_eeg(inAll);

    % Grab background activity
    back = double(data(1).erpBack);
    back = back(:,:,trials_eeg);

    % Remove erp?
    if induced
        back = back - mean(back,3);
    end

    % Setup multitaper parameters
    Tb = length(tBase) / data(1).fs;
    T1 = length(tIdx1) / data(1).fs;
    T2 = length(tIdx2) / data(1).fs;
    df = 5;
    nwb = Tb * df / 2;
    nw1 = T1 * df / 2;
    nw2 = T2 * df / 2;

    % Loop through trials (parallel)
    freqs = linspace(1,50,491);
    frex = freqs;

    % Loop through trials & get welch
    nTr = size(back,3);
    nF  = numel(freqs);
    nC  = size(back,1);
    psdsb = zeros(nTr,nF,nC);
    psds1 = zeros(nTr,nF,nC);
    psds2 = zeros(nTr,nF,nC);
    for tr = 1:size(back,3)
        tmp = squeeze(back(:,:,tr))';
        [psdsb(tr,:,:),hz] = pmtm(tmp(tBase,:),nwb,freqs,data(1).fs);
        [psds1(tr,:,:),hz] = pmtm(tmp(tIdx1,:),nw1,freqs,data(1).fs);
        [psds2(tr,:,:),~] = pmtm(tmp(tIdx2,:),nw2,freqs,data(1).fs);
    end

    % Get average
    base = squeeze(mean(psdsb))';
    mu1 = squeeze(mean(psds1))';
    mu2 = squeeze(mean(psds2))';

    % Detrend with fooof?
    if rmv1oof
        settings = struct();
        settings.aperiodic_mode = 'knee';
        for ch = 1:64
            mdlb = fooof(hz,base(ch,:)',[1 40],settings,1);
            mdl1 = fooof(hz,mu1(ch,:)',[1 40],settings,1);
            mdl2 = fooof(hz,mu2(ch,:)',[1 40],settings,1);

            apb(sub,ch,:) = mdlb.ap_fit;
            ap(sub,1,ch,:) = mdl1.ap_fit;
            ap(sub,2,ch,:) = mdl2.ap_fit;
            apParB(sub,ch,:)  = mdlb.aperiodic_params;
            apPar(sub,1,ch,:) = mdl1.aperiodic_params;
            apPar(sub,2,ch,:) = mdl2.aperiodic_params;

            tmpb(ch,:) = mdlb.fooofed_spectrum;
            tmp1(ch,:) = mdl1.fooofed_spectrum;
            tmp2(ch,:) = mdl2.fooofed_spectrum;
        end
        base = tmpb;
        mu1 = tmp1;
        mu2 = tmp2;
        hz = mdl1.freqs;
    end

    % Get spectrum
    tmpb = base - squeeze(apb(sub,:,:));
    tmp1 = mu1 - squeeze(ap(sub,1,:,:));
    tmp2 = mu2 - squeeze(ap(sub,2,:,:));

    % SHip out
    MuB(sub,:,:) = tmpb;
    Mu(sub,1,:,:) = tmp1;
    Mu(sub,2,:,:) = tmp2;

    % Finished
    fprintf('finished %s in %0.1f minutes\n',IDs(sub,:),toc / 60);

end

% Save fooofed spectrums
save(fooofFile,'hz','Mu','MuB','ap','apb','apPar','apParB','-v7.3')

%% Basic topographic maps & clustering

% Ensure channel locations
clear
clc
clustFile = './preprocessed2/AlphaBetaFOOOFclusters_eNeuro.mat';
load('./preprocessed2/AlphaBetaFOOOF_eNeuro.mat')
load('Chanlocs.mat')

% Define colormap
color = [0      0.4470 0.7410;
         0.6350 0.0780 0.1840];

% Alpha & beta windows
tWin = [0 0.7 ; 0.7 3.0];
A = [7  13];
B = [15 25];
aMask = hz >= A(1) & hz <= A(2);
bMask = hz >= B(1) & hz <= B(2);

alphaW = squeeze(sum(Mu(:,:,:,aMask),4));
betaW  = squeeze(sum(Mu(:,:,:,bMask),4));
alphaF = squeeze(mean(alphaW,2));
betaF  = squeeze(mean(betaW,2));
Xa = zscore(alphaF'); Xb = zscore(betaF');
nSub = size(Mu,1); nCh = numel(chanlocs);

KList = 3:8; rng(3);
eA = evalclusters(Xa,'kmeans','silhouette','KList',KList); Ka = eA.OptimalK;
eB = evalclusters(Xb,'kmeans','silhouette','KList',KList); Kb = eB.OptimalK;

niter = 2000; Aclusts = zeros(niter,nCh); Bclusts = zeros(niter,nCh);
for it = 1:niter
    aIdx = kmeans(Xa,Ka); bIdx = kmeans(Xb,Kb);
    apow = arrayfun(@(k) mean(alphaF(:,aIdx==k),'all'), 1:Ka);
    bpow = arrayfun(@(k) mean(betaF(:,bIdx==k),'all'),  1:Kb);
    [~,aIds] = sort(apow,'ascend'); [~,bIds] = sort(bpow,'ascend');
    for k = 1:Ka, Aclusts(it, aIdx==aIds(k)) = k; end
    for k = 1:Kb, Bclusts(it, bIdx==bIds(k)) = k; end
end
Am = find(mode(Aclusts,1) == Ka)';
Bm = find(mode(Bclusts,1) == Kb)';

nBoot = 1000; inclA = zeros(1,nCh); inclB = zeros(1,nCh); rng(1234);
for bb = 1:nBoot
    s = randi(nSub,1,nSub);
    a = kmeans(zscore(alphaF(s,:)'),Ka,'Replicates',20);
    b = kmeans(zscore(betaF(s,:)'), Kb,'Replicates',20);
    [~,ta] = max(arrayfun(@(k) mean(alphaF(s,a==k),'all'), 1:Ka));
    [~,tb] = max(arrayfun(@(k) mean(betaF(s,b==k),'all'),  1:Kb));
    inclA = inclA + (a==ta)'; inclB = inclB + (b==tb)';
end
inclA = inclA/nBoot; inclB = inclB/nBoot;

lab = {chanlocs.labels};
fprintf('\nAlpha: k = %d (silhouette), ROI = %d channels: %s\n', Ka, numel(Am), strjoin(lab(Am),' '));
fprintf('       mean bootstrap stability %.2f\n', mean(inclA(Am)));
fprintf('Beta:  k = %d (silhouette), ROI = %d channels: %s\n', Kb, numel(Bm), strjoin(lab(Bm),' '));
fprintf('       mean bootstrap stability %.2f\n', mean(inclB(Bm)));

Y = cell2mat({chanlocs.Y}.'); L = find(Y > 0); R = find(Y < 0);
Aml = intersect(Am,L); Amr = intersect(Am,R); Bml = intersect(Bm,L); Bmr = intersect(Bm,R);

aWin = squeeze(mean(alphaW(:,:,Am),3)); bWin = squeeze(mean(betaW(:,:,Bm),3));
[~,pAw,~,sAw] = ttest(aWin(:,1), aWin(:,2)); [~,pBw,~,sBw] = ttest(bWin(:,1), bWin(:,2));
[pS,o] = sort([pAw pBw]); q = min(1, pS .* 2 ./ (1:2)); q(1) = min(q(1),q(2)); pBH = zeros(1,2); pBH(o) = q;
fprintf('\nWindow 1 vs 2 (paired t, uncorrected p | BH p):\n');
fprintf('  alpha ROI: t(%d) = %.2f, p = %.4f | p_BH = %.4f\n', sAw.df, sAw.tstat, pAw, pBH(1));
fprintf('  beta ROI:  t(%d) = %.2f, p = %.4f | p_BH = %.4f\n', sBw.df, sBw.tstat, pBw, pBH(2));

clusters = struct('alpha',Am,'beta',Bm,'Ka',Ka,'Kb',Kb,'KList',KList, ...
    'silA',eA.CriterionValues,'silB',eB.CriterionValues,'inclA',inclA,'inclB',inclB, ...
    'stabA',mean(inclA(Am)),'stabB',mean(inclB(Bm)), ...
    'rule','eNeuro Sep 2026 method: periodic AUC averaged over both windows, silhouette k (3-8), top-power cluster, mode-voting consensus');

for win = 1:2
    wlab = sprintf('%0.1f-%0.1f s', tWin(win,1), tWin(win,2));
    figure;
    subplot(131)
    topoplot(zscore(mean(alphaW(:,win,:),1)),chanlocs,'electrodes','on','plotrad',0.65); hold on
    topoplot([],chanlocs,'style','blank','plotrad',0.65,'plotchans',Am,'emarkersize',14,'interplimits','head')
    title(sprintf('Alpha periodic power %s',wlab)); colormap jet; cb = colorbar; cb.Label.String = 'z-score';
    subplot(132)
    topoplot(zscore(mean(betaW(:,win,:),1)),chanlocs,'electrodes','on','plotrad',0.65); hold on
    topoplot([],chanlocs,'style','blank','plotrad',0.65,'plotchans',Bm,'emarkersize',14,'interplimits','head')
    title(sprintf('Beta periodic power %s',wlab)); colormap jet; cb = colorbar; cb.Label.String = 'z-score';
    subplot(133)
    topoplot(abs(squeeze(nanmean(apPar(:,win,:,end)))),chanlocs,'electrodes','on','plotrad',0.65)
    title(sprintf('|Aperiodic Exponent| (%s)', wlab)); colormap jet; clim([0 2]); cb = colorbar; cb.Label.String = 'exponent';

    if ~isempty(Aml) && ~isempty(Amr), [~,pa,~,st] = ttest(mean(alphaW(:,win,Aml),3), mean(alphaW(:,win,Amr),3)); at = [st.tstat pa]; else, at = [NaN NaN]; end
    if ~isempty(Bml) && ~isempty(Bmr), [~,pb,~,st] = ttest(mean(betaW(:,win,Bml),3), mean(betaW(:,win,Bmr),3)); bt = [st.tstat pb]; else, bt = [NaN NaN]; end
    fprintf('%s left vs right: alpha t = %.2f p = %.4f | beta t = %.2f p = %.4f\n', wlab, at, bt);

    results(win).nK = [Ka Kb]; %#ok<SAGROW>
    results(win).niter = niter; results(win).tWin = tWin(win,:);
    results(win).Left = L; results(win).Right = R;
    results(win).AlphaIDs = Am; results(win).BetaIDs = Bm;
    results(win).test = {'t-stat','p-val'}; results(win).atest = at; results(win).btest = bt;
end

save(clustFile,'results','clusters','-v7.3')
