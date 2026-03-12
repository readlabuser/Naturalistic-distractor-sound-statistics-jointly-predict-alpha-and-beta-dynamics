%% Housekeeping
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
    good = setdiff(All,Bad);  % actually remove artifact trials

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
    Tb = length(tBase) / data(1).fs;   % Length of segment in seconds
    T1 = length(tIdx1) / data(1).fs;   % Length of segment in seconds
    T2 = length(tIdx2) / data(1).fs;   % Length of segment in seconds
    df = 5;                            % Our minimum capable resolution between frequency peaks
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
save('./preprocessed2/AlphaBetaFOOOF_eNeuro.mat','hz','Mu','MuB','ap','apb','-v7.3')

%% Basic topographic maps & clustering

% Ensure channel locations
clear 
clc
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

% Get baseline Cumulative power
alphaBase = squeeze(sum(MuB(:,:,aMask),3));  
betaBase  = squeeze(sum(MuB(:,:,bMask),3)); 

% Get response power levels
alphaPost = squeeze(sum(Mu(:,:,:,aMask),4));      
betaPost  = squeeze(sum(Mu(:,:,:,bMask),4));       

% Baseline normalize
alphaAUC(:,1,:) = squeeze(alphaPost(:,1,:)) - alphaBase ;     
betaAUC(:,1,:)  = squeeze(betaPost(:,1,:))  - betaBase  ;
alphaAUC(:,2,:) = squeeze(alphaPost(:,2,:)) - alphaBase ;     
betaAUC(:,2,:)  = squeeze(betaPost(:,2,:))  - betaBase  ;

% Setup clustering indices
K = 5;
niter = 2000;
for win = 1:2

    % Initalize clusters
    Aclusts = zeros(niter,length(chanlocs));
    Bclusts = zeros(niter,length(chanlocs));

    for iter = 1:niter

        % Get k-means clustering
        aIdx = kmeans(squeeze(alphaAUC(:,win,:))',K);
        bIdx = kmeans(squeeze(betaAUC(:,win,:))',K);

        % Get max indices
        for k = 1:K
            apow(k) = mean(alphaAUC(:,win,aIdx == k), 'all');
            bpow(k) = mean(betaAUC(:,win,bIdx == k), 'all');
        end

        % Ensure cluster K is largest power
        [~,aIds] = sort(apow,'ascend');
        [~,bIds] = sort(bpow,'ascend');

        % Final indices
        for k = 1:K
            ai = find(aIdx == aIds(k));
            bi = find(bIdx == bIds(k));
            Aclusts(iter,ai) = k;
            Bclusts(iter,bi) = k;
        end
    end

    % Get most assigned
    Am{win} = find(mode(Aclusts,1) == K);
    Bm{win}  = find(mode(Bclusts,1) == K);

    % Define window label
    wlab = sprintf('%0.1f–%0.1f s', tWin(win,1), tWin(win,2));

    % Topographic map alpha/beta
    f0(win) = figure;
    subplot(131)
    topoplot(zscore(nanmean(alphaAUC(:,win,:))),chanlocs,'electrodes','on','plotrad',0.65)
    hold on
    topoplot([],chanlocs,'style','blank','plotrad',0.65,...
        'plotchans',Am{win},'emarkersize',14,'interplimits','head')
    title(sprintf('Alpha AUC %s',wlab))
    colormap jet
    cb = colorbar;
    cb.Label.String = 'z-score';

    subplot(132)
    topoplot(zscore(nanmean(betaAUC(:,win,:))),chanlocs,'electrodes','on','plotrad',0.65)
    hold on
    topoplot([],chanlocs,'style','blank','plotrad',0.65,...
        'plotchans',Bm{win} ,'emarkersize',14,'interplimits','head')
    title(sprintf('Beta AUC %s',wlab))
    colormap jet
    cb = colorbar;
    cb.Label.String = 'z-score';

    subplot(133)
    topoplot(-squeeze(nanmean(ap(:,win,:,end))),chanlocs,'electrodes','on','plotrad',0.65)
    hold on
    title(sprintf('|Aperiodic Exponent| (%s)', wlab))
    colormap jet
    clim([0 2])
    cb = colorbar;
    cb.Label.String = '-exponent';

    % Get clusters
    Ac = squeeze(mean(Mu(:,win,Am{win} ,:),3));
    Bc = squeeze(mean(Mu(:,win,Bm{win} ,:),3));
    Acmu = mean(Ac); Bcmu = mean(Bc);
    Acse = std(Ac) ./ sqrt(size(Ac,1) - 1);
    Bcse = std(Bc) ./ sqrt(size(Bc,1) - 1);
    Acse = [Acmu + Acse , fliplr(Acmu - Acse)];
    Bcse = [Bcmu + Bcse , fliplr(Bcmu - Bcse)];

    % Spectrums for clusters
    f1(win) = figure;
    subplot(211)
    plot(hz,Acmu,'color',color(1,:),'linewidth',2)
    hold on
    fill([hz fliplr(hz)], Acse, color(1,:), ...
        'EdgeColor','none', 'FaceAlpha',0.3);
    title(sprintf('Alpha Cluster Spectrum (%s)', wlab))
    box off
    xlabel('Frequency (Hz)')
    ylim([0 0.6])
    pbaspect([2 1 1])

    subplot(212)
    plot(hz,Bcmu,'color',color(2,:),'linewidth',2)
    hold on
    fill([hz fliplr(hz)], Bcse, color(2,:), ...
        'EdgeColor','none', 'FaceAlpha',0.3);
    title(sprintf('Beta Cluster Spectrum (%s)', wlab))
    box off
    xlabel('Frequency (Hz)')
    ylim([0 0.6])
    pbaspect([2 1 1])

    % Get left and right indices
    X = cell2mat({chanlocs.X}.');
    Y = cell2mat({chanlocs.Y}.');
    Z = cell2mat({chanlocs.Z}.');
    L = find(Y > 0);
    R = find(Y < 0);

    % Get intersection with clusts
    Aml = intersect(Am{win},L); Amr = intersect(Am{win},R);
    Bml = intersect(Bm{win},L); Bmr = intersect(Bm{win},R);

    % Sig test
    [~,pa,~,astat] = ttest(mean(alphaAUC(:,win,Aml),3),mean(alphaAUC(:,win,Amr),3));
    [~,pb,~,bstat] = ttest(mean(betaAUC(:,win,Bml),3),mean(betaAUC(:,win,Bmr),3));

    % Build output structure
    results(win).nK = K;
    results(win).niter = niter;
    results(win).tWin = tWin(win,:);
    results(win).Left = L;
    results(win).Right = R;
    results(win).AlphaIDs = Am{win};
    results(win).BetaIDs = Bm{win};
    results(win).test = {'t-stat','p-val'};
    results(win).atest = [astat.tstat pa];
    results(win).btest = [bstat.tstat pb];

end

% Save clustering restults
save('./preprocessed2/AlphaBetaFOOOFclusters_eNeuro.mat','results','-v7.3')


