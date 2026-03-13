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
            aparams(sub,1,ch,:) = mdl1.aperiodic_params;
            aparams(sub,2,ch,:) = mdl2.aperiodic_params;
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
save('./preprocessed2/AlphaBetaFOOOF_eNeuro.mat','hz','Mu','MuB','ap','aparams','apb','-v7.3')

%% Basic topographic maps & clustering

% Ensure channel locations
clear 
clc
load('./preprocessed2/AlphaBetaFOOOF_eNeuro.mat')
load('Chanlocs.mat')

% Define colormap
color = [0.6350 0.0780 0.1840
         0      0.4470 0.7410];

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
K = 4;
niter = 1000;
for win = 1:2

    % Initalize clusters
    Aclusts = zeros(niter,length(chanlocs));
    Bclusts = zeros(niter,length(chanlocs));

    % Get  cleaned data
    A0 = squeeze(alphaAUC(:,win,:));  
    B0 = squeeze(betaAUC(:,win,:));
    A  = zscore(A0,0,2);
    B  = zscore(B0,0,2);
    % Cluster channels (returns labels 1..K for each channel)
    aIdx = kmeans(A', K, 'Replicates', niter);
    bIdx = kmeans(B', K, 'Replicates', niter);

    % Choose the "top" cluster (largest mean ΔAUC across all subjects)
    apow = zeros(1,K);
    bpow = zeros(1,K);
    for k = 1:K
        apow(k) = mean(A0(:,aIdx==k), 'all');   % uses ΔAUC (not spatial features)
        bpow(k) = mean(B0(:,bIdx==k), 'all');
    end
    [~,aTop] = max(apow);
    [~,bTop] = max(bpow);

    % Convert to channel index lists (what your downstream code expects)
    Am{win} = find(aIdx == aTop);
    Bm{win} = find(bIdx == bTop);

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
    topoplot(squeeze(nanmean(aparams(:,win,:,end))),chanlocs,'electrodes','on','plotrad',0.65)
    hold on
    title(sprintf('Aperiodic Exponent (%s)', wlab))
    colormap jet
    clim([0 3])
    cb = colorbar;
    cb.Label.String = 'exponent';

    % Get clusters
    Ac = squeeze(mean(Mu(:,win,Am{win} ,:),3));
    Bc = squeeze(mean(Mu(:,win,Bm{win} ,:),3));
    Acmu = mean(Ac); Bcmu = mean(Bc);
    Acse = std(Ac) ./ sqrt(size(Ac,1) - 1);
    Bcse = std(Bc) ./ sqrt(size(Bc,1) - 1);
    Acse = [Acmu + Acse , fliplr(Acmu - Acse)];
    Bcse = [Bcmu + Bcse , fliplr(Bcmu - Bcse)];

    % % Spectrums for clusters
    % f1(win) = figure;
    % subplot(211)
    % plot(hz,Acmu,'color',color(1,:),'linewidth',2)
    % hold on
    % fill([hz fliplr(hz)], Acse, color(1,:), ...
    %     'EdgeColor','none', 'FaceAlpha',0.3);
    % title(sprintf('Alpha Cluster Spectrum (%s)', wlab))
    % box off
    % xlabel('Frequency (Hz)')
    % ylim([0 0.6])
    % pbaspect([2 1 1])
    % 
    % subplot(212)
    % plot(hz,Bcmu,'color',color(2,:),'linewidth',2)
    % hold on
    % fill([hz fliplr(hz)], Bcse, color(2,:), ...
    %     'EdgeColor','none', 'FaceAlpha',0.3);
    % title(sprintf('Beta Cluster Spectrum (%s)', wlab))
    % box off
    % xlabel('Frequency (Hz)')
    % ylim([0 0.6])
    % pbaspect([2 1 1])
    % 
    % % Get cluster aperiodic activity
    % Aap = squeeze(mean(ap(:,win,Am{win} ,:),3));
    % Bap = squeeze(mean(ap(:,win,Bm{win} ,:),3));
    % Aapmu = mean(Aap); Bapmu = mean(Bap);
    % Aapse = std(Aap) ./ sqrt(size(Aap,1) - 1);
    % Bapse = std(Bap) ./ sqrt(size(Bap,1) - 1);
    % Aapse = [Aapmu + Aapse , fliplr(Aapmu - Aapse)];
    % Bapse = [Bapmu + Bapse , fliplr(Bapmu - Bapse)];
    % 
    % % Aperiodic plots window
    % f2(win) = figure;
    % plot(hz,Aapmu,'color',color(1,:),'linewidth',2)
    % hold on
    % plot(hz,Bapmu,'color',color(2,:),'linewidth',2)
    % fill([hz fliplr(hz)], Aapse, color(1,:), ...
    %     'EdgeColor','none', 'FaceAlpha',0.3);
    % fill([hz fliplr(hz)], Bapse, color(2,:), ...
    %     'EdgeColor','none', 'FaceAlpha',0.3);
    % title(sprintf('Aperiodic (%s)', wlab))
    % legend({'Alpha Cluster','Beta Cluster'})
    % box off
    % xlabel('Frequency (Hz)')
    % ylim([0 0.6])
    % pbaspect([2 1 1])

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

%% Updated figure 4 (A-H)

% Define colors
aLight = [0.90 0.72 0.76];
aDark  = [0.6350 0.0780 0.1840];
bLight = [0.60 0.76 0.85];
bDark  = [0      0.4470 0.7410];
lGray  = [0.60   0.60   0.60];

% Get left and right indices
Y = cell2mat({chanlocs.Y}.');
L = find(Y > 0);
R = find(Y < 0);

% Get alpha indices
lA1 = intersect(results(1).AlphaIDs,L);   % left alpha IDs from 0-700
lA2 = intersect(results(2).AlphaIDs,L);   % left alpha IDs from 700-3000
rA2 = intersect(results(2).AlphaIDs,R);   % right alpha IDs from 700-3000

% Get beta indices
lB1 = intersect(results(1).BetaIDs,L);    % left beta IDs from 0-700
lB2 = intersect(results(1).BetaIDs,L);    % left beta IDs from 700-3000
fB2 = intersect(results(2).BetaIDs,setdiff(1:length(chanlocs),[lB2 ; 53])); % frontal beta IDs from 700-3000
if isempty(fB2)
    fB2 = intersect(results(2).BetaIDs,R); % fallback
end

% Safety checks
assert(~isempty(lA1) && ~isempty(lA2) && ~isempty(rA2),'Alpha indices empty')
assert(~isempty(lB1) && ~isempty(lB2) && ~isempty(fB2),'Beta indices empty')

% Check overlap (explains similar late-left curves)
aOverlap = numel(intersect(lA1,lA2)) / numel(union(lA1,lA2));
fprintf('Alpha left cluster overlap (0-700 vs 700-3000): %0.2f\n', aOverlap)

% Get alpha periodic spectra
aP1 = real(squeeze(mean(Mu(:,1,lA1,:),3))); % A: early left (0-700 IDs)
aP2 = real(squeeze(mean(Mu(:,2,lA1,:),3))); % A: late  left (0-700 IDs)
aQ1 = real(squeeze(mean(Mu(:,2,lA2,:),3))); % B: late  left (700-3000 IDs)
aQ2 = real(squeeze(mean(Mu(:,2,rA2,:),3))); % B: late  right (700-3000 IDs)

% Get beta periodic spectra
bP1 = real(squeeze(mean(Mu(:,1,lB1,:),3))); % E: early left (0-700 IDs)
bP2 = real(squeeze(mean(Mu(:,2,lB1,:),3))); % E: late  left (0-700 IDs)
bQ1 = real(squeeze(mean(Mu(:,2,lB2,:),3))); % F: late  left (700-3000 IDs)
bQ2 = real(squeeze(mean(Mu(:,2,fB2,:),3))); % F: late  frontal (700-3000 IDs)
% Get means and standard errors
aP1mu = mean(aP1,1); aP2mu = mean(aP2,1);
aQ1mu = mean(aQ1,1); aQ2mu = mean(aQ2,1);
bP1mu = mean(bP1,1); bP2mu = mean(bP2,1);
bQ1mu = mean(bQ1,1); bQ2mu = mean(bQ2,1);

aP1se = std(aP1,0,1) ./ sqrt(size(aP1,1)-1);
aP2se = std(aP2,0,1) ./ sqrt(size(aP2,1)-1);
aQ1se = std(aQ1,0,1) ./ sqrt(size(aQ1,1)-1);
aQ2se = std(aQ2,0,1) ./ sqrt(size(aQ2,1)-1);

bP1se = std(bP1,0,1) ./ sqrt(size(bP1,1)-1);
bP2se = std(bP2,0,1) ./ sqrt(size(bP2,1)-1);
bQ1se = std(bQ1,0,1) ./ sqrt(size(bQ1,1)-1);
bQ2se = std(bQ2,0,1) ./ sqrt(size(bQ2,1)-1);

% Build confidence envelopes
aP1ci = [aP1mu + aP1se , fliplr(aP1mu - aP1se)];
aP2ci = [aP2mu + aP2se , fliplr(aP2mu - aP2se)];
aQ1ci = [aQ1mu + aQ1se , fliplr(aQ1mu - aQ1se)];
aQ2ci = [aQ2mu + aQ2se , fliplr(aQ2mu - aQ2se)];

bP1ci = [bP1mu + bP1se , fliplr(bP1mu - bP1se)];
bP2ci = [bP2mu + bP2se , fliplr(bP2mu - bP2se)];
bQ1ci = [bQ1mu + bQ1se , fliplr(bQ1mu - bQ1se)];
bQ2ci = [bQ2mu + bQ2se , fliplr(bQ2mu - bQ2se)];

% Get AUC vectors
aC1 = squeeze(mean(alphaAUC(:,1,lA1),3));  % C: early left (0-700 IDs)
aC2 = squeeze(mean(alphaAUC(:,2,lA1),3));  % C: late  left (0-700 IDs)
aD1 = squeeze(mean(alphaAUC(:,2,lA2),3));  % D: late  left (700-3000 IDs)
aD2 = squeeze(mean(alphaAUC(:,2,rA2),3));  % D: late  right (700-3000 IDs)

bG1 = squeeze(mean(betaAUC(:,1,lB1),3));   % G: early left (0-700 IDs)
bG2 = squeeze(mean(betaAUC(:,2,lB1),3));   % G: late  left (0-700 IDs)
bH1 = squeeze(mean(betaAUC(:,2,lB2),3));   % H: late  left (700-3000 IDs)
bH2 = squeeze(mean(betaAUC(:,2,fB2),3));   % H: late  frontal (700-3000 IDs)

% Build figure
f4 = figure;

% A) Alpha periodic Left
subplot(2,4,1)
fill([hz fliplr(hz)],aP1ci,aLight,'EdgeColor','none','FaceAlpha',0.25); hold on
fill([hz fliplr(hz)],aP2ci,aDark ,'EdgeColor','none','FaceAlpha',0.18);
plot(hz,aP1mu,'color',aLight,'linewidth',2.2)
plot(hz,aP2mu,'color',aDark,'linewidth',2.2)
plot([7 13],[-0.1 -0.1],'color',[0.4 0.4 0.4],'linewidth',2)
xlim([0 40]); box off; pbaspect([2 1 1]); ylim([-0.1 0.5]); yticks([-0.1:0.1:0.5])
xlabel('Frequency (Hz)'); ylabel('\Delta |\muV|^2')
title('A) Alpha periodic Left')
legend({'','','0-700ms','700-3000ms'})

% B) Alpha periodic Left vs Right (late)
subplot(2,4,2)
fill([hz fliplr(hz)],aQ1ci,aDark,'EdgeColor','none','FaceAlpha',0.22); hold on
fill([hz fliplr(hz)],aQ2ci,lGray,'EdgeColor','none','FaceAlpha',0.18);
plot(hz,aQ1mu,'color',aDark,'linewidth',2.2)
plot(hz,aQ2mu,'color',lGray,'linewidth',2.0)
plot([7 13],[-0.1 -0.1],'color',[0.4 0.4 0.4],'linewidth',2)
xlim([0 40]); box off; pbaspect([2 1 1]); ylim([-0.1 0.5]); yticks([-0.1:0.1:0.5])
xlabel('Frequency (Hz)'); ylabel('\Delta |\muV|^2')
title('B) Alpha periodic Left vs Right')
legend({'','','Left','Right'})

% C) Alpha left early vs late
subplot(2,4,3)
aC = [aC1(:) aC2(:)];
aC = double(real(aC));
aC = aC(all(isfinite(aC),2),:);
assert(isnumeric(aC) && isreal(aC) && ndims(aC)==2 && size(aC,2)==2 && ~isempty(aC),'C data invalid')
vC = violinplot(aC);
vC(1).FaceColor = aLight;
vC(2).FaceColor = aDark;
hold on
n = size(aC,1);
s1 = scatter(ones(n,1)+0.25*(rand(n,1)-0.5),aC(:,1),24,aLight,'filled');
s2 = scatter(2*ones(n,1)+0.25*(rand(n,1)-0.5),aC(:,2),24,aDark,'filled');
s1.MarkerFaceAlpha = 0.30; s2.MarkerFaceAlpha = 0.30;
scatter([1 2],mean(aC,1),36,[aLight; aDark],'filled')
xticklabels({'0-700','700-3000'})
ylabel('AUC')
title('C) Left Alpha')
box off
axis square
ylim([-20 40])

% D) Alpha left vs right (late)
subplot(2,4,4)
aD = [aD1(:) aD2(:)];
aD = double(real(aD));
aD = aD(all(isfinite(aD),2),:);
assert(isnumeric(aD) && isreal(aD) && ndims(aD)==2 && size(aD,2)==2 && ~isempty(aD),'D data invalid')
vD = violinplot(aD);
vD(1).FaceColor = aDark;
vD(2).FaceColor = lGray;
hold on
n = size(aD,1);
s1 = scatter(ones(n,1)+0.25*(rand(n,1)-0.5),aD(:,1),24,aDark,'filled');
s2 = scatter(2*ones(n,1)+0.25*(rand(n,1)-0.5),aD(:,2),24,lGray,'filled');
s1.MarkerFaceAlpha = 0.30; s2.MarkerFaceAlpha = 0.30;
scatter([1 2],mean(aD,1),36,[aDark; lGray],'filled')
xticklabels({'Left','Right'})
ylabel('AUC')
title('D) Left vs Right Alpha (700-3000ms)')
box off
axis square
ylim([-20 40])

% E) Beta periodic Left
subplot(2,4,5)
fill([hz fliplr(hz)],bP1ci,bLight,'EdgeColor','none','FaceAlpha',0.25); hold on
fill([hz fliplr(hz)],bP2ci,bDark ,'EdgeColor','none','FaceAlpha',0.18);
plot(hz,bP1mu,'color',bLight,'linewidth',2.2)
plot(hz,bP2mu,'color',bDark,'linewidth',2.2)
plot([15 25],[-0.1 -0.1],'color',[0.4 0.4 0.4],'linewidth',2)
xlim([0 40]); box off; pbaspect([2 1 1]); ylim([-0.1 0.5]); yticks([-0.1:0.1:0.5])
xlabel('Frequency (Hz)'); ylabel('\Delta |\muV|^2')
title('E) Beta periodic Left')
legend({'','','0-700ms','700-3000ms'})

% F) Beta periodic Left vs Frontal (late)
subplot(2,4,6)
fill([hz fliplr(hz)],bQ1ci,bDark,'EdgeColor','none','FaceAlpha',0.22); hold on
fill([hz fliplr(hz)],bQ2ci,lGray,'EdgeColor','none','FaceAlpha',0.18);
plot(hz,bQ1mu,'color',bDark,'linewidth',2.2)
plot(hz,bQ2mu,'color',lGray,'linewidth',2.0)
plot([15 25],[-0.1 -0.1],'color',[0.4 0.4 0.4],'linewidth',2)
xlim([0 40]); box off; pbaspect([2 1 1]); ylim([-0.1 0.5]); yticks([-0.1:0.1:0.5])
xlabel('Frequency (Hz)'); ylabel('\Delta |\muV|^2')
title('F) Beta periodic Left vs Frontal')
legend({'','','Left','Frontal'})

% G) Beta left early vs late
subplot(2,4,7)
bG = [bG1(:) bG2(:)];
bG = double(real(bG));
bG = bG(all(isfinite(bG),2),:);
assert(isnumeric(bG) && isreal(bG) && ndims(bG)==2 && size(bG,2)==2 && ~isempty(bG),'G data invalid')
vG = violinplot(bG);
vG(1).FaceColor = bLight;
vG(2).FaceColor = bDark;
hold on
n = size(bG,1);
s1 = scatter(ones(n,1)+0.25*(rand(n,1)-0.5),bG(:,1),24,bLight,'filled');
s2 = scatter(2*ones(n,1)+0.25*(rand(n,1)-0.5),bG(:,2),24,bDark,'filled');
s1.MarkerFaceAlpha = 0.30; s2.MarkerFaceAlpha = 0.30;
scatter([1 2],mean(bG,1),36,[bLight; bDark],'filled')
xticklabels({'0-700','700-3000'})
ylabel('AUC')
title('G) Left Beta')
box off
axis square
ylim([-20 20])

% H) Beta left vs frontal (late)
subplot(2,4,8)
bH = [bH1(:) bH2(:)];
bH = double(real(bH));
bH = bH(all(isfinite(bH),2),:);
assert(isnumeric(bH) && isreal(bH) && ndims(bH)==2 && size(bH,2)==2 && ~isempty(bH),'H data invalid')
vH = violinplot(bH);
vH(1).FaceColor = bDark;
vH(2).FaceColor = lGray;
hold on
n = size(bH,1);
s1 = scatter(ones(n,1)+0.25*(rand(n,1)-0.5),bH(:,1),24,bDark,'filled');
s2 = scatter(2*ones(n,1)+0.25*(rand(n,1)-0.5),bH(:,2),24,lGray,'filled');
s1.MarkerFaceAlpha = 0.30; s2.MarkerFaceAlpha = 0.30;
scatter([1 2],mean(bH,1),36,[bDark; lGray],'filled')
xticklabels({'Left','Frontal'})
ylabel('AUC')
title('H) Left vs Frontal Beta (700-3000ms)')
box off
axis square
ylim([-20 20])

%% Beta stats for manuscript text

% Third comparison:
lB1 = intersect(results(1).BetaIDs,results(1).Left);
bEarly = squeeze(mean(betaAUC(:,1,lB1),3));
bLate  = squeeze(mean(betaAUC(:,2,lB1),3));

% Remove missing values pairwise
ok3 = isfinite(bEarly) & isfinite(bLate);
bEarly = bEarly(ok3);
bLate  = bLate(ok3);
[~,p3,~,s3] = ttest(bEarly,bLate);  

% Fourth comparison:
lB2 = intersect(results(2).BetaIDs,results(2).Left);
fB2 = intersect(results(2).BetaIDs,setdiff(1:length(chanlocs),[lB2 ; 53]));
bLeftLate  = squeeze(mean(betaAUC(:,2,lB2),3));
bFrontLate = squeeze(mean(betaAUC(:,2,fB2),3));

% Remove missing values pairwise
ok4 = isfinite(bFrontLate) & isfinite(bLeftLate);
bFrontLate = bFrontLate(ok4);
bLeftLate  = bLeftLate(ok4);
[~,p4,~,s4] = ttest(bFrontLate,bLeftLate);  

% Print for write-up
fprintf('Beta early vs late (left): t(%d) = %.4f, p = %.4f\n',s3.df,s3.tstat,p3);
fprintf('Beta frontal vs left (late): t(%d) = %.4f, p = %.4f\n',s4.df,s4.tstat,p4);

% Save to results structure (same style as atest/btest)
results(1).bEarlyLate = [s3.tstat p3];
results(2).bFrontVsLeft = [s4.tstat p4];

% Save clustering results with new beta stats
save('./preprocessed2/AlphaBetaFOOOFclusters_eNeuro.mat','results','-v7.3')
