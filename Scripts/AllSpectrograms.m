%% Housekeeping
clear
clc

% Set directory bases
base = './data2/';          % Change "data" to "data2" to process longer ISI recordings
base2 = './preprocessed2/'; % Same here

% Grab files of interest
basedir = append(base2,'final/');
files = dir(basedir);
files = files(4:end);

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
% dates = names(:,11:16);
IDs = names(:,1:7);

% Get excluded indices
ex = [];
% badSubs = char('sub_217','sub_231','sub_242',...
%                'sub_244','sub_262','sub_279');
% for id = 1:length(IDs)
%     for exid = 1:size(badSubs,1)
%         if strcmp(IDs(id,:),badSubs(exid,:))
%             ex = [ex,id];
%         end
%     end
% end

% Get reduced 
inc = setdiff(1:size(IDs,1),ex);
IDs = IDs(inc,:);
% dates = dates(inc,:);

%% Loop & process data 

% Choose participant
for sub = 17:length(IDs)

    tic
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to clean
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
    load(str,'data');
    
    % Grab EEG & epoch
    chanlocs = data(1).EEG.chanlocs;

    % Setup parameters
    fs = data(1).fs;
    data(1).nsteps = 1; nsteps = data(1).nsteps;
    data(1).frange = [1 50]; frange = data(1).frange;
    data(1).ncycles = [3 12]; ncycles = data(1).ncycles;
    data(1).filtType = "wavelet";

    % Filter, epoch data, & grab trial types
    data = filterEEG(data);
    data(1).fWin = [-0.10  0.10];
    data(1).bWin = [-0.75  3.75];
    data = epoch(data);

    % Setup time
    t1 = data(1).tBack;

    % Consolidate bad trials
    data(1).digit = 0;
    data = processSNRTrials(data);
    [All,Bad] = GetGoodTrials(data);
    all = @(x) reshape(((x - 1) * 3 + [1 2 3])',[],1);

    % Remove bad trials
    goodTrials = All;
    goodTrials(Bad) = [];

    % Grab data
    ERP = data(1).erpBackWT;
    back = data(1).erpBack;

    % Get trial type indices
    types = 1:6;
    [goodTrials,~,iT] = intersect(goodTrials,data(1).trials);
    Alltype = data(1).type(iT);

    % Clean memory
    clearvars data

    % Loop through sound conditions
    for j = 1:length(types)
        type = find(Alltype == types(j));

        %%% Background Sounds
        % Get total power Back
        tottmp(j,:,:,:) = squeeze(mean(abs(ERP(:,:,:,type)),4));

        % % Get total power Fore
        % tottmp2(j,:,:,:) = squeeze(mean(abs(fDat(:,:,:,type)),4));

        %  prep for evoekd & induced activirty
        reg = back(:,:,type);

        % Get evoked & activity
        evoked = mean(reg,3);
        induced1 = reg - evoked;

        % Wavelet transform for evoked power
        [evotmp(j,:,:,:), ~] = wavecwt(squeeze(evoked)', fs,frange, ncycles, nsteps,'lin');


        % %  prep for evoekd & induced activirty
        % reg2 = erp(:,:,type);
        % 
        % % Get evoked & activity
        % evoked2 = mean(reg2,3);
        % induced2 = reg2 - evoked2;
        % 
        % % Wavelet transform for evoked power
        % [evotmp2(j,:,:,:), ~] = wavecwt(squeeze(evoked2)', fs,frange, ncycles, nsteps,'lin');

       
        % Loop through trials
        for trial = 1:size(induced1,3)
            % Background
            [tf(:,:,:,trial), ~] = wavecwt(squeeze(induced1(:,:,trial))', fs,frange, ncycles, nsteps,'lin');
            % % Foreground
            % [wt(:,:,:,trial), frex] = wavecwt(squeeze(induced2(:,:,trial))', fs,frange, ncycles, nsteps,'lin');
        end

        % Get induced power
        indtmp(j,:,:,:) = squeeze(mean(abs(tf),4));
        tf = [];

        % % Get induced power
        % indtmp2(j,:,:,:) = squeeze(mean(abs(wt),4));
        % wt = [];

    end

    % Cut out edge artefacts
    idx1 = find(t1 >= -0.5 & t1 <= 3.5 );
    % idx2 = find(t2 >= -0.5 & t2 <= 1.0 );
    t1 = t1(idx1);
    % t2 = t2(idx2);
    totB = tottmp(:,:,:,idx1);
    evoB = abs(evotmp(:,:,:,idx1));
    indB = indtmp(:,:,:,idx1);
    % totF = tottmp2(:,:,:,idx2);
    % evoF = abs(evotmp2(:,:,:,idx2));
    % indF = indtmp2(:,:,:,idx2);

    % Setup new time idx for baseline normalziation
    idx = find(t1 < 0);
    % idx2 = find(t2 < 0);

    % Initialize variables
    if sub == 1
        totBack = zeros([length(IDs) size(totB)]);
        evoBack = zeros([length(IDs) size(totB)]);
        indBack = zeros([length(IDs) size(totB)]);
        % totFore = zeros([length(IDs) size(totF)]);
        % totFore = zeros([length(IDs) size(totF)]);
        % totFore = zeros([length(IDs) size(totF)]);
        % totFore2 = zeros([length(IDs) size(totF)]);
        % totFore2 = zeros([length(IDs) size(totF)]);
        % totFore2 = zeros([length(IDs) size(totF)]);
    end

    % Perform dB normalization
    evoB = abs(evoB);
    totbase(sub,:,:,:) = mean(totB(:,:,:,idx),4);
    evobase(sub,:,:,:) = mean(evoB(:,:,:,idx),4);
    indbase(sub,:,:,:) = mean(indB(:,:,:,idx),4);
    % totbase2 = mean(totF(:,:,:,idx2),4);
    % evobase2 = mean(evoF(:,:,:,idx2),4);
    % indbase2 = mean(indF(:,:,:,idx2),4);
    totBack(sub,:,:,:,:) = 20 * log10(totB ./ squeeze(totbase(sub,:,:,:)));
    evoBack(sub,:,:,:,:) = 20 * log10(evoB ./ squeeze(evobase(sub,:,:,:)));
    indBack(sub,:,:,:,:) = 20 * log10(indB ./ squeeze(indbase(sub,:,:,:)));
    % totFore(sub,:,:,:,:) = 20 * log10(totF ./ totbase);
    % evoFore(sub,:,:,:,:) = 20 * log10(evoF ./ evobase);
    % indFore(sub,:,:,:,:) = 20 * log10(indF ./ indbase);
    % totFore2(sub,:,:,:,:) = 20 * log10(totF ./ totbase2);
    % evoFore2(sub,:,:,:,:) = 20 * log10(evoF ./ evobase2);
    % indFore2(sub,:,:,:,:) = 20 * log10(indF ./ indbase2);

    % Finished
    fprintf('finished %s in %0.1f minutes\n',IDs(sub,:),toc / 60);

end

% Clean and save
clearvars -except t1  frex totBack evoBack indBack totbase evobase indbase chanlocs
save('./preprocessed2/BackgroundSpectrograms.mat','-v7.3')

%% Figures

% Setup time
t1 = linspace(-0.5,3.5,size(indBack,5));
t2 = linspace(-0.5,0.5,size(indFore,5));
%% Find clusters

% set frequency indices
aidx = find(frex > 7 & frex < 13);
bidx = find(frex > 15 & frex < 30);

% Set time index
t = t1;
% tIdx = find(t1 < 0);
tIdx = find(t1 > 0 & t1 < 0.7);
% tIdx = find(t1 > 0.7 & t < 3);

% Topopmaps 
amaps = squeeze(mean(indBack(:,:,aidx,:,tIdx),[2 3 5]))';
bmaps = squeeze(mean(indBack(:,:,bidx,:,tIdx),[2 3 5]))';

% K-means
k = 3;
AlphaClusters = kmeans(mean(zscore(amaps),2),k,'MaxIter',1000,'Replicates',100);
BetaClusters = kmeans(mean(zscore(bmaps),2),k,'MaxIter',1000,'Replicates',100);

% Figure
subplot(1,2,1)
topoplot(AlphaClusters,chanlocs)
title('Alpha Clusters')
caxis([1 k])

subplot(1,2,2)
topoplot(BetaClusters,chanlocs)
title('Beta Clusters')
caxis([1 k])


%% Clean clusters

% Topopmap for sanity
amap = squeeze(mean(indBack(:,:,aidx,:,tIdx),[1 2 3 5]));
bmap = squeeze(mean(indBack(:,:,bidx,:,tIdx),[1 2 3 5]));

% Grab alpha clusters
AC = find(AlphaClusters == 1); % CHANGE THIS NUMBERS TO MATCH THE ABOVE PLOTS
BC = find(BetaClusters == 2); % CHANGE THIS NUMBERS TO MATCH THE ABOVE PLOTS

% Figure
subplot(1,2,1)
topoplot(amap,chanlocs,'electrodes','on','plotrad',0.65)
hold on
topoplot([],chanlocs,'style','blank','plotrad',0.65,...
         'plotchans',AC,'emarkersize',14,'interplimits','head')
title('Alpha Clusters')
caxis([-2 2])
colorbar

subplot(1,2,2)
topoplot(bmap,chanlocs,'electrodes','on','plotrad',0.65)
hold on
topoplot([],chanlocs,'style','blank','plotrad',0.65,...
         'plotchans',BC,'emarkersize',14,'interplimits','head')
title('Beta Clusters')
caxis([-0.5 0.5])
colorbar

% Get Y positions
X = cell2mat({chanlocs.X}.');
Y = cell2mat({chanlocs.Y}.');
Z = cell2mat({chanlocs.Z}.');

% Get left and right hemispheres
lAC = find(Y(AC) > 1);  lAC = AC(lAC);
rAC = find(Y(AC) < -1); rAC = AC(rAC);
lBC = find(Y(BC) > 1);  lBC = BC(lBC);
rBC = find(Y(BC) < -1); rBC = BC(rBC);

%% Alpha/beta power plots
% Define colormap
color = [0      0.4470 0.7410;
         0.6350 0.0780 0.1840];

% Basic figure parameters
set(0,'defaultLineLineWidth',2);
set(0,'defaultAxesFontSize',14);
set(0,'defaultAxesXGrid','on')
set(0,'defaultAxesYGrid','on')

% Clip & average
alphaMu = squeeze(mean(indBack(:,:,aidx,:,:), [1 2 3]));
betaMu = squeeze(mean(indBack(:,:,bidx,:,:), [1 2 3]));

% Get standard error
alphaSe = squeeze(std(indBack(:,:,aidx,:,:), [], [1 2 3])) ./ sqrt(size(indBack,1));
betaSe = squeeze(std(indBack(:,:,bidx,:,:), [], [1 2 3])) ./ sqrt(size(indBack,1));

% Stack standard error
T1 = [t1 , fliplr(t1)];
alphaSe = [alphaMu + alphaSe , fliplr(alphaMu - alphaSe)];
betaSe = [betaMu + betaSe , fliplr(betaMu - betaSe)];

% Plotting the average power
figure;
subplot(3,4,[1 2 3])
hold on;
plot(t1, mean(alphaMu(rAC,:)), 'color',color(2,:), 'DisplayName', 'Alpha Power');
plot(t1, mean(betaMu(lBC,:)), 'color',color(1,:), 'DisplayName', 'Beta Power');
fill(T1,mean(alphaSe(rAC,:)),color(2,:),'FaceAlpha',0.2,'EdgeColor','none')
fill(T1,mean(betaSe(lBC,:)),color(1,:),'FaceAlpha',0.2,'EdgeColor','none')
plot(t,zeros(1,length(t)),'--','color',[0.5 0.5 0.5])
xlabel('Time (s)');
ylabel('Power (dB)');
title('Maximal Alpha and Beta Power');
legend({sprintf('Alpha %s','Right H'),sprintf('Beta %s','Left H'),'',''});
hold off;
pbaspect([2.5 1 1])
xlim([-0.5 3.5])

% Get peak channels
[~,achan] = max(amap);
[~,bchan] = max(bmap);
iachan = 45;
ibchan = 25;


% Get diff alpha 
atmp1 = squeeze(mean(indBack(:,:,aidx,[iachan],:),[4 3]));
atmp2 = squeeze(mean(indBack(:,:,aidx,[achan],:),[4 3]));
ad = squeeze(atmp1 - atmp2);
admu = squeeze(mean(ad));
adse = squeeze(std(ad)) ./ sqrt(size(ad,1));
adse = [admu - adse , fliplr(admu + adse)];

% Get diff beta 
btmp1 = squeeze(mean(indBack(:,:,bidx,[bchan],:),[4 3]));
btmp2 = squeeze(mean(indBack(:,:,bidx,[ibchan],:),[4 3]));
bd = squeeze(btmp1 - btmp2);
bdmu = squeeze(mean(bd));
bdse = squeeze(std(bd)) ./ sqrt(size(bd,1));
bdse = [bdmu - bdse , fliplr(bdmu + bdse)];

% Plot
subplot(3,4,[5 6 7])
plot(t,mean(bdmu),'color',color(1,:))
title('Opposing Alpha/Beta Asymmetry')
hold on
plot(t,mean(admu),'color',color(2,:))
plot(t,zeros(1,length(t)),'--','color',[0.5 0.5 0.5])
fill([t, fliplr(t)],mean(bdse),color(1,:),'FaceAlpha',0.2,'EdgeColor','none')
fill([t, fliplr(t)],mean(adse),color(2,:),'FaceAlpha',0.2,'EdgeColor','none')
box off
legend({sprintf('Beta %s','C3 / C4'),sprintf('Alpha %s','P6 / P5'),'',''});
ylim([-1.5 1])
xlim([-0.5 3.5])
ylabel('Asymmetry Index')
xlabel('Time (s)')
pbaspect([2.5 1 1])


% Initialise figures & topomaps
subplot(3,4,4)
topoplot(bmap,chanlocs,'electrodes','on','plotrad',0.65)
hold on
topoplot([],chanlocs,'style','blank','plotrad',0.65,...
         'plotchans',BC,'emarkersize',14,'interplimits','head')
title('Induced Beta')
colormap jet
caxis([-1 1])
camzoom(1.2)

% Basic figure parameters
set(0,'defaultLineLineWidth',2);
set(0,'defaultAxesFontSize',14);
set(0,'defaultAxesXGrid','on')
set(0,'defaultAxesYGrid','on')

subplot(3,4,8)
topoplot(amap,chanlocs,'electrodes','on','plotrad',0.65)
hold on
topoplot([],chanlocs,'style','blank','plotrad',0.65,...
         'plotchans',AC,'emarkersize',14,'interplimits','head')
title('Induced Alpha')
colormap jet
caxis([-3 3])
camzoom(1.2)

% Grab channels of interest for alpha and beta
a = squeeze(mean(indFore(:,:,:,rAC,:),[1 2 4]));
b = squeeze(mean(indFore(:,:,:,lBC,:),[1 2 4]));

% Re-normalize to respective time eriod
a = a - mean(a(:,find(t2 <0)),2);
b = b - mean(b(:,find(t2 <0)),2);

% Basic figure parameters
set(0,'defaultLineLineWidth',2);
set(0,'defaultAxesFontSize',14);
set(0,'defaultAxesXGrid','on')
set(0,'defaultAxesYGrid','on')

% Plot spectrograms
subplot(3,4,[9 10])
contourf(t2,frex,a,30,'linecolor','none')
hold on
plot([0 0],[0 50],'--','color',[0.5 0.5 0.5])
title('Right Alpha Foreground Onset')
ylim([1 50])
% colorbar
caxis([-0.5 0.5])
c = colorbar;
% c.Label.String = '\Delta dB';
colormap jet
% colormap(redwhiteblue(-0.5, 0.5))
xticks([-0.5 -0.25 0 0.25 0.5])
box off

subplot(3,4,[11 12])
contourf(t2,frex,b,30,'linecolor','none')
hold on
plot([0 0],[0 50],'--','color',[0.5 0.5 0.5])
title('Left Beta Foreground Onset')
ylim([1 50])
caxis([-0.5 0.5])
c = colorbar;
c.Label.String = '\Delta dB';
% colormap jet
% colormap(redwhiteblue(-0.5, 0.5))
xticks([-0.5 -0.25 0 0.25 0.5])
box off

%% Cluster spectrgrograms

% Grab Clusters
load('ClusterIndices.mat')

% Grab foreground data
load('./preprocessed2/ForegroundSpectrograms.mat')

% Get activity
la = squeeze(mean(indFore2(:,:,:,lAC,:),[1 2 4]));
ra = squeeze(mean(indFore2(:,:,:,rAC,:),[1 2 4]));
lb = squeeze(mean(indFore2(:,:,:,lBC,:),[1 2 4]));
rb = squeeze(mean(indFore2(:,:,:,rBC,:),[1 2 4]));

% Figures
% Plot spectrograms
flAC = figure
contourf(t2,frex,la,70,'linecolor','none')
hold on
plot([0 0],[0 50],'--','color',[0.5 0.5 0.5])
plot([-0.25 0.75],[13 13],'-','color',[0.5 0.5 0.5],'linewidth',1)
plot([-0.25 0.75],[7 7],'-','color',[0.5 0.5 0.5],'linewidth',1)
title('Left Alpha Foreground Onset')
ylim([1 50])
caxis([-0.15 0.15])
% c = colorbar;
% c.Label.String = '\dB';
colormap jet
xlim([-0.25 0.75])
xticks([-0.25 0 0.25 0.5 0.75])
pbaspect([2 1 1])
box off

frAC = figure
contourf(t2,frex,ra,70,'linecolor','none')
hold on
plot([0 0],[0 50],'--','color',[0.5 0.5 0.5])
plot([-0.25 0.75],[13 13],'-','color',[0.5 0.5 0.5],'linewidth',1)
plot([-0.25 0.75],[7 7],'-','color',[0.5 0.5 0.5],'linewidth',1)
title('Right Alpha Foreground Onset')
ylim([1 50])
caxis([-0.15 0.15])
% c = colorbar;
% c.Label.String = '\z-score';
colormap jet
xlim([-0.25 0.75])
xticks([-0.25 0 0.25 0.5 0.75])
pbaspect([2 1 1])
box off

% Plot spectrograms
flBC = figure
contourf(t2,frex,lb ,70,'linecolor','none')
hold on
plot([0 0],[0 50],'--','color',[0.5 0.5 0.5])
plot([-0.25 0.75],[30 30],'-','color',[0.5 0.5 0.5],'linewidth',1)
plot([-0.25 0.75],[15 15],'-','color',[0.5 0.5 0.5],'linewidth',1)
title('Left Beta Foreground Onset')
ylim([1 50])
caxis([-0.15 0.15])
% c = colorbar;
% c.Label.String = '\z-score';
colormap jet
xlim([-0.25 0.75])
xticks([-0.25 0 0.25 0.5 0.75])
pbaspect([2 1 1])
box off


frBC = figure
contourf(t2,frex,rb,70,'linecolor','none')
hold on
plot([0 0],[0 50],'--','color',[0.5 0.5 0.5])
plot([-0.25 0.75],[30 30],'-','color',[0.5 0.5 0.5],'linewidth',1)
plot([-0.25 0.75],[15 15],'-','color',[0.5 0.5 0.5],'linewidth',1)
title('Right Beta Foreground Onset')
ylim([1 50])
caxis([-0.15 0.15])
% c = colorbar;
% c.Label.String = '\z-score';
colormap jet
xlim([-0.25 0.75])
xticks([-0.25 0 0.25 0.5 0.75])
pbaspect([2 1 1])
box off


%% Cluster power by sound category

% Define colormap
color = [0      0.4470 0.7410;
         0.6350 0.0780 0.1840];

% Get blue and red
blue = color(1,:) .* linspace(0.8,1.2,6)';
red = color(2,:) .* linspace(0.8,1.2,6)';

% Define colormap
% cmap = crameri('vik',12);
% blue = cmap(1:6,:);
% red = flipud(cmap(7:12,:));

% Sound conditions
labels = {'Babble','','Factory','','Fire','','Freeway','','Water','','WN',''};

% Basic figure parameters
set(0,'defaultLineLineWidth',2);
set(0,'defaultAxesFontSize',14);
set(0,'defaultAxesXGrid','on')
set(0,'defaultAxesYGrid','on')

% Clip & average
alphaMu = squeeze(mean(indBack(:,:,aidx,rAC,:), [1 3 4]));
betaMu = squeeze(mean(indBack(:,:,bidx,lBC,:), [1 3 4]));

% Get standard error
alphaSe = squeeze(std(indBack(:,:,aidx,rAC,:), [], [1 3 4])) ./ sqrt(size(indBack,1));
betaSe = squeeze(std(indBack(:,:,bidx,lBC,:), [], [1 3 4])) ./ sqrt(size(indBack,1));

% Stack standard error
T1 = [t1 , fliplr(t1)];
alphaSe = [alphaMu + alphaSe , fliplr(alphaMu - alphaSe)];
betaSe = [betaMu + betaSe , fliplr(betaMu - betaSe)];

% Plotting the average power
figure;
subplot(2,1,1)
hold on;
for c = 1:6
plot(t1, alphaMu(c,:), 'color',red(c,:), 'DisplayName', 'Alpha Power');
fill(T1,alphaSe(c,:),red(c,:),'FaceAlpha',0.05,'EdgeColor','none')
end
plot(t1,zeros(1,length(t1)),'--','color',[0.5 0.5 0.5])
plot([0 0],[-1 4],'--','color',[0.5 0.5 0.5])
legend(labels)
xlabel('Time (s)');
ylabel('Power (dB)');
title('Right Hemisphere Alpha');
pbaspect([2.5 1 1])
xlim([-0.5 3.5])
ylim([-1 4])


subplot(2,1,2)
hold on;
for c = 1:6
plot(t1, betaMu(c,:), 'color',blue(c,:), 'DisplayName', 'Alpha Power');
fill(T1,betaSe(c,:),blue(c,:),'FaceAlpha',0.05,'EdgeColor','none')
end
plot(t1,zeros(1,length(t1)),'--','color',[0.5 0.5 0.5])
plot([0 0],[-1 4],'--','color',[0.5 0.5 0.5])
legend(labels)

xlabel('Time (s)');
ylabel('Power (dB)');
title('Left Hemisphere Beta');
hold off;
pbaspect([2.5 1 1])
xlim([-0.5 3.5])
ylim([-1 1.5])
