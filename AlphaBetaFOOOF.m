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
badSubs = char('sub_217','sub_231','sub_242',...
               'sub_244','sub_262','sub_279');
for id = 1:length(IDs)
    for exid = 1:size(badSubs,1)
        if strcmp(IDs(id,:),badSubs(exid,:))
            ex = [ex,id];
        end
    end
end

% Get reduced 
inc = setdiff(1:size(IDs,1),ex);
IDs = IDs(inc,:);

% Prep python version
pe = pyenv('Version','/opt/anaconda3/envs/DIN/bin/python', ... 
            'ExecutionMode','OutOfProcess') ;

%% Process all data

% Compute spectrums on induced data
induced = 0;
rmv1oof = 1;

% Grab Clusters
load('ClusterIndices.mat')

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
    load(str,'data');

    % Filter and epoch
    chanlocs = data(1).EEG.chanlocs;
    data(1).epoch = "both";
    data(1).bWin = [-0.50  0.75];
    data(1).fWin = [-0.10  0.10];
    data = epoch(data);

    % grab bad trials
    [All,Bad,missing] = GetGoodTrials(data);

    % Grab foreground activity
    back = double(data(1).erpBack);
    back(:,:,Bad) = [];

    % Remove erp?
    if induced
        back = back - mean(back,3);
    end

    % Get time windows of interest
    t = data(1).tBack;
    tIdx = find(t > 0 & t <= 0.7);

    % Define pwelch parameters
    fs = data(1).fs;
    win = 300;

    % Loop through trials & get welch 
    psds = [];
    for tr = 1:size(back,3)
        tmp = squeeze(back(:,:,tr))';
        [psds(tr,:,:),hz] = pwelch(tmp,win,[],size(tmp,1) * 6,fs);
    end

    % Get average
    mu = squeeze(mean(psds))';

    % Detrend with fooof?
    if rmv1oof
        settings = struct();
        settings.aperiodic_mode = 'knee';
        tmp = [];
        for ch = 1:64
        mdl = fooof(hz,mu(ch,:)',[1 40],settings,1);
        ap(sub,ch,:) = mdl.ap_fit;
        tmp(ch,:) = mdl.fooofed_spectrum;
        end
        mu = tmp;
        hz = mdl.freqs;
    end

    % Get cluster 
    Mu(sub,:,:) = mu;

    % Finished
    fprintf('finished %s in %0.1f minutes\n',IDs(sub,:),toc / 60);

end

% Save fooofed spectrums
save('./preprocessed2/fooofed.mat','-v7.3')

%% Post process

% Get sample size for standard erorrs
n = size(Mu,1);

% Get cluster level averages for all activity
leftAlpha = squeeze(mean(Mu(:,45,:),2));
rightAlpha = squeeze(mean(Mu(:,51,:),2));
leftBeta= squeeze(mean(Mu(:,8,:),2));
rightBeta = squeeze(mean(Mu(:,25,:),2));

% Get cluster level averages for aperiodic activity
leftAap = squeeze(mean(ap(:,45,:),2));
rightAap = squeeze(mean(ap(:,51,:),2));
leftBap = squeeze(mean(ap(:,8,:),2));
rightBap = squeeze(mean(ap(:,25,:),2));

% Get cross subject means
leftAmu = mean(leftAlpha - leftAap);
rightAmu = mean(rightAlpha - rightAap);
leftBmu = mean(leftBeta - leftBap);
rightBmu = mean(rightBeta - rightBap);

% Get cluster level averages for aperiodic activity
leftAapmu = mean(leftAap);
rightAapmu = mean(rightAap);
leftBapmu = mean(leftBap);
rightBapmu = mean(rightBap);

% Standard errors
leftAse = std(leftAlpha) ./ sqrt(n);
rightAse = std(rightAlpha) ./ sqrt(n);
leftBse = std(leftBeta) ./ sqrt(n);
rightBse = std(rightBeta) ./ sqrt(n);

% Get cluster level averages for aperiodic activity
leftAapse = std(leftAap) ./ sqrt(n);
rightAapse = std(rightAap) ./ sqrt(n);
leftBapse = std(leftBap) ./ sqrt(n);
rightBapse = std(rightBap) ./ sqrt(n);

% Reshape
leftAse = [leftAmu + leftAse, fliplr(leftAmu - leftAse)];
rightAse = [rightAmu + rightAse, fliplr(rightAmu - rightAse)];
leftBse = [leftBmu + leftBse, fliplr(leftBmu - leftBse)];
rightBse = [rightBmu + rightBse, fliplr(rightBmu - rightBse)];

% Reshape
leftAapse = [leftAapmu + leftAapmu, fliplr(leftAapmu - leftAapmu)];
rightAapse = [rightAapmu + rightAapmu, fliplr(rightAapmu - rightAapmu)];
leftBapse = [leftBapmu + leftBapmu, fliplr(leftBapmu - leftBapmu)];
rightBapse = [rightBapmu + rightBapmu, fliplr(rightBapmu - rightBapmu)];

% Get AUC for signifigance testing
aIdx = find(hz > 7 & hz < 13);
bIdx = find(hz > 15 & hz < 25);
lAmu = sum(leftAlpha(:,aIdx) - leftAap(:,aIdx),2);
rAmu = sum(rightAlpha(:,aIdx) - rightAap(:,aIdx),2);
lBmu = sum(leftBeta(:,bIdx) - leftBap(:,bIdx),2);
rBmu = sum(rightBeta(:,bIdx) - rightBap(:,bIdx),2);


%% Figures

% Define colormap
color = [ 0.5000  0.7235  0.8705; 
           0.9250  0.6625  0.5490;  
           0.8175  0.5390  0.5920;  
           0.7330  0.8370  0.5940; ];

% initalize
f0 = figure;

subplot(2,1,1)
plot(hz,leftAmu,'color',color(3,:),'linewidth',2)
hold on
plot(hz,rightAmu,'color',color(2,:),'linewidth',2)
plot([hz(aIdx(1)) hz(aIdx(end))],[-0.2 -0.2],'color',[0.5 0.5 0.5],'linewidth',1.5)
fill([hz,fliplr(hz)],leftAse, color(3,:),'FaceAlpha',0.15,'EdgeColor','none')
fill([hz,fliplr(hz)],rightAse,color(2,:),'FaceAlpha',0.15,'EdgeColor','none')
xlim([1 30])
xlabel('Frequency (Hz)')
ylabel('Power (uV)^2')
pbaspect([1.68 1 1])
ylim([-0.25 0.5])
yticks([-0.25:0.25:0.5])
title('Alpha Power Comparisons')
legend({'P5','P6','',''})
box off 

subplot(2,1,2)
plot(hz,leftBmu,'color',color(1,:),'linewidth',2)
hold on
plot(hz,rightBmu,'color',color(4,:),'linewidth',2)
plot([hz(bIdx(1)) hz(bIdx(end))],[-0.2 -0.2],'color',[0.5 0.5 0.5],'linewidth',1.5)
fill([hz,fliplr(hz)],leftBse,color(1,:),'FaceAlpha',0.15,'EdgeColor','none')
fill([hz,fliplr(hz)],rightBse, color(4,:),'FaceAlpha',0.15,'EdgeColor','none')
xlim([1 30])
xlabel('Frequency (Hz)')
ylabel('Power (uV)^2')
pbaspect([1.68 1 1])
ylim([-0.25 0.5])
yticks([-0.25:0.25:0.5])
title('Beta Power Comparisons')
legend({'C3','C4','',''})
box off

% Second figure
f1 = figure;
subplot(2,1,1)
vAlpha = violinplot([lAmu,rAmu]);
vAlpha(1).FaceColor = color(3,:);
vAlpha(2).FaceColor = color(2,:);
hold on
l = scatter(ones(n,1) + 0.25 * (rand(n,1) - 0.5),lAmu,40,color(3,:),'filled')
r = scatter(1 + ones(n,1) + 0.25 * (rand(n,1) - 0.5),rAmu,40,color(2,:),'filled')
l.MarkerFaceAlpha = 0.3;
r.MarkerFaceAlpha = 0.3;
scatter([1 2], mean([lAmu,rAmu]),50,color([3 2],:),'filled')
plot([1 2],[50 50],'color',[0.5 0.5 0.5],'linewidth',1.5)
ylim([-15 60])
yticks([0:10:60])
xticklabels({'Left Alpha','Right Alpha'})
title('Alpha Lateralization')
axis square

subplot(2,1,2)
vBeta = violinplot([lBmu,rBmu]);
vBeta(1).FaceColor = color(1,:);
vBeta(2).FaceColor = color(4,:);
hold on
l2= scatter(ones(n,1) + 0.25 * (rand(n,1) - 0.5),lBmu,40,color(1,:),'filled')
r2 = scatter(1 + ones(n,1) + 0.25 * (rand(n,1) - 0.5),rBmu,40,color(4,:),'filled')
l2.MarkerFaceAlpha = 0.3;
r2.MarkerFaceAlpha = 0.3;
scatter([1 2], mean([lBmu,rBmu]),50,color([1 4],:),'filled')
plot([1 2],[35 35],'color',[0.5 0.5 0.5],'linewidth',1.5)
ylim([-15 60])
yticks([0:10:60])
xticklabels({'Left Beta','Right Beta'})
text([1.5],37,'*','FontSize',14)
title('Beta Lateralization')
axis square

