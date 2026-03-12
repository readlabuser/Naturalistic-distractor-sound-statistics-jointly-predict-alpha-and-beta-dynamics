%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026

% Housekeeping
clear
clc

% Set directory bases
base = './datam9/';          % Change "data" to "data2" to process longer ISI recordings
base2 = './preprocessed2/'; % Same here

% Grab files of interest
basedir = append(base,'behavior/');
files = dir(basedir);
files = files(3:end);

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
dates = names(:,11:16);
IDs = names(:,3:9);

%% Grab ERPS
for k = 1:size(IDs,1)

    % Loop ID
    fprintf('Running %s...\n',IDs(k,:))

    % Set dataset to clean
    data = initialize();
    data.digit = 0;
    data.ID = IDs(k,:);
    data.dir = base;
    data.date = dates(k,:);
    data(1).blocks = 1:4;
    data = processSNRTrials(data);

    % Get proportion correct
    prop(k) = length(data(1).idx) ./ length(data(1).snr);

    % Sort by background sound category
    type = data(1).type;  % type lists a 1 -> 6 label denoting condition
    types = unique(type); % unique sound labels (1 = babble, 2 = ...), 
                          % See the labels using for subplot 3 below

    % Loop & get proportion correct for each sound category
    for j = 1:length(types) % for each trial type
        % Find trials of that type
        idx = find(type == types(j));
        % Intersect outputs common elements between arrays, so I am taking
        % the length of whats common between trial type and data(1).idx,
        % which indexes correct trials. So in the end, this line divides
        % the number of correct trials of that trial type by the total
        % number of trials of that type
        crct(k,j) = length(intersect(idx,data(1).idx)) ./ length(idx);
    end

end


%%

% Load p3 behavior
p3 = load('./preprocessed2/GroupBehavior.mat','crct');
m9 = load('./preprocessedmp/GroupBehavior.mat','crct');

% Define colors
color = [0      0.42470 0.7410;
         0.6350 0.0780 0.1840;
         0.42940 0.1840 0.5560];

% Setup default figure parameters
set(0,'defaultLineLineWidth',2);
set(0,'defaultAxesFontSize',14);
set(0,'defaultAxesXGrid','on')
set(0,'defaultAxesYGrid','on')

% Fancy probability density plot over proportion (0 -> 1)
x = 0:0.01:1;
pd = fitdist(prop','kernel');
y = pdf(pd,x);

figure()
% Plot our PDF
subplot(3,1,1)
plot(x,y,'color',color(1,:))
hold on
fill([x , fliplr(x)],[y,zeros(1,length(y))],color(1,:),'FaceAlpha',0.3,'EdgeColor','none')
xlabel('Proportion Correct')
title('Raw Proportion Correct')
ylabel('Density')
box off

% Get z-scored proportion correct & find outliers & normies
z = zscore(prop);
idx = find(z >= -2.31 & z <= 2.31);
idx2 = setdiff(1:length(z),idx);

% Histogram of outliers & normies
subplot(3,1,2)
histogram(z(idx),10)
hold on
histogram(z(idx2),10)
title('Histograms Showing outliers via Z-score')
xlim([-4 4])
ylabel('# Participants')
xlabel('z-scored Prop Correct')
box off

% Violin plot with outliers removed
subplot(3,1,3)
pos = 1:6;
al_goodplot(crct(idx,:), pos,[],color(1,:),'left',[],[],0.3)
xlim([0 7])
ylim([0 1])
box off
xticks(1:6)
title('Violins with outliers removed')
xticklabels({'Babble','Factory','Fire','Freeway','Water','WN'})
xticklabels({'Babble','Factory','Fire','Freeway','Water','WN'})

labels = {'Babble','Factory','Fire','Freeway','Water','WN'};
labels = repelem(labels,length(idx),1);
C = crct(idx,:);
tbl = table(C(:),{labels{:}}.','VariableNames',{'Performance','Condition'});
writetable(tbl,'Performance.csv')

% Repeated measures ANOVA
data = array2table(crct(idx,:),'VariableNames',{'Babble','Factory','Fire','Freeway','Water','WN'});
wd = table([1 2 3 4 5 6]','VariableNames',{'Condition'});
rm = fitrm(data,'Babble-WN~1','WithinDesign',wd);
ranova(rm)

%%

% Load p3 behavior
p3 = load('./preprocessed2/GroupBehavior.mat','crct');
p3 = p3.crct;
m9 = load('./preprocessedm9/GroupBehavior.mat','crct');
m9 = m9.crct;

% Sort by mean correct
[~,idx] = sort(mean(p3),'ascend');
p3 = p3(:,idx);
m9 = m9(:,idx);

% Labels
labs = {'Babble','Factory','Fire','Freeway','Water','WN'};
labs = {labs{idx}};

% Define colors
color = [0      0.42470 0.7410;
         0.6350 0.0780 0.1840;
         0.42940 0.1840 0.5560];

% Setup default figure parameters
set(0,'defaultLineLineWidth',2);
set(0,'defaultAxesFontSize',14);
set(0,'defaultAxesXGrid','on')
set(0,'defaultAxesYGrid','on')

pos = 1:6;
al_goodplot(p3, pos,[],color(1,:),'left',[],[],0.3)
hold on
al_goodplot(m9, pos,[],color(2,:),'right',[],[],0.3)
xlim([0 7])
ylim([0 1])
pbaspect([2 1 1]);
box off
xticks(1:7)
title('+3dB vs -9dB Performance')
xticklabels(labs)
xticklabels(labs)

