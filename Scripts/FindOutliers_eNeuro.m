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
    type = data(1).type;
    types = unique(type);
                          % See the labels using for subplot 3 below

    % Loop & get proportion correct for each sound category
    for j = 1:length(types)
        % Find trials of that type
        idx = find(type == types(j));
        % Intersect outputs common elements between arrays, so I am taking
        % which indexes correct trials. So in the end, this line divides
        % the number of correct trials of that trial type by the total
        % number of trials of that type
        crct(k,j) = length(intersect(idx,data(1).idx)) ./ length(idx);
    end

end

zAll = zscore(prop);
fprintf('Original outlier rule, all %d behaviour files, |z| > 2.31: %s\n', numel(prop), strjoin(cellstr(IDs(abs(zAll) > 2.31,:)), ', '));
filesInc = dir(append(base2,'final/')); filesInc = filesInc(3:end);
namesInc = cell2mat({filesInc.name}.'); IDsInc = namesInc(:,1:7);
load(fullfile(base2,'Exclude.mat'))
IDsInc = IDsInc(setdiff(1:size(IDsInc,1),exclude),:);
keepInc = ismember(cellstr(IDs), cellstr(IDsInc));
assert(sum(keepInc) == size(IDsInc,1), 'S04b: %d of %d included subjects have a behaviour file', sum(keepInc), size(IDsInc,1));
fprintf('Not in the analysis sample: %s\n', strjoin(cellstr(IDs(~keepInc,:)), ', '));
IDs = IDs(keepInc,:); prop = prop(keepInc); crct = crct(keepInc,:);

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
fprintf('Same rule within the %d analysis subjects, |z| > 2.31 (shown only, kept in the results): %s\n', length(z), strjoin(cellstr(IDs(idx2,:)), ', '));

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

% Violin plot of the analysis sample
idx = 1:length(z);
subplot(3,1,3)
pos = 1:6;
al_goodplot(crct(idx,:), pos,[],color(1,:),'left',[],[],0.3)
xlim([0 7])
ylim([0 1])
box off
xticks(1:6)
title('Violins, analysis sample')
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
