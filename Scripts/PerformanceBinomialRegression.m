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

% % Get excluded indices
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

% Load sound statistics file
load('Distances.mat')
% m = -m';

%% Gather participant data

% Initialize table
tbl = table([],[],[],[],'VariableNames',{'ID','Mdist','Invar','Correct'});

% Choose participant
for sub = 1:length(IDs)

    % Start counter
    tic
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to clean
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
    load(str,'data');

    % Gather responses
    data(1).digit = 0;
    data(1).blocks = 1:4;
    data = processSNRTrials(data);
    resp = zeros(size(data(1).response,2),1);
    crct = data(1).idx;
    resp(crct) = 1;
    % nums = data(1).nums;
    % response = data(1).response;
    % resp(nums == response) = 1;
    % resp = mean(resp)';
    mu(sub) = length(crct) ./ length(resp);

    % Build small table
    idx = data(1).trials;
    id = repmat(sub,length(resp),1);
    smltbl = table(id,m(idx)',-v(idx),resp,'VariableNames',{'ID','Mdist','Invar','Correct'});
    tbl = cat(1,tbl,smltbl);
end
%% Post process
% Setup formula
f1 = "Correct ~ Invar + Mdist + (1 | ID)";
f2 = "Correct ~ Invar + (1 | ID)";

% Categorical ID
tbl.ID = categorical(tbl.ID);   

% (optional but usually better than MPL for GLME)
mdl1 = fitglme(tbl, f1, 'Distribution','binomial','Link','logit','FitMethod','Laplace');
mdl2 = fitglme(tbl, f2, 'Distribution','binomial','Link','logit','FitMethod','Laplace');
mdl  = mdl2;
compare(mdl1,mdl2)

% sanity check: do we actually have nonzero random-intercept variance?
% disp(mdl.CovarianceParameters)   % look for a nonzero estimate for (1|ID)
re = randomEffects(mdl);         % BLUPs per subject


%% Figure

% Basic figure parameters
set(0,'defaultLineLineWidth',2);
set(0,'defaultAxesFontSize',14);
set(0,'defaultAxesXGrid','on')
set(0,'defaultAxesYGrid','on')

% Define colormap
color = [0      0.4470 0.7410;
         0.6350 0.0780 0.1840];

% 1) Grid over Invar (hold Mdist constant at its mean)
invarRange = linspace(min(-v,[],'all'), max(-v,[],'all'), 200).';
mdist_const = mean(tbl.Mdist, 'omitnan');

% For population-level (marginal) predictions, ID value is irrelevant when Conditional=false.
dummyID = tbl.ID(1);   % any valid ID
newtbl = table( ...
    repmat(dummyID, numel(invarRange), 1), ...
    repmat(mdist_const, numel(invarRange), 1), ...
    invarRange, ...
    zeros(numel(invarRange),1), ...
    'VariableNames', {'ID','Mdist','Invar','Correct'});

% 2) Population curve with 95% CI
[pop_pred, pop_CI] = predict(mdl, newtbl, 'Conditional', false, 'Alpha', 0.05);  % probabilities

figure; hold on;
% Shaded CI band
x = invarRange;
ci_lo = pop_CI(:,1);
ci_hi = pop_CI(:,2);
fill([x; flipud(x)], [ci_lo; flipud(ci_hi)], color(1,:), ...
     'EdgeColor','none', 'FaceAlpha',0.3);

% Population mean curve
plot(x, pop_pred, 'color',color(1,:), 'LineWidth', 2);

% % 3) Subject-specific curves (random intercepts), light gray
% uids = unique(tbl.ID);
% for k = 1:numel(uids)
%     nt = newtbl;
%     nt.ID(:) = uids(k);  % use this subject's intercept
%     subj_pred = predict(mdl, nt, 'Conditional', true);  % includes that subject's random intercept
%     plot(x, subj_pred, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.75);
%     hold on
% end

% 4) Cosmetics
xlabel('Stationarity (z-score)');
ylabel('P(Correct)');
title('Distractor Stationarity & Performance');
ylim([0.9 1]);
xlim([-3.5 1.5])
yticks([0.8 0.85 0.9 0.95 1])
xticks([-3.5:0.5:2])
pbaspect([3 1.75 1])
grid on;
uistack(findobj(gca,'Type','line','-and','Color',[0 0 0]), 'top');  % keep black curve above gray lines
legend({'95% CI (population)','Population prediction',''}, ...
       'Location','best');
hold off;