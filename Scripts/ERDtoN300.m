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


%% Get projections and build table

% Grab Clusters
load('ClusterIndices.mat')

% Grab TRF GED comps
load('./preprocessed2/GEDofTRFcomps.mat');
 
% Initialize GAM table 
tbl = table([],[],[],[],[],[],'VariableNames', ...
    {'Subject','Trial','lAlpha','lBeta','N300','Digit'});

% Load alpha and beta frequency parameters
load('./preprocessed2/AlphaBetaRanges.mat')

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
    str = sprintf(append(base2,'postGEIG/%s.mat'),data(1).ID);
    load(str,'data');

    % Filter and epoch
    data(1).epoch = "both";
    data(1).bWin = [3 3.5];
    data(1).fWin = [-0.75 1];
    data = epoch(data);

    % grab bad trials
    [All,Bad,missing] = GetGoodTrials(data);

    % Define function mapping to foreground
    b2f = @(x) reshape(((x - 1) * 3 + [1 2 3])',[],1);

    % Remove bad trials from eeg
    fs = data(1).fs;
    goodTrials = All;
    goodTrials(Bad) = [];
    goodTrials = b2f(goodTrials');
    fDat = double(data(1).erpFore);
    fDat(:,:, b2f(Bad)) = [];
    erp = squeeze(mean(fDat,3));
    fDat1 = fDat - erp;
    % Get Signal & Reference Covariance matrices
    chanlocs = data(1).EEG.chanlocs;

    % Prep time
    t = data(1).tFore;
    tIdx = find(t > -0.25 & t < 0.75);
    t = t(tIdx);

    % Snatch eigenvectors
    vtrf = Vtrf(sub,:)';

    % Initialize accuracy & time matrices
    acc = [];
    trials = [];
    resplA = [];
    resplB = [];
    respN3 = [];
    lA = [];
    lB = [];
    N3 = [];
    digit = [];

    % Setup digit indices
    first = 1:3:length(goodTrials);
    second = 2:3:length(goodTrials);
    third = 3:3:length(goodTrials);

    % Loop through trials
    for trial = 1:length(goodTrials)

        % Snatch our trial
        snatched = squeeze(fDat1(:,:,trial))';

        % Get alpha and beta filtered data
        dim = 1;
        [atmp, ~] = wavecwt(snatched, fs, aFreqs, aCycles, aSteps,'lin');
        [btmp, ~] = wavecwt(snatched, fs, bFreqs, bCycles, bSteps,'lin');
        A = squeeze(mean(abs(atmp),dim))';
        B = squeeze(mean(abs(btmp),dim))';

        % Clip time
        A = A(tIdx,:);
        B = B(tIdx,:);

        % Get TRF projection
        snatched = squeeze(fDat(:,:,trial))';
        X = snatched(tIdx,:);
        X = X - mean(X,1);
        respN3(:,trial) = X * vtrf;

        % Get alpha trial projection
        A = A - mean(A,1);
        % A = A ./ std(A,0,1);
        resplA(:,trial) = mean(A(:,lAC),2);
 
        % Get beta trial projection
        B = B - mean(B,1);
        % B = B ./ std(B,0,1);
        resplB(:,trial) = mean(B(:,lBC),2);

        % Baseline normalize
        baseIdx = find(t > -0.25 & t < 0);
        resplA(:,trial) = resplA(:,trial) - mean(resplA(baseIdx,trial), 1);
        resplB(:,trial) = resplB(:,trial) - mean(resplB(baseIdx,trial), 1);
        respN3(:,trial) = respN3(:,trial) - mean(respN3(baseIdx,trial), 1);

        % Time windows of interest
        aWin = find(t > 0.5);
        bWin = find(t > 0 & t < 0.3);
        nWin = find(t > 0);

        % Clip responses & get components
        lA(trial) = mean(resplA(aWin,trial));
        lB(trial) = mean(resplB(bWin,trial));
        N3(trial) = min(respN3(nWin,trial));

        % Add digit level effect
        if ismember(trial,first)
            digit = [digit , 1];
        elseif ismember(trial,second)
            digit = [digit , 2];
        else
            digit = [digit , 3];
        end

        % Setup trials array
        trials = [trials, trial];

    end

    % Build tables for LME % 
    % Build small table
    id = repmat({IDs(sub,:)},size(trials,1), size(trials,2));
    smltbl = table(id(:),trials(:),lA(:),lB(:),N3(:),digit(:),'VariableNames', ...
             {'Subject','Trial','lAlpha','lBeta','N300','Digit'});

    % Build big table
    tbl = [tbl ; smltbl];

    % Finished
    fprintf('finished %s in %0.1f minutes\n',IDs(sub,:),toc / 60);

end

% Save important stuff
writetable(tbl,'./preprocessed2/AlphaBetaAndN300.csv')
save('./preprocessed2/AlphaBetaAndN300.mat','-v7.3')

%% Setup regression

% Make Subject categorical (this is the grouping variable in the model)
tbl.Subject = categorical(tbl.Subject);

% Formulas
f1 = 'N300 ~ 1 + lBeta + (1|Subject)';
f2 = 'lAlpha ~ 1 + N300 + (1|Subject)';

% Fit GLME models with Gaussian identity
mdl1 = fitglme(tbl, f1, ...
    'Distribution','Normal', ...
    'Link','identity', ...
    'FitMethod','Laplace');

mdl2 = fitglme(tbl, f2, ...
    'Distribution','Normal', ...
    'Link','identity', ...
    'FitMethod','Laplace');

% Random effects (BLUPs) per subject
re1 = randomEffects(mdl1);
re2 = randomEffects(mdl2);

