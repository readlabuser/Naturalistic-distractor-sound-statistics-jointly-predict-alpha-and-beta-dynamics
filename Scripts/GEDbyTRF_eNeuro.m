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

% Prep parallel pool
nWrkrs = 8;
 
%% Process all data

% Intiialize group data structure
trfGED = struct();

% Loop through participants
for sub = 1:length(IDs)
    
    % Load dataset %
    % Loop ID
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to load
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'postGEIG/%s.mat'),data(1).ID);
    load(str);

    % Get model predictions
    foreDs = cellfun(@(X) X(:,3), stackDs, 'UniformOutput', false);
    fPred = mTRFpredict(foreDs,eegDs,fore);

    % Cross varidation (train: 70%, test: 30%)
    nT = length(fPred);
    crossval = 0;
    if crossval
        cv = cvpartition(1:nT,'HoldOut',0.2);
        train = setdiff(1:nT,cv.test);
        test = cv.test;
    else
        train = 1:nT;
        test = 1:nT;
    end

    % Build S and R from held-out ŷ_fg and residuals
    C = size(eegDs{1}, 2);
    S = zeros(C,C,nT); R = zeros(C,C,nT);
    parfor (tr = 1:nT, nWrkrs)

        % Grab trial data
        X = eegDs{train(tr)};  
        Y = fPred{train(tr)}; 

        % Get signal and reference covariance matrices
        S(:,:,tr) = (Y.' * Y ) / (size(Y,1) - 1);
        R(:,:,tr) = (X.' * X ) / (size(X,1) - 1);

    end

    % Get means
    Smu = squeeze(mean(S,3));
    Rmu = squeeze(mean(R,3));

    % Get normalized distances
    Sd = zscore(pdist2(Smu(:)',reshape(S,[],nT)'));
    Rd = zscore(pdist2(Rmu(:)',reshape(R,[],nT)'));

    % Truncate & remove
    thresh = 2.721;
    Sidx = find(abs(Sd) > thresh);
    Ridx = find(abs(Rd) > thresh);
    S(:,:,Sidx) = [];
    R(:,:,Ridx) = [];

    % Updated mean
    Smu = squeeze(mean(S,3));
    Rmu = squeeze(mean(R,3));

    % Shrinkage
    gamma = 1e-2;
    shrink = @(C) C*(1-gamma) + gamma*mean(eig(C))*eye(size(C));

    % GED
    [V,D] = eigs(Smu,shrink(Rmu),1,'largestabs');
    V = V ./ vecnorm(V);

    % Buildoutput structure
    trfGED(sub).S = Smu;
    trfGED(sub).R = Rmu;
    trfGED(sub).V = V;
    trfGED(sub).map = V' * Smu;
    trfGED(sub).train = train;
    trfGED(sub).test = test;
    trfGED(sub).filp = 0;
    
end

% Reloop & orient vectors and means to the group average
mu = mean(cat(1,trfGED(:).map))';
for sub = 1:length(trfGED)
    smap = trfGED(sub).map(:);
    if corr(smap,mu) < 0
        trfGED(sub).map = -trfGED(sub).map;
        trfGED(sub).V = -trfGED(sub).V;
        trfGED(sub).filp = 1;
    end
end

% Save group structure
save('./preprocessed2/GEDbyTRF_eNeuro.mat','trfGED','-v7.3')