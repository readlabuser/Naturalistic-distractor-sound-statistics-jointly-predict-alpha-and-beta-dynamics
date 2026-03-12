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
files = files(4:end);

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
% dates = names(:,11:16);
IDs = names(:,1:7);

% Get excluded indices
ex = [];
inc = setdiff(1:size(IDs,1),ex);
IDs = IDs(inc,:);


%% Section 0 Load Data

% Setup table
tbl = table([],[],[],[],[],...
            'VariableNames',{'Subject','Behavior','EEG','Trials_Orig','Trials_EEG'});

% Loop through participants
for sub = 1:size(IDs,1)

    % Set dataset to clean
    tic
    data = initialize();
    data(1).ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
    load(str,'data');

    % Set individual digit
    data(1).digit = 0;
    data(1).blocks = 1:4;
    data = processSNRTrials(data);

    % Epoch data
    data(1).bWin = [0  3.5];
    data(1).fWin = [-0.25  0.5];
    data(1).plot = 0;
    data = get_stim_mrkrs(data);
    data = epoch(data);

    % Grab bad trials
    [All,Bad, missing] = GetGoodTrials(data);

    % Align left and right trials will observed eeg data
    [trials_orig,~,trials_eeg]= intersect(data(1).trials, All);   % for resp/m/v/table Trial

    % Output table
    smltbl = table(sub,{data(1).trials},{All},{trials_orig},{trials_eeg},...
            'VariableNames',{'Subject','Behavior','EEG','Trials_Orig','Trials_EEG'});
    tbl = [tbl ; smltbl];

end

% Save table
save('./preprocessed2/p3dBdatasummary.mat','tbl','-v7.3');
writetable(tbl,'./preprocessed2/p3dBdatasummary.csv')
