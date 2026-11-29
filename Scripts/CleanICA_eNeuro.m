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
basedir = append(base2,'cleaned/');
files = dir(basedir);
files = files(3:end);

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
IDs = names(:,1:7);

finalDir = append(base2,'final/');
keep = false(size(IDs,1),1);

%% Load

% Loop through subjects
for sub = 1 : size(IDs,1)

% Set dataset to clean
ID = IDs(sub,:);

% Check if previous version exists
str = sprintf(append(base2,'cleaned/%s.mat'),ID);
load(str);

% Create temporary data structure
tmp = data;

% Grab datasaet
for block = 1:length(tmp)
    % Allocate block
    EEG = tmp(block).EEG;

    % Run ICAlabel
    EEG(1) = pop_iclabel(EEG(1),'Default');

    % Select components to reject
    thresholds = [nan nan; 0.8 1; 0.8 1; 0.8 1; 0.8 1; 0.8 1; nan nan];
    EEG(1) = pop_icflag(EEG(1),thresholds);
    rejIdx = find(EEG(1).reject.gcompreject);
    EEG(1) = pop_subcomp(EEG(1),rejIdx,0);

    tmp(block).nRejIC = numel(rejIdx);

    EEG(1) = eeg_interp(EEG(1), tmp(block).EEG(1).origChanlocs);

    % % Plot time perspective

    % Re constribute data
    tmp(block).EEG = EEG(1);
end

% Retransfer to data
data = tmp;

% Process stim markers
data(1).plot = 0;
data = get_stim_mrkrs(data);

% Save fully preprocessed version folder
if ~isdir(append(base2,'final/'))
    mkdir(append(base2,'final/'));
end
str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
save(str,'data','-v7.3');

end
