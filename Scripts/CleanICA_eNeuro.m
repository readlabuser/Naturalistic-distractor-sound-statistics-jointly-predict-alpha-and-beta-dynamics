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
basedir = append(base2,'cleaned/');
files = dir(basedir);
files = files(3:end);

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
% dates = names(:,1:7);
IDs = names(:,1:7);
% ex = [6 23];


%% Load

% Loop through subjects
for sub = 1 : length(IDs)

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
    % pop_viewprops(EEG(1),0,1:30)
    % uiwait()

    % Select components to reject
    thresholds = [nan nan; 0.8 1; 0.8 1; 0.8 1; 0.8 1; 0.8 1; nan nan];
    EEG(1) = pop_icflag(EEG(1),thresholds);
    EEG(1) = pop_subcomp(EEG(1),find(EEG(1).reject.gcompreject),0);

    % % Plot time perspective
    % pop_eegplot(EEG(1),0,1:30)
    % uiwait()

    % Remove components
    % EEG(1) = pop_subcomp(EEG(1));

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
save(str,'-v7.3');

end
