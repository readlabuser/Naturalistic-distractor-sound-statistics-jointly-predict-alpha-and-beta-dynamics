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
basedir = append(base,'behavior/');  
files = dir(basedir);
files = files(4:end);

% Remove
% ex = [1 2 3 13 15];
% files = files(setdiff(1:length(files),ex));

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
dates = names(:,11:16);
IDs = names(:,3:9);


%% Section 0 Setup parameters & load data

for j = 1 :length(IDs)

% Subject started with timer
tic
fprintf('Running %s...\n',IDs(j,:))

% Initialize
data = initialize();

% Specify file
data(1).blocks = 1:4;
data.ID = IDs(j,:);
data.date = dates(j,:);
data.dir = base;

% Load  & process EEG data
data = loadEEG(data);

% Section 1 Referencing & filtering
% Reference data
data = reference(data);

% Section 2 ICA cleaning
% Filter data
data = filterEEG(data);

% Run ICA cleaning
data = runICA(data);

% Save post - ica version
if ~isdir(fullfile(base2,'cleaned'))
    mkdir(fullfile(base2,'cleaned'))
end
str = sprintf(append(base2,'cleaned/%s.mat'),data(1).ID);
save(str,'data','-v7.3');

% Where are we?   
fprintf('Done in %0.2f \n',toc)

end

