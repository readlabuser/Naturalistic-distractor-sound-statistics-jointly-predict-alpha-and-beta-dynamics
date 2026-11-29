%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026 and Laila Almotwaly 11/29/2026

% Housekeeping
clear
clc

% Set directory bases
base = './data2/';
base2 = './preprocessed2/';

% Grab files of interest
basedir = append(base2,'final/');
allF = dir(basedir); allF = allF(~ismember({allF.name}, {'.','..'}));
extra = {allF(~(startsWith({allF.name}, 'sub_') & endsWith({allF.name}, '.mat'))).name};
assert(isempty(extra), 'S03: final/ holds more than sub_*.mat (%s); move these out, as Exclude.mat indices depend on the listing', strjoin(extra, ', '));
files = dir(append(basedir,'sub_*.mat'));
[~, ord] = sort({files.name}); files = files(ord);

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
IDs = names(:,1:7);

% Get excluded indices
prop = nan(1,size(IDs,1));

%% Section 0 Load Data

% Setup table
tbl = table([],[],[],[],[],[],[],[],...
            'VariableNames',{'Subject','Behavior','EEG','Trials_Orig','Trials_EEG','RmChan','BadBehave','RejICs'});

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
    prop(sub) = length(data(1).idx) ./ length(data(1).snr);

    % Epoch data
    data(1).bWin = [0  3.5];
    data(1).fWin = [-0.25  0.5];
    data(1).plot = 0;
    data = get_stim_mrkrs(data);
    data = epoch(data);

    % Grab bad trials
    [All,Bad, missing] = GetGoodTrials(data);

    % Align left and right trials will observed eeg data
    [trials_orig,~,trials_eeg]= intersect(data(1).trials, All);

    % Loop through data structs
    nchan = zeros(1,length(data)); nICs = nan(1,length(data));
    for d = 1:length(data)
        % Unpack EEG
        EEG = data(d).EEG;

        % Get number of removed channels
        try
            nchan(d) = length(EEG.chaninfo.removedchans);
        catch
            nchan(d) = 0;
        end

        % Get removed ICs
        nICs(d) = NaN;
        if isfield(data(d),'nRejIC') && ~isempty(data(d).nRejIC)
            nICs(d) = data(d).nRejIC;
        elseif isfield(EEG,'etc') && isfield(EEG.etc,'icaweights_beforerms') && ~isempty(EEG.etc.icaweights_beforerms)
            nICs(d) = size(EEG.etc.icaweights_beforerms,1) - size(EEG.icaweights,1);
        end
    end

    badBehave = 0;

    % Output table
    smltbl = table(sub,{data(1).trials},{All},{trials_orig},{trials_eeg},mean(nchan),badBehave,mean(nICs),...
            'VariableNames',{'Subject','Behavior','EEG','Trials_Orig','Trials_EEG','RmChan','BadBehave','RejICs'});
    tbl = [tbl ; smltbl];

end

zProp = zscore(prop);
ex = find(zProp < -2.31 | zProp > 2.31);
tbl.BadBehave = double(ismember(tbl.Subject, ex));
fprintf('Behavioural outliers (|z| > 2.31): %s (z = %s)\n', strjoin(cellstr(IDs(ex,:)),', '), num2str(zProp(ex),'%.2f '));

% Save table
save('./preprocessed2/p3dBdatasummary.mat','tbl','-v7.3');
writetable(tbl,'./preprocessed2/p3dBdatasummary.csv')

% Reject based off of bad ICAs
rej = tbl{:,8};
assert(all(isfinite(rej)), 'S03: rejected-IC count missing for %s -- rerun S02b_CleanICA', strjoin(cellstr(IDs(~isfinite(rej),:)), ', '));
zRej = zscore(rej);
idx = find(zRej > -2.31 & zRej < 2.31);
idx2 = setdiff(1:length(zRej),idx);

% Build full exclusion
exclude = cat(2,ex,idx2);

% Save subjects to exclude
exIDs = cellstr(IDs(unique(exclude),:))';
fprintf('Exclude.mat: %d excluded: %s\n', numel(exIDs), strjoin(exIDs, ', '));
save(fullfile(base2,'Exclude.mat'),'exclude','exIDs')
