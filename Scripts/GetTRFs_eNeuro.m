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
for sub = 1:size(IDs,1)

% Set dataset to clean
tic
data = initialize();
data(1).ID = IDs(sub,:);

% Check if previous version exists
str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
load(str,'data');

%% Section 1 Process behavior

% Set individual digit
data(1).digit = 0;
data(1).blocks = 1:4;
data = processSNRTrials(data);

%% Section 2 Basic evoked responses analysis

% Filter
[b,a] = butter(4,[1 15] ./ (data(1).fs / 2));
for i = 1:length(data)
    band{1} = filtfilt(b,a,double(data(i).EEG.data)')';
    data(i).EEG.band = band;
end

% Epoch
data(1).erpBack = [];
data(1).erpFore = [];
data(1).bWin = [0  3.5];
data(1).fWin = [-0.25  0.5];
data(1).plot = 0;
data = get_stim_mrkrs(data);
data = epoch(data);

%% Section 4 Find cross covariance with sound components

% Save ERP data
erp = data(1).erpFore(:,:,1:3:end);
back = data(1).erpBack;

% Get size to loop through
n = size(back,3);

% Setup base directory
directory = './sounds/CRCNSProject-main/Psychoacoustics/SoundParadigms/SNR_BackSounds_v3/';
foregrounds = genpath(sprintf('%sforesounds/',directory));
backgrounds = genpath(sprintf('%sbacksounds/',directory));
finalsounds = genpath(sprintf('%sfinalsounds/',directory));
foregrounds = strsplit(foregrounds,':')'; foregrounds = dir(foregrounds{1});
backgrounds = strsplit(backgrounds,':')'; backgrounds = dir(backgrounds{1});
finalsounds = strsplit(finalsounds,':')'; finalsounds = dir(finalsounds{1});

% Grab bad trials
[All,Bad,~] = GetGoodTrials(data);
good = setdiff(All,Bad);  % actually remove artifact trials

% Keep or and map to eeg
trials_orig = data(1).trials(ismember(data(1).trials,good));
[inAll,trials_eeg] = ismember(trials_orig,All);
trials_orig = trials_orig(inAll);
trials_eeg  = trials_eeg(inAll);

% Check proper trial alignment of sounds
foregrounds = foregrounds(3:602);
backgrounds = backgrounds(3:602);
finalsounds = finalsounds(4:603);
foregrounds = foregrounds(trials_orig);
backgrounds = backgrounds(trials_orig);
finalsounds = finalsounds(trials_orig);

% Setting up gamma filter bank
frange = [250 16000];
nfreqs = 32;
fsDesired = 200;
lagMin = -250;
lagMax = 500;

% Define box car formulas of desrired width
win = [0.1 0.2 0.3];

% Cleanup
eegDs = {};
finalDs = {};
backDs = {};
foreDs = {};
ftriggers = {};
btriggers = {};
si = {};
stackDs = {};

% Prep
for i = 1:length(trials_orig)
    
    % Process final sounds fro cross validation
    sfinal = fullfile(finalsounds(i).folder,finalsounds(i).name);
    [sfinal, Fs] = audioread(sfinal);
    fbank = gammatoneFilterBank(frange,nfreqs,'SampleRate',Fs);
    W = windowm(Fs,3,length(sfinal),100);
    sfinal1 = (sfinal(:,1)'.* W)';
    sfinal2 = fbank(sfinal(:,1));
    finalDs{i} = mTRFenvelope(sfinal1,Fs,fsDesired);
    % finalDsM{i} = mTRFenvelope(sfinal2,Fs,fsDesired);

    % Background sounds
    sback = fullfile(backgrounds(i).folder,backgrounds(i).name);
    [sback, Fs] = audioread(sback);
    sback1 = (sback(:,1)'.* W)';
    sback2 = fbank(sback(:,1));
    backDs{i} = ((mTRFenvelope(sback1 ,Fs,fsDesired)));

    % Get stationarity of background sound
    wins = round(win * fsDesired);
    si1 = 1 - (movvar(backDs{i},wins(1)) ./ movvar(finalDs{i},wins(1)));
    si2 = 1 - (movvar(backDs{i},wins(2)) ./ movvar(finalDs{i},wins(2)));
    si3 = 1 - (movvar(backDs{i},wins(3)) ./ movvar(finalDs{i},wins(3)));
    si{i} = zscore(mean([si1 si2 si3],2));

    % Foreground sounds
    sfore = fullfile(foregrounds(i).folder,foregrounds(i).name);
    [sfore, Fs] = audioread(sfore);
    sfore1 = (sfore(:,1)'.* W)';
    foreDs{i} = ((mTRFenvelope(sfore1 ,Fs,fsDesired)));

    % foreground onset trigger
    tr = round(resample(sfinal(:,2),fsDesired,Fs));
    tr = diff([0; tr > 0]);
    ftr = double(tr == 1);
    ftr(1:round(0.5*fsDesired)) = 0;  
    ftriggers{i} = ftr;

    % background onset trigger (trial starts at background onset)
    btr = zeros(size(ftr));
    btr(1) = 1;
    btriggers{i} = btr;

    % Stacked approach
    stackDs{i} = cat(2,backDs{i},btriggers{i},foreDs{i},ftriggers{i});

    % Downsample EEG
    eeg = squeeze(data(1).erpBackBP{1}(:,:,trials_eeg(i)))';
    eeg = mTRFresample(eeg,data(1).fs,fsDesired);
    
    % Ensure alignment
    nS = min([size(backDs{i},1), size(foreDs{i},1), size(ftriggers{i},1), size(btriggers{i},1), size(eeg,1)]);
    backDs{i}    = backDs{i}(1:nS,:);
    foreDs{i}    = foreDs{i}(1:nS,:);
    ftriggers{i} = ftriggers{i}(1:nS,:);
    btriggers{i} = btriggers{i}(1:nS,:);
    eegDs{i}     = eeg(1:nS,:);

end

% Removed empty trials
ok = ~cellfun(@isempty,backDs) & ~cellfun(@isempty,foreDs) & ~cellfun(@isempty,eegDs);
backDs = backDs(ok);
foreDs = foreDs(ok);
eegDs = eegDs(ok);
stackDs = stackDs(ok);
ftriggers = ftriggers(ok);
btriggers = btriggers(ok);

% Standardize all eeg
allEEG = cat(1,eegDs{:});          
muE = mean(allEEG,1);
sdE = std(allEEG,0,1);
sdE(sdE < 1e-6) = 1;
for k = 1:numel(eegDs)
    eegDs{k} = (eegDs{k} - muE) ./ sdE;  
end

% How are we doing ?
rB = rms(cat(1,backDs{:}));
rF = rms(cat(1,foreDs{:}));
fprintf('Fore/Back RMS ratio = %.2f (%.2f dB)\n', rF/rB, 20*log10(rF/rB));


%% Estimate and save mTRFs
lambdas = 10.^(-2:0.25:6);

% Build supplementary foreground model: envelope + onset
fore2Ds = cell(size(foreDs));
for k = 1:numel(foreDs)
    fore2Ds{k} = [foreDs{k}, ftriggers{k}];
end

% Cross-validate
[statsStack,t] = mTRFcrossval(stackDs,eegDs,fsDesired,1,lagMin,lagMax,lambdas,'zeropad',1);
[statsb,~]     = mTRFcrossval(backDs,eegDs,fsDesired,1,lagMin,lagMax,lambdas,'zeropad',1);
[statsf,~]     = mTRFcrossval(foreDs,eegDs,fsDesired,1,lagMin,lagMax,lambdas,'zeropad',1);
[statsfo2,~]   = mTRFcrossval(fore2Ds,eegDs,fsDesired,1,lagMin,lagMax,lambdas,'zeropad',1);

[~,idxStack] = max(mean(statsStack.r,[1 3])); lambdaStack(sub) = lambdas(idxStack);
[~,idxb]     = max(mean(statsb.r,[1 3]));     lambdab(sub)     = lambdas(idxb);
[~,idxf]     = max(mean(statsf.r,[1 3]));     lambdaf(sub)     = lambdas(idxf);
[~,idxfo2]   = max(mean(statsfo2.r,[1 3]));   lambdafo2(sub)   = lambdas(idxfo2);

% Train
mdl  = mTRFtrain(stackDs,eegDs,fsDesired,1,lagMin,lagMax,lambdaStack(sub),'zeropad',1);
fore = mTRFtrain(foreDs,eegDs,fsDesired,1,lagMin,lagMax,lambdaf(sub),'zeropad',1);   % legacy
back = mTRFtrain(backDs,eegDs,fsDesired,1,lagMin,lagMax,lambdab(sub),'zeropad',1);   % legacy
fore2= mTRFtrain(fore2Ds,eegDs,fsDesired,1,lagMin,lagMax,lambdafo2(sub),'zeropad',1);% supplement

% Save
chanlocs = data(1).EEG.chanlocs;
str = sprintf(append(base2,'postGEIG/%s.mat'),data(1).ID);
save(str,'mdl','fore','back','fore2','eegDs','stackDs','chanlocs','lambdas', ...
         'statsStack','statsb','statsf','statsfo2', ...
         'lambdaStack','lambdab','lambdaf','lambdafo2','-v7.3');
toc

end

