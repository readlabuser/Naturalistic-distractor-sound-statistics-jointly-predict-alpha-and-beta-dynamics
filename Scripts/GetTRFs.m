%% Housekeeping
clear
clc

% Set directory bases 
base = './data2m9/';          % Change "data" to "data2" to process longer ISI recordings
base2 = './preprocessedm9/'; % Same here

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

%% Section 0 Load Data
for sub = 1:size(IDs,1)

% Set dataset to clean
tic
data = initialize();
data(1).ID = IDs(sub,:);
% data(1).date = dates(sub,:);

% Check if previous version exists
str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
load(str,'data');

% % Set directory bases
% base = './data2/';          % Change "data" to "data2" to process longer ISI recordings
% base2 = './preprocessed2/'; % Same here
% 
% % Grab files of interest
% basedir = append(base,'behavior/');
% files = dir(basedir);
% files = files(3:end);
% 
% % Get list of subject IDs & dates
% names = cell2mat({files.name}.');
% dates = names(:,11:16);
% IDs = names(:,3:9);
% ex = [6 15 22 23 27 35];
% inc = setdiff(1:size(IDs,1),ex);
% IDs = IDs(inc,:);
% dates = dates(inc,:);

%% Section 1 Process behavior

% Set individual digit
data(1).digit = 0;
data(1).blocks = 1:4;
% data = processSNRTrials(data);

%% Section 2 Basic evoked responses analysis

% Filter
[b,a] = butter(4,[1 30] ./ (data(1).fs / 1));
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
erp = data.erpFore;
back = data.erpBack;

% Get size to loop through
n = size(back,3);

% Setup base directory
directory = './sounds/CRCNSProject-main/Psychoacoustics/SoundParadigms/SNR_BackSounds_minus9/';
foregrounds = genpath(sprintf('%sforesounds/',directory));
backgrounds = genpath(sprintf('%sbacksounds/',directory));
finalsounds = genpath(sprintf('%sfinalsounds/',directory));
foregrounds = strsplit(foregrounds,':')'; foregrounds = dir(foregrounds{1});
backgrounds = strsplit(backgrounds,':')'; backgrounds = dir(backgrounds{1});
finalsounds = strsplit(finalsounds,':')'; finalsounds = dir(finalsounds{1});

% Grab bad trials
[All,Bad] = GetGoodTrials(data);

% Remove bad trials
goodTrials = All;
goodTrials(Bad) = [];

% Remvoe bad trials from EEG
data(1).erpBackBP{1}(:,:,Bad) = [];

% Check proper trial alignment of sounds
foregrounds = foregrounds(3:602);
backgrounds = backgrounds(3:602);
finalsounds = finalsounds(4:603);
foregrounds = foregrounds(goodTrials);
backgrounds = backgrounds(goodTrials);
finalsounds = finalsounds(goodTrials);

% Setting up gamma filter bank
frange = [250 8000];
nfreqs = 16;
fsDesired = 200;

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
for i = 1:length(goodTrials)
    % Process final sounds fro cross validation
    sfinal = fullfile(finalsounds(i).folder,finalsounds(i).name);
    [sfinal, Fs] = audioread(sfinal);
    fbank = gammatoneFilterBank(frange,nfreqs,'SampleRate',Fs);
    W = windowm(Fs,3,length(sfinal),100);
    sfinal1 = (sfinal(:,1)'.* W)';
    % sfinal2 = cat(1,sfinal(:,1)',fbank(sfinal(:,1))')';
    finalDs{i} = mTRFenvelope(sfinal1,Fs,fsDesired);
    % finalDsM{i} = mTRFenvelope(sfinal2,Fs,fsDesired);

    % Background sounds
    sback = fullfile(backgrounds(i).folder,backgrounds(i).name);
    [sback, Fs] = audioread(sback);
    sback1 = (sback(:,1)'.* W)';
    % sback1 = sback1 / max(sback1);
    % sback2 = cat(1,sback(:,1)',fbank(sback(:,1))')';
    backDs{i} = zscore((mTRFenvelope(sback1 / max(sback1),Fs,fsDesired)));
    % backDsM{i} = mTRFenvelope(sback2,Fs,fsDesired);

    % Get stationarity of background sound
    wins = round(win * fsDesired);
    si1 = 1 - (movvar(backDs{i},wins(1)) ./ movvar(finalDs{i},wins(1)));
    si2 = 1 - (movvar(backDs{i},wins(2)) ./ movvar(finalDs{i},wins(2)));
    si3 = 1 - (movvar(backDs{i},wins(3)) ./ movvar(finalDs{i},wins(3)));
    si{i} = zscore(mean([si1 si2 si3],2));

    % Get triggers
    triggers = round(resample(sfinal(:,2),fsDesired,Fs));
    triggers = diff([0 ; triggers]);
    triggers(triggers ~= 1) = 0;
    ftriggers{i}  = triggers;
    ftriggers{i}(1:100) = 0;
    btriggers{i} = triggers;
    btriggers{i}(2:end) = 0;

    % Foreground sounds
    sfore = fullfile(foregrounds(i).folder,foregrounds(i).name);
    [sfore, Fs] = audioread(sfore);
    sfore1 = (sfore(:,1)'.* W)';
    % sfore2 = cat(1,sfore(:,1)',fbank(sfore(:,1))')';
    foreDs{i} = zscore((mTRFenvelope(sfore1,Fs,fsDesired)));
    % foreDsM{i} = mTRFenvelope(sfore2,Fs,fsDesired);

    % Stacked approach
    % stackDs{i} = mTRFenvelope(cat(2,sfore1,sback1),Fs,fsDesired);
    stackDs{i} = cat(2,backDs{i},btriggers{i},foreDs{i},ftriggers{i},si{i});
    dDs{i} = stackDs{i}(:,1) - stackDs{i}(:,2);
    bDs{i} = mTRFenvelope(cat(2,zeros(length(sback1),1),sback1),Fs,fsDesired);
    fDs{i} = mTRFenvelope(cat(2,sfore1,zeros(length(sback1),1)),Fs,fsDesired);

    % Downsample EEG
    eeg = squeeze(data(1).erpBackBP{1}(:,:,i))';
    eeg = zscore(eeg,[],'all');
    eegDs{i} = reshape(mTRFresample(eeg,data(1).fs,fsDesired),[],64);
end

% Cat
% eegDs = cat(3,eegDs{:});
% foreDs = cat(3,foreDs{:});
% backDs = cat(3,backDs{:});

%%
% K fold cross validation
lambdas = 10.^(-2:0.5:6);
% [stats,~,~,t] = mTRFattncrossval(foreDs,backDs,eegDs,fsDesired,1,-250,750,lambdas,'corr','spearman'); %,'window',0.5);
% [~,idx] = max(mean(stats.acc,2));
% lambda(sub) = lambdas(idx);

[statssi,t] = mTRFcrossval(si,eegDs,fsDesired,1,-250,500,lambdas);
[statsb,t] = mTRFcrossval(backDs,eegDs,fsDesired,1,-250,500,lambdas);
[statsf,t] = mTRFcrossval(foreDs,eegDs,fsDesired,1,-250,500,lambdas);
[statsbo,t] = mTRFcrossval(btriggers,eegDs,fsDesired,1,-250,500,lambdas);
[statsfo,t] = mTRFcrossval(ftriggers,eegDs,fsDesired,1,-250,500,lambdas);
[stats,t] = mTRFcrossval(stackDs,eegDs,fsDesired,1,-250,500,lambdas);
[~,idx] = max(mean(stats.r,[1 3]));
lambda(sub) = lambdas(idx);

% [statsf,t] = mTRFcrossval(foreDs,eegDs,fsDesired,1,-250,750,lambdas);%,'window',0.5);
% [~,idxf] = max(mean(statsf.r,[1 3]));
% lambdaf(sub) = lambdas(idxf);

% Get foreground & background models
mdl = mTRFtrain(stackDs,eegDs,fsDesired,1,-250,500,lambda(sub));
% fore = mTRFtrain(foreDs,eegDs,fsDesired,1,-250,750,lambdaf(sub));
% diff = mTRFtrain(dDs,eegDs,fsDesired,1,-250,750,lambdaf(sub));
% 
% % Get model predicitions
% [bPred,~] = mTRFpredict(backDs,eegDs,back);
% [fPred,~] = mTRFpredict(foreDs,eegDs,fore);
% [dPred,~] = mTRFpredict(dDs,eegDs,diff);

% % Loop through good trials again
% for trial = 1:length(goodTrials)
%     % Get background & foreground covariance
%     dC(trial,:,:) = cov(dPred{trial});
%     eC(trial,:,:) = cov(eegDs{trial});
%     bC(trial,:,:) = cov(bPred{trial});
%     fC(trial,:,:) = cov(fPred{trial});
% end

% 
% % % Setup 
% data(1).fsDesired = 250;
% data(1).sounds = finalsounds;
% data(1).window = 200;
% data(1).exponents = linspace(-2,4,7);
% data(1).trainPrcnt = 0.8;
% data(1).lag = [-250 500];
% 
% % Run parameter tuning
% data = findLambda(data);
% 
% % Fine minimum
% error = mean(data(1).E,2);
% [~,e] = min(error);
% lambda(k) = 10 ^ data(1).exponents(e);
% 
% %% Run final analyses
% 
% % Grab ridge regression function
% fsDesired = 250;
% 
% % Setting up gamma filter bank
% frange = [250 8000];
% nfreqs = 256;
% 
% % Loop through trials
% for i = 1: size(data(1).erpBackBP{1},3)
% 
%     % Get foreground & background locations
%     back = fullfile(backgrounds(i).folder,backgrounds(i).name);
%     fore = fullfile(foregrounds(i).folder,foregrounds(i).name);
% 
%     % Load foreground and background sounds
%     [tmp1, Fs] = audioread(back);
%     [tmp2, ~] = audioread(fore);
% 
%     % Smooth background 
%     W = windowm(Fs,3,length(tmp1),100);
%     tmp1 = (tmp1' .* W)';
% 
%     % Define frequencies for filter bank
%     fbank = gammatoneFilterBank(frange,nfreqs,'SampleRate',Fs);
% 
%     % Apple filter bank to data
%     tmp1 = fbank(tmp1);
%     tmp2 = fbank(tmp2);
% 
%     % Take the hilbert transform & average
%     tmp1 = mean(abs(hilbert(tmp1)),2);
%     tmp2 = mean(abs(hilbert(tmp2)),2);
% 
%     % Downsample EEG
%     factor = round(data(1).fs / fsDesired);
%     eegDs = downsample(squeeze(data(1).erpBackBP{1}(:,:,i))',factor)';
% 
%     % Downsample speech
%     factor = round(Fs / fsDesired);
%     backDs = decimate(tmp1,factor);
%     foreDs = decimate(tmp2,factor);
%     backDs = backDs(1:size(eegDs,2));
%     foreDs = foreDs(1:size(eegDs,2));
% 
%     % Setup time lag
%     start = floor(-250 / 1e3 * fsDesired);
%     fin = ceil(500 / 1e3 * fsDesired);
%     lags = start:fin;
% 
%     % Create lagged stimulus representations
%     backLag = lagGen(backDs,lags,1,1)';
%     foreLag = lagGen(foreDs,lags,1,1)';
% 
%     % Setup spare matrix
%     I = sparse(eye(size(backLag,1))); I(1,1) = 0;
%     M = lambda(k) * I * fsDesired;
%     ridge = @(X,Y,M) (X' * X + M) \ (X' * Y) * fsDesired;
% 
%     % Get temporal response functions
%     backTRF = ridge(backLag',eegDs',M);
%     foreTRF = ridge(foreLag',eegDs',M);
% 
%     % True lag indices
%     d = size(foreTRF,1) - length(lags);
% 
%     % Save TRFs
%     btrf(:,:,i) = backTRF(d + 1 : end,:);
%     ftrf(:,:,i) = foreTRF(d + 1 : end,:);
% 
%     % Save stimulus following response
%     bFollow(:,:,i) = backTRF(d + 1 : end,:)' * backLag(d + 1 : end,:) / fsDesired;
%     fFollow(:,:,i) = foreTRF(d + 1 : end,:)' * foreLag(d + 1 : end,:) / fsDesired;
% 
%     % Crosse toolbox way
%     backmdl = mTRFtrain(backDs,eegDs',250,1,-250,500,lambda(k),'type' ,'multi','verbose',0);
%     foremdl = mTRFtrain(foreDs,eegDs',250,1,-250,500,lambda(k),'type' ,'multi','verbose',0);
% 
%     % Get predictions
%     backpred = mTRFpredict(backDs,eegDs',backmdl);
%     forepred = mTRFpredict(foreDs,eegDs',backmdl);
% 
%     % Get Spatial covariances
%     r(i,:,:) = (backpred * backpred') / (size(backpred,2) - 1);
%     s(i,:,:) = (forepred * forepred') / (size(forepred,2) - 1);
% 
%     % Crosse TS
%     crosseback(:,:,i) = squeeze(backmdl.w);
%     crossefore(:,:,i) = squeeze(foremdl.w);
%     crossebacktop(:,i) = squeeze(backmdl.b);
%     crosseforetop(:,i) = squeeze(foremdl.b);
% 
% end
% 
% % Cleanup
% clearvars -except bFollow fFollow btrf ftrf data IDs base2 base lambda crosseback crossefore crossebacktop crosseforetop

% Save post genEig data
chanlocs = data(1).EEG.chanlocs;
str = sprintf(append(base2,'mtrfs/%s.mat'),data(1).ID);
save(str,'mdl','eegDs','stackDs','chanlocs','lambdas','statssi','stats','statsb','statsf','statsbo','statsfo','-v7.3');
toc

% % Grab files of interest
% basedir = append(base,'behavior/');
% files = dir(basedir);
% files = files(3:end);
% 
% % Get list of subject IDs & dates
% names = cell2mat({files.name}.');
% dates = names(:,11:16);
% IDs = names(:,3:9);
% ex = [6 15 22 23 27 35];
% inc = setdiff(1:size(IDs,1),ex);
% IDs = IDs(inc,:);
% dates = dates(inc,:);


end

