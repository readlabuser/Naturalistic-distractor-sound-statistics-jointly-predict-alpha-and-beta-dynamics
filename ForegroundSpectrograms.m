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

%% Loop & process data 

% Load
load('./preprocessed2/BackgroundSpectrograms.mat','totbase', 'evobase', 'indbase')

% Choose participant
for sub = 17:length(IDs)

    tic
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to clean
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
    load(str,'data');
    
    % Grab EEG & epoch
    chanlocs = data(1).EEG.chanlocs;

    % Setup parameters
    fs = data(1).fs;
    data(1).nsteps = 35; nsteps = data(1).nsteps;
    data(1).frange = [1 50]; frange = data(1).frange;
    data(1).ncycles = [3 12]; ncycles = data(1).ncycles;
    data(1).filtType = "wavelet";

    % Filter, epoch data, & grab trial types
    data = filterEEG(data);
    data(1).fWin = [-0.75  1.25];
    data(1).bWin = [ 3.00  3.50];
    data = epoch(data);

    % Setup time
    t2 = data(1).tFore;

    % Unload wavelet and raw data
    fDat = data(1).erpForeWT;
    erp = data(1).erpFore;

    % Consolidate bad trials
    data(1).digit = 0;
    data = processSNRTrials(data);
    [All,Bad] = GetGoodTrials(data);
    all = @(x) reshape(((x - 1) * 3 + [1 2 3])',[],1);

    % Remove bad trials
    goodTrials = All;
    goodTrials(Bad) = [];

    % Find all good & correct trials
    if ~isempty(Bad)
        fDat(:,:,:,all(Bad)) = [];
        erp(:,:,all(Bad)) = [];
    end
    fDat = fDat(:,:,:,1:3:end);
    erp = erp(:,:,1:3:end);

    % Get trial type indices
    types = 1:6;
    [goodTrials,~,iT] = intersect(goodTrials,data(1).trials);
    Alltype = data(1).type(iT);

    % Clean memory
    clearvars data

    % Loop through sound conditions
    for j = 1:length(types)
        type = find(Alltype == types(j));

        %%% Background Sounds
        % % Get total power Back
        % tottmp(j,:,:,:) = squeeze(mean(abs(ERP(:,:,:,type)),4));

        % Get total power Fore
        tottmp2(j,:,:,:) = squeeze(mean(abs(fDat(:,:,:,type)),4));

        % %  prep for evoekd & induced activirty
        % reg = back(:,:,type);
        % 
        % % Get evoked & activity
        % evoked = mean(reg,3);
        % induced1 = reg - evoked;
        % 
        % % Wavelet transform for evoked power
        % [evotmp(j,:,:,:), ~] = wavecwt(squeeze(evoked)', fs,frange, ncycles, nsteps,'lin');


        %  prep for evoekd & induced activirty
        reg2 = erp(:,:,type);

        % Get evoked & activity
        evoked2 = mean(reg2,3);
        induced2 = reg2 - evoked2;

        % Wavelet transform for evoked power
        [evotmp2(j,:,:,:), ~] = wavecwt(squeeze(evoked2)', fs,frange, ncycles, nsteps,'lin');

       
        % Loop through trials
        for trial = 1:size(induced2,3)
            % % Background
            % [tf(:,:,:,trial), ~] = wavecwt(squeeze(induced1(:,:,trial))', fs,frange, ncycles, nsteps,'lin');
            % Foreground
            [wt(:,:,:,trial), frex] = wavecwt(squeeze(induced2(:,:,trial))', fs,frange, ncycles, nsteps,'lin');
        end

        % % Get induced power
        % indtmp(j,:,:,:) = squeeze(mean(abs(tf),4));
        % tf = [];

        % Get induced power
        indtmp2(j,:,:,:) = squeeze(mean(abs(wt),4));
        wt = [];

    end

    % Cut out edge artefacts
    % idx1 = find(t1 >= -0.5 & t1 <= 3.5 );
    idx2 = find(t2 >= -0.5 & t2 <= 1.0 );
    % t1 = t1(idx1);
    t2 = t2(idx2);
    % totB = tottmp(:,:,:,idx1);
    % evoB = abs(evotmp(:,:,:,idx1));
    % indB = indtmp(:,:,:,idx1);
    totF = tottmp2(:,:,:,idx2);
    evoF = abs(evotmp2(:,:,:,idx2));
    indF = indtmp2(:,:,:,idx2);

    % Setup new time idx for baseline normalziation
    % idx = find(t1 < 0);
    idx2 = find(t2 < 0);

    % Initialize variables
    if sub == 1
        % totBack = zeros([length(IDs) size(totB)]);
        % evoBack = zeros([length(IDs) size(totB)]);
        % indBack = zeros([length(IDs) size(totB)]);
        totFore = zeros([length(IDs) size(totF)]);
        totFore = zeros([length(IDs) size(totF)]);
        totFore = zeros([length(IDs) size(totF)]);
        totFore2 = zeros([length(IDs) size(totF)]);
        totFore2 = zeros([length(IDs) size(totF)]);
        totFore2 = zeros([length(IDs) size(totF)]);
    end

    % Perform dB normalization
    % evoB = abs(evoB);
    % totbase = mean(totB(:,:,:,idx),4);
    % evobase = mean(evoB(:,:,:,idx),4);
    % indbase = mean(indB(:,:,:,idx),4);
    totbase2 = mean(totF(:,:,:,idx2),4);
    evobase2 = mean(evoF(:,:,:,idx2),4);
    indbase2 = mean(indF(:,:,:,idx2),4);
    % totBack(sub,:,:,:,:) = 20 * log10(totB ./ totbase);
    % evoBack(sub,:,:,:,:) = 20 * log10(evoB ./ evobase);
    % indBack(sub,:,:,:,:) = 20 * log10(indB ./ indbase);
    totFore(sub,:,:,:,:) = 20 * log10(totF ./ squeeze(totbase(sub,:,:,:)));
    evoFore(sub,:,:,:,:) = 20 * log10(evoF ./ squeeze(evobase(sub,:,:,:)));
    indFore(sub,:,:,:,:) = 20 * log10(indF ./ squeeze(indbase(sub,:,:,:)));
    totFore2(sub,:,:,:,:) = 20 * log10(totF ./ squeeze(totbase2));
    evoFore2(sub,:,:,:,:) = 20 * log10(evoF ./ squeeze(evobase2));
    indFore2(sub,:,:,:,:) = 20 * log10(indF ./ squeeze(indbase2));

    % Cleanup round 2
    clearvars totB evoB indB totF evoF indF 

    % Finished
    fprintf('finished %s in %0.1f minutes\n',IDs(sub,:),toc / 60);

end

% Clean and save
clearvars -except  t2 frex totFore evoFore indFore totFore2 evoFore2 indFore2 totbase evobase indbase chanlocs
save('./preprocessed2/ForegroundSpectrograms.mat','-v7.3')