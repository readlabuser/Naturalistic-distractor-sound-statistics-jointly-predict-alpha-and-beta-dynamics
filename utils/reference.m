function data = reference(data)

% Loop through size of data
for i = 1:length(data)

    % Get basic components
    eeg = data(i).EEG.data;
    eeg = double(eeg);
    stim = eeg(end,:);
    eeg = eeg(1 : end - 1 , :);

    if ~strcmp(data(i).EEG.chanlocs(64).labels,'STIM') 
    
        % Refrencing EEG data
        fprintf('Referencing EEG data...\n')
        if strcmp(data(i).ref,'Avg')
    
            % Get common average
            avg = mean(eeg);
    
            % Subtract from all channels
            eeg = eeg - avg;
    
        else
    
            % Find electrode location
            idx = find(contains({chans(1:64).labels},data(i).ref));
    
            % Subtract out
            eeg = eeg - squeeze(eeg(idx,:));
    
        end
        fprintf('Done.\n\n\n')
    

    else

        % Get basic components
        N = 64;             
        data(i).EEG.nbchan = N;
        s = sum(eeg, 1, 'omitnan');      

        % Common average reference
        eeg = eeg - (s ./ N);

        % Insert the missing ref channel at reference position
        idx = 18;
        eeg = cat(1, eeg(1:idx - 1,:), -(s ./ N), eeg(idx:end,:));

    end

    % Grab correct channel locations file
    if i == 1
        load('chanlocs.mat');
        data(i).EEG.chanlocs = chanlocs;
    else
        data(i).EEG.chanlocs = data(1).EEG.chanlocs;
    end

    % Detrend EEG?
    if isfield(data(i),'detrend')
        fprintf('Detrending EEG data...\n')
        eeg = detrend(eeg')';
        % eeg = zscore(eeg,[],2);
        fprintf('Done.\n\n\n')
    end

    % Reattach stim
    data(i).EEG.stim = stim;

    % Ship out references & detrended data
    data(i).EEG.data = eeg;

end

end