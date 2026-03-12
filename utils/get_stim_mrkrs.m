function data = get_stim_mrkrs(data)

% Loop through size of data
for i = 1:length(data)

    % Setup bad trials
    data(i).badTrials = [];
    data(i).fs = data(i).EEG.srate;

    % Grab EEG
    eeg = data(i).EEG.data;

    % Grab raw stim
    stim = data(i).EEG.stim;

    % Prep stim channel
    stim = stim./max(stim);
    stim = abs(round(stim));
    stim = round(stim ./ max(stim));

    % Get onsets of eeg
    onsets = [0 diff(stim)];
    onsets(onsets ~= 1) = 0;

    if data(1).plot
        plot(stim)
        hold on
        plot(onsets)
        ylim([-0.2 1.5])
        uiwait()
    end

    % Grab onset indices & intrvls
    idx = find(onsets == 1);
    intrvls = diff(idx);
    intrvls = [10001 , intrvls];

    % Setup threshold
    thresh = data.highT;

    % Get background onsets
    backOn = find(intrvls > 500);
    if isempty(idx)
        % Ship off data
        data(i).backOn = [];
        data(i).foreOn = [];
        continue
    end
    trialIdx = idx(backOn);
    backOn = trialIdx; 

    % Verify # of trials is correct
    if length(trialIdx) ~= 150
        fprintf('Trial number is incorrect: change threshold.\n')
        fprintf('Minimum: %d, Maximum: %d\n',min(intrvls),max(intrvls));
    end

    % Setup foreground on
    foreOn = [];

    % Loop through trial indices
    c = 0;
    for j = 1:length(trialIdx)

        % Define window
        win = floor(trialIdx(j) - (0.25 * data(i).fs)) : ceil((3.5 * data(i).fs) + trialIdx(j));

        try
            % Get temporary trial stim segment
            tmp = stim(win); 
        catch
            continue
        end

        % Get onsets of eeg
        onsets = [0 diff(tmp)];
        onsets(onsets ~= 1) = 0;

        % Grab onset indices & intrvls
        idx = find(onsets == 1);
        idx = trialIdx(j) + idx - floor(0.25 * data(i).fs);

        % Check first and second stim markers are identical in size
        if (length(idx) < 5) 

            % Send off bad trial index
            data(i).badTrials = cat(1,data(i).badTrials,j);
            
            % Keep it moving
            continue

        else

            % Add to foreground markers
            foreOn = [foreOn ; idx(3) ; idx(4) ; idx(5)];

        end
    end

    % Verify # of foreground digits is correct
    if length(foreOn) ~= 450
        fprintf('Number of digit onsets found is incorrect.\n');
    end

    % Ship off data
    data(i).backOn = backOn;
    data(i).foreOn = foreOn;

end

end