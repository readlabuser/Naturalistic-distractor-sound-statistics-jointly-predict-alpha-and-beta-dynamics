function data = epoch(data)

% Define bandpass filteres data
if isfield(data(1).EEG,'band')
    backbp  = cell(1,length(data(1).EEG.band));
    forebp  = cell(1,length(data(1).EEG.band));
end
erpBack = [];
erpFore = [];
forewt  = [];
backwt  = [];

% Loop through selected blocks
for j = 1:length(data)

    % Initialize
    fs = data(1).fs;
    if ~isfield(data(1),'erpFore')
        erpBack = [];
        erpFore = [];
    elseif ~isfield(data(1),'erpForeWT')
        forewt  = [];
        backwt  = [];
    elseif isfield(data(1),'erpForeWT')
        forewt  = data(1).erpForeWT;
        backwt  = data(1).erpBackWT;
    end

    % Grab eeg data
    eeg = data(j).EEG.data;
    if isfield(data(j).EEG,'bandpass')
        band = data(j).EEG.bandpass;
    elseif isfield(data(j).EEG,'wavetran') 
        wave = data(j).EEG.wavetran;
    end

    % Grab EEG windows
    bWin = data(1).bWin;
    fWin = data(1).fWin;
    back = data(j).backOn;
    fore = data(j).foreOn;
    winBack = [ floor(bWin(1) * fs) : floor(bWin(2) * fs - 1/fs)];
    winFore = [ floor(fWin(1) * fs) : floor(fWin(2) * fs - 1/fs)];

    % Epoch if desired
    fprintf('Epoching EEG data...\n')
    switch data(1).epoch

        case "background"
            % loop through background indices
            for i = 1:length(back)
                % Epoch
                if any((back(i) + winBack) > size(eeg,2))
                    data(j).backOn(i) = [];
                    continue
                else
                    erpBack = cat(3,erpBack,eeg(:,back(i) + winBack));
                end
                
                % if filtered
                if isfield(data(j).EEG,'wavetran')
                    % Epoch
                    backwt = cat(4,wavewt,wave(:,:,back(i) + winBack));
                end

                % if filtered
                if isfield(data(j).EEG,'band')
                    % Epoch
                    band = data(j).EEG.band;
                    for k = 1:length(band)
                        backbp{k} = cat(3,backbp{k},band{k}(:,back(i) + winBack));
                    end
                end
            end

        case "foreground"
            % loop through foreground indices
            for i = 1:length(fore)
                % Epoch
                erpFore = cat(3,erpFore,eeg(:,fore(i) + winFore));

                % if filtered
                if isfield(data(j).EEG,'wavetran')
                    % Epoch
                    forewt = cat(4,forewt,wave(:,:,fore(i) + winFore));
                end

                % if filtered
                if isfield(data(j).EEG,'band')
                    % Epoch
                    band = data(j).EEG.band;
                    for k = 1:length(band)
                        forebp{k} = cat(3,forebp{k},band{k}(:,fore(i) + winFore));
                    end
                end
            end

        case "both"
            % loop through background indices
            for i = 1:length(back)
           
                % Epoch
                if any((back(i) + winBack) > size(eeg,2))
                    data(j).backOn(i) = [];
                    continue
                else
                    erpBack = cat(3,erpBack,eeg(:,back(i) + winBack));
                end

                % if filtered
                if isfield(data(j).EEG,'wavetran')
                    % Epoch
                    backwt = cat(4,backwt,wave(:,:,back(i) + winBack));
                end

                % if filtered
                if isfield(data(j).EEG,'band')
                    band = data(j).EEG.band;
                    for k = 1:length(band)
                        backbp{k} = cat(3,backbp{k},band{k}(:,back(i) + winBack));
                    end
                end
            end

            % loop through foreground indices
            for i = 1:length(fore)
                if fore(i) ~= 0
                    % Epoch
                    erpFore = cat(3,erpFore,eeg(:,fore(i) + winFore));

                    % if filtered
                    if isfield(data(j).EEG,'wavetran')
                        % Epoch
                        forewt = cat(4,forewt,wave(:,:,fore(i) + winFore));
                        
                    end

                    % if filtered
                    if isfield(data(j).EEG,'band')

                        band = data(j).EEG.band;
                        for k = 1:length(band)
                            forebp{k} = cat(3,forebp{k},band{k}(:,fore(i) + winFore));
                        end
                    end
                else
                    % Epoch
                    erpFore = cat(3,erpFore,nan(63,length(winFore)));

                    % if filtered
                    if isfield(data(j).EEG,'wavetran')
                        % Epoch
                        forewt = cat(4,forewt,nan(63,length(winFore)));
                    end

                    % if filtered
                    if isfield(data(j).EEG,'bandpass')
                        % Epoch
                        forebp = cat(3,forebp,nan(63,length(winFore)));
                    end
                end
            end

    end

    % Send
    data(1).erpBack = erpBack;
    data(1).erpFore = erpFore;
    if isfield(data(1).EEG,'band')
        data(1).erpForeBP = forebp;
        data(1).erpBackBP = backbp;
    end
    if isfield(data(1).EEG,'wavetran')
        data(1).erpForeWT = forewt;
        data(1).erpBackWT = backwt;
    end
    data(1).tFore = winFore/fs;
    data(1).tBack = winBack/fs;

    fprintf('Done.\n\n\n')

end

end

