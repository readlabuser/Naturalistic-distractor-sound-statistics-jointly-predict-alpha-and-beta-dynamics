function data = filterEEG(data)

% Loop through selected blocks
for i = 1:length(data)

    % % Get basic components
    eeg = data(i).EEG(1).data;
    fpass1 = data(i).fpass1;

    if data(i).fs ~= 250
        % Grab EEG data
        EEG = data(i).EEG;
        chanlocs = EEG.chanlocs;

        % Resample EEG data
        EEG.data = cat(1,EEG.data,EEG.stim);
        EEG.nbchan = EEG.nbchan + 1;
        EEG = pop_resample(EEG,250);
        EEG.stim = EEG.data(end,:);
        EEG.data = EEG.data(1:end - 1,:);
        EEG.nbchan = EEG.nbchan - 1;
        EEG.chanlocs = chanlocs;
        data(i).EEG = EEG;

    end

    % Implement filter
    if isfield(data,'filter')
        fprintf('Filtering EEG data...\n')
        switch data(1).filtType
            case "kaiser"
                % eeg = FiltFiltM(Hbp.Numerator,1,eeg')';
                % band = {}; 
                EEG = data(i).EEG;
                EEG = pop_firws(EEG, 'fcutoff', fpass1(2), 'ftype', 'lowpass', 'wtype', 'hann', 'forder', 100);
                EEG = pop_firws(EEG, 'fcutoff', fpass1(1), 'ftype', 'highpass','wtype', 'hann', 'forder', 500);
                data(i).EEG(2) = EEG;
                
            case "bandpass"
                EEG = data(i).EEG;
                for j = 1:size(data(i).fpass1,1)
                    fpass1 = data(i).fpass1(j,:);
                    band{j} = bandpass(EEG.data',fpass1,data(1).fs)';
                end
                data(i).EEG.band = band;

            case "wavelet"
                EEG = data(i).EEG;
                frange = data(1).frange;
                ncycles = data(1).ncycles;
                nsteps = data(1).nsteps;
                [wavetran, freqs] = wavecwt(EEG.data', data(1).fs, frange, ncycles, nsteps,'lin');
                data(i).EEG.wavetran = wavetran;
        end
        fprintf('Done.\n\n')
    end

    % Create less filtered object for removing ICA components
    if length(data(i).EEG) > 1
        EEG = data(i).EEG(1);
        EEG = pop_firws(EEG, 'fcutoff', 50, 'ftype', 'lowpass', 'wtype', 'hann', 'forder', 100);
        EEG = pop_firws(EEG, 'fcutoff', 0.5, 'ftype', 'highpass','wtype', 'hann', 'forder',800);
        data(i).EEG(1) = EEG;
    end

end

end