function data = runICA(data)

% Loop through selected blocks
for i = 1:length(data)

    % Grab EEG
    EEG = data(i).EEG;

    % Grab EEG file for according block
    EEG(2) = pop_runica(EEG(2),'icatype','runica','extended',1);

    % Transfer IC information to first EEG structure;
    EEG(1).ref = 'average';
    EEG(2).ref = 'average';
    EEG(1).icawinv = EEG(2).icawinv;
    EEG(1).icasphere = EEG(2).icasphere;
    EEG(1).icaweights = EEG(2).icaweights;

    % Double check
    EEG(1) = eeg_checkset(EEG(1));

    % Send off data
    data(i).EEG = EEG;

end

end