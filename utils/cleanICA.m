function data = cleanICA(data)

% Loop through selected blocks
for i = 1:length(data)

    % Grab
    EEG = data(i).EEG;
    if i > 1 & length(EEG) > 1
        EEG(1).chanlocs = data(1).EEG.chanlocs;
        EEG(2).chanlocs = data(1).EEG.chanlocs;
    elseif length(EEG) < 2
        continue
    end

    % Run ICA Label for systematic rejection
    EEG(2) = pop_iclabel(EEG(2));
    EEG(1).reject = EEG(2).reject;
    EEG(1).etc = EEG(2).etc;

    % Algorithmically inspect ICs
    EEG(1) = pop_icflag(EEG(1),[NaN NaN;0.95 1;0.95 1;0.95 1;0.95 1;0.95 1;0.95 1]);

    % Project remaining components onto unfiltered data
    pop_viewprops(EEG(1),0)
    uiwait()
    EEG(1) = pop_subcomp(EEG(1));
    uiwait()

    % Send off data
    data(i).EEG = EEG(1);

end

end