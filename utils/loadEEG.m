function data = loadEEG(data)

% Check blocks to analyze
if length(data(1).blocks) > 1
    data(data.blocks) = data;
end

% Loop through selected blocks
for i = 1:length(data)
   

    % Load data for selected block
    hdr = sprintf('%s_block_%s.vhdr',data(i).ID,num2str(data(i).blocks(i))); 

    % Data directory & load
    try
        dir = sprintf('%seeg/',data(i).dir);
        [EEG, ~] = pop_loadbv(dir, hdr);
    catch
        dir = data(i).dir;
        [EEG, ~] = pop_loadbv(dir, hdr);
    end

    % % Grab correct channel locations file
    % if i == 1
    %     EEG = setup_channels(EEG);
    % else
    %     EEG.chanlocs = data(1).EEG.chanlocs;
    % end

    % % Downsample eeg
    % eeg = EEG.data'; 
    % df = data(i).factor; 
    % EEG.data = downsample(eeg,df)';
    % EEG.srate = EEG.srate ./ df; 

    % Send EEG out
    data(i).EEG = EEG;

    % set sampling rate
    data(i).fs = EEG.srate;

end

end

