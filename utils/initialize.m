function data = initialize()

% Starter reference
data.ref = 'Avg';

% Downsample factor
data.factor = 20;

% Detrend the data
data.detrend = 1;

% Filter parameters
data.filter = 1;
data.fpass1 = [1 30];
data.filtType = "kaiser";
data.wavelet = 0;

% Epoching
data.epoch = "both";

% Blocks to run
data.blocks = 1:4;

% Threshold for background sound stim
data.lowT = 1000;
data.highT = 1000;

end