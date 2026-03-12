
function data = processSNRTrials(data)

% This function prepares to analyze a set of trials for a given participant
% in directory "dir" with identification "ID" on Date "date". Input "digit"
% indicates whether (in)correct is analyzed at a specific trial level, or
% via each singular foreground digit. All inputs should be included with in
% struct "data".
%
% Outputs
%   response - array of paricipant responses
%   nums     - array of true digits played
%   snr      - array of signal-to-noise ratios
%   idx      - index vector of correct digits/trials
%
% Written Tylor J Harlow 3/28/2024

% Construct string & load participant data
str = sprintf("%sbehavior/ID%s_%s.mat",data(1).dir,data(1).ID,data(1).date);
load(str);

% Get sound information
sounds = ExpData(1).SoundInfo.Param;
snr = struct('SNR', {sounds(1:end).SNR});
snr = squeeze(cell2mat(struct2cell(snr)));
nums = struct('NumSequence', {sounds(1:end).NumSequence});
nums = squeeze(cell2mat(struct2cell(nums)));
type = struct('BackSoundNum',{sounds(1:end).BackSoundNum});
type = squeeze(cell2mat(struct2cell(type)));

% Get participant output information
outputs = [];
for i = data(1).blocks(1):data(1).blocks(end)
    outputs = cat(2,outputs,ExpData(i).DataSummary);
    if isempty(ExpData(i).DataSummary)
        data(1).blocks(i) = [];
    end
end
% response = struct('finalSubmission', {outputs(1:end).finalSubmission});
% response = squeeze(cell2mat(struct2cell(response)));
% n = size(response,2);

% Get indices from blocks
start = (data(1).blocks' - 1) * 150 + 1;
stop = (data(1).blocks') * 150 ;
idx = [];
for i = 1:length(data(1).blocks)
    idx = cat(1,idx,(start(i):stop(i))');
end

% Grab subset of true sounds
data(1).trials = idx;
nums = nums(:,idx);
snr = snr(idx);
type = type(idx);

% Grab responses
response = struct('finalSubmission', {outputs(1:end).finalSubmission});
try
    response = squeeze(cell2mat(struct2cell(response)));
catch
    fprintf('Spatial sounds trials - inequal sized responses. Run processSNRTrials on restricted blocks. \n \n')
    return
end

% Analyzing each individual digit level or binary (in)correct trial
if data(1).digit

    % Vertcat response & nums
    response = response(:);
    nums = nums(:);

    % Repeat snr elements to match size
    snr = repelem(snr,3);

    % Get index of correct trials
    idx = find(response == nums);

else

    % Check response congruence
    score = zeros(size(nums));
    score(response == nums) = 1;

    % Get sum
    score = sum(score);

    % Get correct trial index
    idx = find(score == 3);

end

% Sent output to data structure
data(1).response = response;
data(1).type = type;
data(1).nums = nums;
data(1).snr = snr;
data(1).idx = idx;

end
