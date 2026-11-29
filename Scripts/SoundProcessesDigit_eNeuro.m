%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026

% Housekeeping
clear
clc

% Setup base directory
directory = './sounds/CRCNSProject-main/Psychoacoustics/SoundParadigms/SNR_BackSounds_v3/';
finalsounds = genpath(sprintf('%sfinalsounds/',directory));
foregrounds = genpath(sprintf('%sforesounds/',directory));
backgrounds = genpath(sprintf('%sbacksounds/',directory));
finalsounds = strsplit(finalsounds,':')'; finalsounds = dir(finalsounds{1});
foregrounds = strsplit(foregrounds,':')'; foregrounds = dir(foregrounds{1});
backgrounds = strsplit(backgrounds,':')'; backgrounds = dir(backgrounds{1});

% Load parameters files
load(sprintf('%sfinalsounds/Psycho_SNR_Param.mat',directory))

% Check proper trial alignment
finalsounds = finalsounds(4:603);
foregrounds = foregrounds(3:602);
backgrounds = backgrounds(3:602);

% Loop through sounds
for sound = 1:length(backgrounds)
    % Updates
    tic
    fprintf('Working on sound %d...\n',sound)

    % Grab sound filtes
    fin = fullfile(finalsounds(sound).folder,finalsounds(sound).name);
    b = fullfile(backgrounds(sound).folder,backgrounds(sound).name);
    f = fullfile(foregrounds(sound).folder,foregrounds(sound).name);

    % Load in sounds
    [fin, Fs] = audioread(fin);
    [b, ~] = audioread(b);
    [f, ~] = audioread(f);
    % Save background sound type
    type(sound) = Param(sound).BackSoundNum;

    % Process frequency spectrogram
    specBank = gammatoneFilterBank([20 16000],32,'SampleRate',Fs);
    fspec = mTRFenvelope(specBank(f),Fs,500);
    bspec = mTRFenvelope(specBank(b),Fs,500);

    % Process envelope spectrograms
    envBank = gammatoneFilterBank([0 250],20,'SampleRate',500);
    fenv = []; benv = []; benvFull = cell(1,size(fspec,2));
    for f = 1:size(fspec,2)
        reset(envBank); fenv = cat(2,fenv,reshape(mTRFenvelope(envBank(fspec(:,f)),500,500)',[],20));
        reset(envBank); benv = cat(2,benv,reshape(mTRFenvelope(envBank(bspec(:,f)),500,500)',[],20));
        reset(envBank); benvFull{f} = abs(envBank(bspec(:,f)));
    end

    % Unpack triggers
    trig = round(resample(fin(:,2),500,Fs));
    trig = diff([0; trig > 0]);
    trig = double(trig == 1);
    trig(1:round(0.5 * 500)) = 0;

    % Define relevant time windows
    win = round([-0.3 0.3] * 500);
    idx = find(trig == 1);
    onoff = idx + win;
    assert(size(onoff,1) == 3)

    % Loop through digits
    for digit = 1:size(idx,1)

        % Get segment
        seg = onoff(digit,1):onoff(digit,2);

        % Concatenate sounds
        fore = (cat(2,fspec(seg,:),fenv(seg,:)));
        back = (cat(2,bspec(seg,:),benv(seg,:)));

        % Wasserstein distance measures
        S1 = cov(fore);
        S2 = cov(back);
        m1 = mean(fore);
        m2 = mean(back);
        S = S1 + S2 - 2 * sqrtm(sqrtm(S1) * S2 * sqrtm(S1));

        % Measure of distance
        md = @(x,y) sqrt((mean(y) - mean(x)) * (cov(x) \ (mean(y) - mean(x))'));
        cd = @(x,y) sum(mean(x) .* mean(y)) ./ (norm(mean(x)) * norm(mean(y)));
        m(sound,digit) = cd(fore,back);
        w(sound,digit) = sqrt(max(norm(m1 - m2)^2 + trace(S),0));

        % Quantify background sound variability, McDermott
        wins = round(500 .* [0.1 0.2 0.3]);
        factor = round(wins / 2);
        for win = 1:length(wins)

            nW = round((length(seg) - wins(win)) / factor(win));
            indices = seg(1):factor(win):seg(end) - wins(win);
            u = []; sig = []; gam = [];
            for idx = 1:nW
                % Get summary stats from sliding window
                u(:,idx) = mean(bspec(indices(idx):indices(idx) + wins(win),:));
                sig(:,:,idx) = cov(bspec(indices(idx):indices(idx) + wins(win),:));
                for f = 1:size(fspec,2)
                    gam(f,:,idx) = mean(benvFull{f}(indices(idx):indices(idx) + wins(win),:));
                end
            end

            % Get standard deviations along window
            smu(:,win) = std(u,[],2);
            ssig(:,:,win) = std(sig,[],3);
            sgam(:,:,win) = std(gam,[],3);

            % Get average summary values
            lmu(sound,digit,win) = mean(smu(:,win));
            lsig(sound,digit,win) = mean(ssig(:,:,win),[1 2]);
            lgam(sound,digit,win) = mean(sgam(:,:,win),[1 2]);

        end
    end

    % Updates
    fprintf('Processed in %0.2f seconds\n',toc)
end

% Save file
save('./preprocessed2/SoundStatsDigit.mat','-v7.3')

%% Post process
% Load file
M = zscore(m,[],[1 2]);
m = M;

% Setp plots
color = [0.6350 0.0780 0.1840;
         0.0000 0.4470 0.7410];

% Get summary values of variability
lmu = zscore(lmu,[],[1 2]);
lsig = zscore(lsig,[],[1 2]);
lgam = zscore(lgam,[],[1 2]);
v = mean(cat(3,lmu,lsig,lgam),3);

% Sound label
u = unique(type);
labels = {'Babble','Factory','Fire','Freeway','Water','WN'};
for i = 1:length(u)
    % Compress
    mi = m(type == u(i), :); vi = v(type == u(i), :);
    dists(:,i) = mi(:);
    stat(:,i) = vi(:);
end

save('./preprocessed2/DistancesDigit_eNeuro.mat','m','v','type')

%% Figures
f0 = figure;
scatter(-stat,dists,20,'filled','o',...
        'MarkerFaceAlpha',0.5,'MarkerEdgeColor','none')
pbaspect([2 1 1])
title('Stationarity vs CS')
xlabel('Stationarity')
ylabel('Cosine Similarity (z-score)')
xlim([-4.5 1.5])
ylim([-4.5 1.5])
xticks([-4.5:0.5:1.5])
yticks([-4.5:0.5:1.5])
legend(labels)
grid on
box off

% Updated stationarity plot
% Get density fit
x = -4.5:0.01:4.5;
fit = zeros(size(dists,2), numel(x));
for sound = 1:size(dists,2)
    pd          = fitdist(stat(:,sound),'kernel');
    fit(sound,:)= pdf(pd,x);
end
Y = fit ./ sum(fit,2);

% Plot using a sqrt visual scale without changing reported units
plot(-x, sqrt(Y), 'LineWidth', 2);
hold on

% Setup histogram and grab colors
dx      = mean(diff(x));
edges   = -4.5:0.15:4.5;
centers = edges(1:end-1) + diff(edges)/2;
ax = gca; co = ax.ColorOrder;

% Plot histogram re-scaled to density plot
for s = 1:size(dists,2)
    H_pdf = histcounts(-stat(:,s), edges, 'Normalization','pdf');
    H_Y   = H_pdf * dx;
    bar(centers, sqrt(H_Y), 1.0, ...
        'FaceColor', co(mod(s-1,size(co,1))+1,:), ...
        'FaceAlpha', 0.20, ...
        'EdgeColor', 'none', ...
        'HandleVisibility','off');
end

% Lines in front
uistack(findobj(ax,'Type','line'),'top');

% Rescale axes
ymax   = max(Y(:));
nice = [0 0.005 0.01 0.02 0.05 0.1 0.2 0.5 1];
tickLin = nice;
if numel(tickLin) < 3
    tickLin = linspace(0, ymax, 5);
end
tickPos = sqrt(nice);
set(gca, 'YTick', tickPos, ...
         'YTickLabel', compose('%.3g', tickLin));
ylim([0 sqrt(0.1)])

% Labels and Other fun stuff
xlim([-4.5 1.5])
xticks([-4.5:0.5:1.5])
ylabel('Probability density')
xlabel('Stationarity (z-score)')
pbaspect([1.68 1 1]); box off
legend(labels)
title('Stationarity by Sound Category')
