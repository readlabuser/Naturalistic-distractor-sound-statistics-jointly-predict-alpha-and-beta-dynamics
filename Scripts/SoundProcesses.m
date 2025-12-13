% Housekeeping
clear 
clc

% Setup base directory
directory = './sounds/CRCNSProject-main/Psychoacoustics/SoundParadigms/SNR_BackSounds_v3/';
foregrounds = genpath(sprintf('%sforesounds/',directory));
backgrounds = genpath(sprintf('%sbacksounds/',directory));
foregrounds = strsplit(foregrounds,':')'; foregrounds = dir(foregrounds{1});
backgrounds = strsplit(backgrounds,':')'; backgrounds = dir(backgrounds{1});

% Load parameters files
load(sprintf('%sfinalsounds/Psycho_SNR_Param.mat',directory))

% Check proper trial alignment
foregrounds = foregrounds(3:602);
backgrounds = backgrounds(3:602);

% Loop through sounds
for sound = 1:length(backgrounds)
    % Updates
    tic
    fprintf('Working on sound %d...\n',sound)

    % Grab sound filtes
    b = fullfile(backgrounds(sound).folder,backgrounds(sound).name);
    f = fullfile(foregrounds(sound).folder,foregrounds(sound).name);

    % Load in sounds
    [b, Fs] = audioread(b);
    [f, ~] = audioread(f);

    % Save background sound type
    type(sound) = Param(sound).BackSoundNum;

    % Process frequency spectrogram
    specBank = gammatoneFilterBank([20 16000],32,'SampleRate',Fs);
    fspec = mTRFenvelope(specBank(f),Fs,500);
    bspec = mTRFenvelope(specBank(b),Fs,500);

    % Process envelope spectrograms
    envBank = gammatoneFilterBank([0 250],20,'SampleRate',500);
    fenv = []; benv = [];
    for f = 1:size(fspec,2)
        fenv = cat(2,fenv,reshape(mTRFenvelope(envBank(fspec(:,f)),500,500)',[],20));
        benv = cat(2,benv,reshape(mTRFenvelope(envBank(bspec(:,f)),500,500)',[],20));
    end

    % Concatenate sounds
    fore = cat(2,fspec,fenv);
    back = cat(2,bspec,benv);

    % Wasserstein distance measures
    S1 = cov(fore);
    S2 = cov(back);
    m1 = mean(fore);
    m2 = mean(back);
    S = S1 + S2 - 2 * sqrtm(sqrtm(S1) * S2 * sqrtm(S1));

    % Measure of distance
    md = @(x,y) sqrt((mean(y) - mean(x)) * (cov(x) \ (mean(y) - mean(x))'));
    cd = @(x,y) sum(mean(x) .* mean(y)) ./ (norm(mean(x)) * norm(mean(y)));
    m(sound) = cd(fore,back); 
    % m(sound) = sqrt(max(norm(m1 - m2)^2 + trace(S),0));

    % % Quantify background sound variability, McDermott
    % wins = round(1000 .* [0.1 0.2 0.3]);
    % for win = 1:length(wins)
    %     for idx = 1:length(fspec) - wins(win)
    %         % Get summary stats from sliding window
    %         u(:,idx) = mean(bspec(idx:idx + wins(win),:));
    %         sig(:,:,idx) = cov(bspec(idx:idx + wins(win),:));
    %         for f = 1:size(fspec,2)
    %             gam(f,:,idx) = mean(abs(envBank(bspec(idx:idx + wins(win),f))));
    %         end
    %     end
    % 
    %     % Get standard deviations along window
    %     smu(:,win) = std(u,[],2);
    %     ssig(:,:,win) = std(sig,[],3);
    %     sgam(:,:,win) = std(gam,[],3);
    % 
    %     % Get average summary values
    %     lmu(sound,win) = mean(smu(:,win));
    %     lsig(sound,win) = mean(ssig(:,:,win),[1 2]);
    %     lgam(sound,win) = mean(sgam(:,:,win),[1 2]);
    % end

    % Updates
    fprintf('Processed in %0.2f seconds\n',toc)
end

% Save file
% save('./preprocessed2/SoundStats.m','-v7.3')

%% Post process

% Load file
M = zscore(m);
load('./preprocessed2/SoundStats.mat')
m = M;

% Setp plots
color = [0.6350 0.0780 0.1840;
         0.0000 0.4470 0.7410];

% Normalize distances
% m = zscore(abs(m));

% Get summary values of variability
lmu = zscore(lmu);
lsig = zscore(lsig);
lgam = zscore(lgam);
v = mean([lmu,lsig,lgam],2);

% Sound label
u = unique(type);
labels = {'Babble','Factory','Fire','Freeway','Water','WN'};
for i = 1:length(u)
    % Compress
    dists(:,i) = m(find(type == u(i)));
    stat(:,i) = v(find(type == u(i)));
end

save('Distances.mat','m','v','type')

% Distance Plot
f0 = figure;
% subplot(3,1,1)
pos = [1 2 3 4 5 6];
al_goodplot(dists, pos,[],color(2,:),'left')
xlim([0 7])
title('Background/Foreground Distances')
ylabel('Cosine Similarity (z-score)')
xticks([1:7])
xticklabels(labels)
ylim([-3 3])
yticks([-3 0 3])
box off
pbaspect([3 1 1])
set(gca,'fontsize',14)

f1 = figure;
% subplot(3,1,1)
pos = [1 2 3 4 5 6];
al_goodplot(-stat, pos,[],color(1,:),'left')
xlim([0 7])
title('Stationarity by Sound Condition')
ylabel('Stationarity (z-score)')
xticks([1:7])
xticklabels(labels)
ylim([-3 3])
yticks([-3 0 3])
box off
pbaspect([3 1 1])
set(gca,'fontsize',14)

f2 = figure;
scatter(-stat,dists,20,'filled','o',...
        'MarkerFaceAlpha',0.5,'MarkerEdgeColor','none')
pbaspect([2 1 1])
title('Stationarity vs CS')
xlabel('Stationarity')
ylabel('Cosine Similarity (z-score)')
xlim([-3.5 1.5])
ylim([-3.5 1.5])
xticks([-3.5:0.5:1.5])
yticks([-3.5:0.5:1.5])
legend(labels)
grid on
box off


%% Updated stationarity plot

% Get density fit
x = -3.5:0.01:3.5;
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
edges   = -3.5:0.15:3.5;             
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
ylim([0 sqrt(0.5)])                

% Labels and Other fun stuff
xlim([-3.5 1.5])
xticks([-3.5:0.5:1.5])
ylabel('Probability density')         
xlabel('Stationarity (z-score)')
pbaspect([1.68 1 1]); box off
legend(labels)
title('Stationarity by Sound Category')

