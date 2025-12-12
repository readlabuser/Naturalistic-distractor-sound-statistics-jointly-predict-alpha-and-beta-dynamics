% Housekeeping
clear
clc

% Basedirectory
directory = './sounds/CRCNSProject-main/Psychoacoustics/SoundParadigms/SNR_BackSounds_v3/';
foregrounds = genpath(sprintf('%sforesounds/',directory));
foregrounds = strsplit(foregrounds,':')'; foregrounds = dir(foregrounds{1});
finalsounds = genpath(sprintf('%sfinalsounds/',directory));
finalsounds = strsplit(finalsounds,':')'; finalsounds = dir(finalsounds{1});

% Check proper trial alignment of sounds
foregrounds = foregrounds(3:602);
finalsounds = finalsounds(4:603);

% Preallocated matrices
Ons = [];
Offs = [];
Ons3 = [];
Offs3 = [];
OnsTTL = [];

% Loop through foreground sounds
for sound = 1:length(foregrounds)
    
    % Load sound
    sfore = fullfile(foregrounds(sound).folder,foregrounds(sound).name);
    [sfore, Fs] = audioread(sfore);

    % Get crosse envelope
    fsDesired = 100;
    foreDs = mTRFenvelope(sfore,Fs,fsDesired);

    % Get onsets and offsets
    deriv = [0 ; diff(foreDs)];
    [onPks,onLoc] = findpeaks(deriv,fsDesired,'SortStr','descend','NPeaks',3);
    [offPks,offLoc] = findpeaks(-deriv,fsDesired,'SortStr','descend','NPeaks',3);

    % Sort 
    onLoc = sort(onLoc,'ascend'); 
    offLoc = sort(offLoc,'ascend');

    % Save
    Ons = cat(1,Ons,onLoc(1:end));
    Offs = cat(1,Offs,offLoc(1:end));

    % Separate by digits
    Ons3 = cat(3,Ons3,onLoc);
    Offs3 = cat(3,Offs3,offLoc);

    % Get envelope %
    % Load sound
    sfinal = fullfile(finalsounds(sound).folder,finalsounds(sound).name);
    [sfinal, Fs] = audioread(sfinal);
    
    % Get crosse envelope
    finalDs = mTRFenvelope(sfinal,Fs,fsDesired);
    FDS(sound,:) = finalDs(:,2);

    % Get TTL time stamps
    dttl = [0 , diff(round(finalDs(:,2)))'];
    [~,OnTTL] = findpeaks(dttl,fsDesired,'SortStr','descend','NPeaks',4);
    OnsTTL = cat(3,OnsTTL,OnTTL(2:end)');

    % % Get fourier spectrum
    % N = 2000;
    % hz = linspace(0,fsDesired,N);
    % Y(sound,:) = abs(fft(finalDs(:,1),N)).^2;
end


%% Figures

% Define colormap
color = [0      0.4470 0.7410;
         0.6350 0.0780 0.1840];
color = crameri('roma',2);

% % Basic figure parameters
% set(0,'defaultLineLineWidth',2);
% set(0,'defaultAxesFontSize',14);
% set(0,'defaultAxesXGrid','off')
% set(0,'defaultAxesYGrid','off')

% Fit overall kernel density plots
pnts = 1000;
t = linspace(0,3.5,pnts);
onkd = fitdist(Ons,'kernel');
offkd = fitdist(Offs,'kernel');

% Fit separatted by digit
on1kd = fitdist(Ons3(1,:)','kernel');
on2kd = fitdist(Ons3(2,:)','kernel');
on3kd = fitdist(Ons3(3,:)','kernel');

% All digits
f0 = figure;
subplot(1,2,1)
histogram(Ons,70,'normalization','pdf','facecolor',color(1,:),'facealpha',.5,'edgecolor','none');
hold on;
plot(t,pdf(onkd,t),'color',color(1,:),'linewidth',2)
histogram(Offs,70,'normalization','pdf','facecolor',color(2,:),'facealpha',.5,'edgecolor','none');
plot(t,pdf(offkd,t),'color',color(2,:),'linewidth',2)
title('Speech on/offset')
xlim([0 3.5])
ylim([0 1.25])
yticks([0 1.25])
yticklabels({'',''})
xlabel('Time (s)')
ylabel('Probability Density')
box off
pbaspect([2 1 1])
legend({'','Onset','','Offsets'})

% Separated by digit
color = crameri('roma',3);
subplot(1,2,2)
histogram(Ons3(1,:),70,'normalization','pdf','facecolor',color(1,:),'facealpha',.5,'edgecolor','none');
hold on;
plot(t,pdf(on1kd,t),'color',color(1,:),'linewidth',2)
histogram(Ons3(2,:),70,'normalization','pdf','facecolor',color(2,:),'facealpha',.5,'edgecolor','none');
plot(t,pdf(on2kd,t),'color',color(2,:),'linewidth',2)
histogram(Ons3(3,:),70,'normalization','pdf','facecolor',color(3,:),'facealpha',.5,'edgecolor','none');
plot(t,pdf(on3kd,t),'color',color(3,:),'linewidth',2)
title('Speech onset by digit')
xlim([0 3.5])
ylim([0 4])
yticks([0 4])
yticklabels({'',''})
xlabel('Time (s)')
ylabel('Probability Density')
box off
pbaspect([2 1 1])
legend({'','Digit #1','','Digit #2','','Digit #3'})

% Comparing TTL vs envelope
f1 = figure;

histogram(Ons3(1,:) - OnsTTL(1,:),70,'normalization','probability',...
          'facealpha',.7,'edgecolor','none',...
          'facecolor',color(2,:));
xlim([0 0.25])
ylim([0 1.0])
title('Envelope - TTL Diff')
xlabel('Time (s)')
ylabel('Probability')
text(0.1, 0.7,sprintf('Mean d: %0.3f',mean(Ons3(1,:) - OnsTTL(1,:))))
text(0.1, 0.5,sprintf('Median d: %0.3f',median(Ons3(1,:) - OnsTTL(1,:))))
box off
pbaspect([2 1 1])

% Save
print(f0,fullfile('./New Figures','ForegroundOnsetsFlip.png'),'-dpng','-painters')
print(f0,fullfile('./New Figures','ForegroundOnsetsFlip.svg'),'-dsvg','-painters')
