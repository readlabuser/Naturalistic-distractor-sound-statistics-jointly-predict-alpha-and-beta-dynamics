%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026

% Housekeeping
clear
clc

% Set directory bases
base = './data2/';          % Change "data" to "data2" to process longer ISI recordings
base2 = './preprocessed2/'; % Same here

% Grab files of interest
basedir = append(base2,'final/');
files = dir(basedir);
files = files(4:end); % CHANGE LATER TO ADD OTHER FILES

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
% dates = names(:,11:16);
IDs = names(:,1:7);

% Get excluded indices
ex = [];

% Get reduced 
inc = setdiff(1:size(IDs,1),ex);
IDs = IDs(inc,:);
% dates = dates(inc,:);

%% Grab ERPS

% Preallocate for LOOCV summary + bias maps
nSub = length(IDs);
rLOOb = nan(nSub,1);
rLOOf = nan(nSub,1);
bBias = [];
fBias = [];

% Loop through subjects
for sub = 1:length(IDs)

    % Set dataset to clean
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'postGEIG/%s.mat'),data(1).ID);
    load(str);

    % Loop ID
    fprintf('Running %s...\n',IDs(sub,:))

    % Grab temporal response functions
    t = fore.t;
    bTRF(sub,:,:) = back.w(1,:,:) ;
    fTRF(sub,:,:) = fore.w(1,:,:) ;

        % Keep chanlocs once
    if sub == 1
        chanlocs0 = chanlocs;
        nCh = size(back.w,3);
        bBias = nan(nSub,nCh);
        fBias = nan(nSub,nCh);
    end

    % Grab temporal response functions
    t = fore.t;
    bTRF(sub,:,:) = back.w(1,:,:) ;
    fTRF(sub,:,:) = fore.w(1,:,:) ;

    % Get LOOCV correlations at selected lambda (if saved in file)
    if exist('statsb','var') && exist('lambdas','var') && exist('lambdab','var') ...
            && isfield(statsb,'r')
        lb = lambdab(sub);
        if numel(lb) > 1
            lb = lb(find(lb>0,1,'first'));
        end
        [~,iLb] = min(abs(lambdas - lb));
        rb = squeeze(statsb.r(:,iLb,:));
        rLOOb(sub) = mean(rb(:),'omitnan');
    end

    if exist('statsf','var') && exist('lambdas','var') && exist('lambdaf','var') ...
            && isfield(statsf,'r')
        lf = lambdaf(sub);
        if numel(lf) > 1
            lf = lf(find(lf>0,1,'first'));
        end
        [~,iLf] = min(abs(lambdas - lf));
        rf = squeeze(statsf.r(:,iLf,:));
        rLOOf(sub) = mean(rf(:),'omitnan');
    end

    % Grab bias terms for topographic maps
    if isfield(back,'b')
        bBias(sub,:) = reshape(back.b,1,[]);
    elseif isfield(back,'bias')
        bBias(sub,:) = reshape(back.bias,1,[]);
    end

    if isfield(fore,'b')
        fBias(sub,:) = reshape(fore.b,1,[]);
    elseif isfield(fore,'bias')
        fBias(sub,:) = reshape(fore.bias,1,[]);
    end


end

%% Post process

% Select electrode of interest
elec = 8;
idx = [1:size(IDs,1)];

gfp = 0;
if gfp

    % Get mean temporal response functions
    elec = 1:64;
    muBTRF = squeeze(mean(abs(bTRF(idx,:,elec)),[3 1]));
    muFTRF = squeeze(mean(abs(fTRF(idx,:,elec)),[3 1]));

    % Get standard errors
    seBTRF = squeeze(std(abs(bTRF(idx,:,elec)),0,[3 1])) ./ sqrt(sub);
    seFTRF = squeeze(std(abs(fTRF(idx,:,elec)),0,[3 1])) ./ sqrt(sub);

    % Append standard errors
    seBTRF = [muBTRF + seBTRF , fliplr(muBTRF - seBTRF)];
    seFTRF = [muFTRF + seFTRF , fliplr(muFTRF - seFTRF)];


else

    % Get mean temporal response functions
    muBTRF = squeeze(mean(bTRF(idx,:,elec),[3 1]));
    muFTRF = squeeze(mean(fTRF(idx,:,elec),[3 1]));

    % Get standard errors
    seBTRF = squeeze(std(bTRF(idx,:,elec),0,[3 1])) ./ sqrt(sub);
    seFTRF = squeeze(std(fTRF(idx,:,elec),0,[3 1])) ./ sqrt(sub);

    % Append standard errors
    seBTRF = [muBTRF + seBTRF , fliplr(muBTRF - seBTRF)];
    seFTRF = [muFTRF + seFTRF , fliplr(muFTRF - seFTRF)];
end

%% Figures
% Basic colors
color = [0.0000 0.4470 0.7410;  % Blue
         0.6350 0.0780 0.1840]; % Red

f0 = figure;
data(1).fs = 1;
% Background TRF
plot(t,(muBTRF) ./ data(1).fs,'color',color(1,:),'LineWidth',2)
hold on
plot([0 0],[-0.3 0.3],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)
plot([min(t) max(t)],[0 0],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)
fill([t fliplr(t)],(seBTRF) ./ data(1).fs,color(1,:),'FaceAlpha',0.3,'EdgeColor','none')
box off
grid off
pbaspect([2 1 1])
xlim([-200 500])
% ylim([-0.1 0.1])
xlabel('Time (ms)')

ylabel('Magnitude (a.u.)')
title('Background TRFs C3 (1 - 15 Hz)')
% set(gca,'fontsize',14)

% Foreground TRF
f1 = figure;
plot(t,(muFTRF)./ data(1).fs ,'color',color(2,:),'LineWidth',2)
hold on
plot([0 0],[-0.3 0.3],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)
plot([min(t) max(t)],[0 0],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)
fill([t fliplr(t)],(seFTRF) ./ data(1).fs,color(2,:),'FaceAlpha',0.3,'EdgeColor','none')
box off
grid off
xlim([-200 500])
% ylim([-0.05 0.05])
pbaspect([2 1 1])
xlabel('Time (ms)')
ylabel('Magnitude (a.u.)')
title('Foreground TRFs C3 (1 - 15 Hz)')
% set(gca,'fontsize',14)


%% LOOCV histograms (separate background and foreground)

% Keep valid values
rb = rLOOb(isfinite(rLOOb));
rf = rLOOf(isfinite(rLOOf));

% Shared x range for comparability
allr = [rb; rf];
pad  = 0.08 * range(allr);
if pad == 0, pad = 0.01; end
x    = linspace(min(allr)-pad, max(allr)+pad, 500);
dx   = mean(diff(x));
edges   = linspace(min(allr)-pad, max(allr)+pad, 20);
centers = edges(1:end-1) + diff(edges)/2;

%% Background LOOCV distribution

% Kernel density fit
pdB = fitdist(rb,'kernel');
fitB = pdf(pdB,x);
YB = fitB ./ sum(fitB,2);

% Histogram on pdf scale -> then sqrt visual scale
HB_pdf = histcounts(rb, edges, 'Normalization','pdf');
HB_Y   = HB_pdf * dx;

f6 = figure;
plot(x, sqrt(YB), 'LineWidth', 2, 'Color', color(1,:));
hold on
bar(centers, sqrt(HB_Y), 1.0, ...
    'FaceColor', color(1,:), ...
    'FaceAlpha', 0.20, ...
    'EdgeColor', 'none', ...
    'HandleVisibility','off');

% Axes re-scaling in original density units
ymaxB = max([YB(:); HB_Y(:)]);
nice = [0 0.001 0.002 0.005 0.01 0.02 0.05 0.1 0.2 0.5 1];
tickLin = nice(nice <= ymaxB*1.5);
if numel(tickLin) < 3
    tickLin = linspace(0, ymaxB, 5);
end
set(gca,'YTick',sqrt(tickLin), ...
        'YTickLabel',compose('%.3g',tickLin));

% Add mean line
plot([mean(rb) mean(rb)], [0 sqrt(ymaxB*1.5)], '--', ...
     'Color', [0.5 0.5 0.5], 'LineWidth', 1.5)

% Labels
box off
xlim([min(x) max(x)])
ylim([0 sqrt(0.01)])
xlabel('LOOCV correlation (r)')
ylabel('Probability density')
title('Background LOOCV Correlation')
axis square

%% Foreground LOOCV distribution

% Kernel density fit
pdF = fitdist(rf,'kernel');
fitF = pdf(pdF,x);
YF = fitF ./ sum(fitF,2);

% Histogram on pdf scale -> then sqrt visual scale
HF_pdf = histcounts(rf, edges, 'Normalization','pdf');
HF_Y   = HF_pdf * dx;

f7 = figure;
plot(x, sqrt(YF), 'LineWidth', 2, 'Color', color(2,:));
hold on
bar(centers, sqrt(HF_Y), 1.0, ...
    'FaceColor', color(2,:), ...
    'FaceAlpha', 0.20, ...
    'EdgeColor', 'none', ...
    'HandleVisibility','off');

% Axes re-scaling in original density units
ymaxF = max([YF(:); HF_Y(:)]);
tickLin = nice(nice <= ymaxF*1.5);
if numel(tickLin) < 3
    tickLin = linspace(0, ymaxF, 5);
end
set(gca,'YTick',sqrt(tickLin), ...
        'YTickLabel',compose('%.3g',tickLin));

% Add mean line
plot([mean(rf) mean(rf)], [0 sqrt(ymaxF*1.5)], '--', ...
     'Color', [0.5 0.5 0.5], 'LineWidth', 1.5)

% Labels
box off
xlim([min(x) max(x)])
ylim([0 sqrt(0.01)])
xlabel('LOOCV correlation (r)')
ylabel('Probability density')
title('Foreground LOOCV Correlation')
axis square

%% Bias maps

% Mean bias across subjects
muBBias = mean(bBias,1,'omitnan');
muFBias = mean(fBias,1,'omitnan');

f5 = figure;
subplot(1,2,1)
topoplot(muBBias,chanlocs0)
title('Background Bias Map')
colormap jet
colorbar
caxis([-20 20])

subplot(1,2,2)
topoplot(muFBias,chanlocs0)
title('Foreground Bias Map')
colormap jet
colorbar
caxis([-3 3])


%% Topographic maps

f2 = figure
subplot(1,3,1)
tIdx1 = find(t == 80);
topoplot(squeeze(mean(bTRF(:,tIdx1,:))) ./ data(1).fs,chanlocs)
title('t = 80ms')
colormap jet
colorbar
caxis([-20 20])
subplot(1,3,2)
tIdx2 = find(t == 160);
topoplot(squeeze(mean(bTRF(:,tIdx2,:))) ./ data(1).fs,chanlocs)
title('t = 160ms')
colormap jet
colorbar
caxis([-20 20])
subplot(1,3,3)
tIdx3 = find(t == 240);
topoplot(squeeze(mean(bTRF(:,tIdx3,:))) ./ data(1).fs,chanlocs)
title('t = 240ms')
colormap jet
colorbar
caxis([-20 20])


f3 = figure
subplot(1,3,1)
tIdx1 = find(t == 80);
topoplot(squeeze(mean(fTRF(:,tIdx1,:))) ./ data(1).fs,chanlocs)
title('t = 80ms')
colormap jet
colorbar
caxis([-6 6])
subplot(1,3,2)
tIdx2 = find(t == 160);
topoplot(squeeze(mean(fTRF(:,tIdx2,:))) ./ data(1).fs,chanlocs)
title('t = 160ms')
colormap jet
colorbar
caxis([-6 6])
subplot(1,3,3)
tIdx3 = find(t == 240);
topoplot(squeeze(mean(fTRF(:,tIdx3,:))) ./ data(1).fs,chanlocs)
title('t = 240ms')
colormap jet
colorbar
caxis([-6 6])


% N1 and P2 t-tests
tIdx1 = find(t == 70);
[~,pn1,~,n1] = ttest((squeeze((fTRF(:,tIdx1,elec))) ./ data(1).fs),(squeeze((bTRF(:,tIdx1,elec))) ./ data(1).fs));
[~,pp2,~,p2] = ttest(squeeze((fTRF(:,tIdx2,elec))) ./ data(1).fs,squeeze((bTRF(:,tIdx2,elec))) ./ data(1).fs);

