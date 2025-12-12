%% Housekeeping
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
% badSubs = char('sub_217','sub_231','sub_242',...
%                'sub_244','sub_262','sub_279');
% for id = 1:length(IDs)
%     for exid = 1:size(badSubs,1)
%         if strcmp(IDs(id,:),badSubs(exid,:))
%             ex = [ex,id];
%         end
%     end
% end

% Get reduced 
inc = setdiff(1:size(IDs,1),ex);
IDs = IDs(inc,:);
% dates = dates(inc,:);

%% Grab ERPS
for sub = 1:length(IDs)

    % Set dataset to clean
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'postGEIG/%s.mat'),data(1).ID);
    load(str);

    % Loop ID
    fprintf('Running %s...\n',IDs(sub,:))

    % Filterbank
    Fs = 44100;
    frange = [250 8000];
    nfreqs = 16;
    % fbank = gammatoneFilterBank(frange,nfreqs,'SampleRate',Fs);
    % freqs = getCenterFrequencies(fbank);

    % Grab temporal response functions
    bTRF(sub,:,:) = back.w(1,:,:) ;
    fTRF(sub,:,:) = fore.w(1,:,:) ;
    dTRF(sub,:,:) = diff.w(1,:,:);
    % bMTRF(k,:,:,:) = back.w(2:end,:,:);
    % fMTRF(k,:,:,:) = fore.w(2:end,:,:);

    % Setup Generalized eigendecompositions approach
    dCov = squeeze(mean(dC));
    eCov = squeeze(mean(eC));
    bCov = squeeze(mean(bC));
    fCov = squeeze(mean(fC));
    chanlocs = data(1).EEG.chanlocs;

    % NEW May 05 2025 approach
    % % Loop through good trials
    % for trial = 1:length(goodTrials)
    %     tri = fPred{trial}(find(diff(fPred{trial}(:,1)) ~= 0),:);
    %     p = angle(hilbert(tri));
    %     peak = find(p(:,1) > 0);
    %     trough = find(p(:,1) < 0);
    %     pCov(trial,:,:) = cov(eegDs{trial}(peak,:));
    %     tCov(trial,:,:) = cov(eegDs{trial}(trough,:));
    % end
    % 
    % gamma = 1e-2;
    % pCov = squeeze(mean(pCov));
    % tCov = squeeze(mean(tCov));
    % tCov = tCov * (1 - gamma) +  gamma * mean(eig(tCov)) * eye(size(tCov));
    % 
    % % Run GED
    % [V(k,:,:),D] = eig(pCov,tCov);
    % [~,idx] = sort(diag(abs(D)),'descend');
    % V(k,:,:) = V(k,:,idx);
    % D = D(idx,idx);
    % V(k,:,:) = V(k,:,:) ./ vecnorm(V(k,:,:));
    % 
    % % Get topographies & time series rep
    % nC = 10;
    % TOP= squeeze(V(k,:,1:nC))' * dCov;
    % eeg = squeeze(mean(data(1).erpForeBP{:},3));
    % TS = squeeze(V(k,:,1:nC))' * eeg;

    % FUN FIGURE May 04 approach
    % trial = 30;
    % plot(zscore(eegDs{trial}(:,8)))
    % hold on
    % plot(zscore(bPred{trial}(:,8)))
    % plot(zscore(fPred{trial}(:,8)))
    % plot(zscore(dPred{trial}(:,8)))

    % fore = mTRFtrain(foreDs{trial},eegDs{trial},fsDesired,1,-250,750,lambda(k));
    % plot(zscore(eegDs{trial}(:,8)),'linewidth',1.5);hold on;
    % plot(zscore(fPred{trial}(:,8)),'linewidth',1.5)
    % fore = mTRFtrain(foreDs{trial},eegDs{trial},fsDesired,1,-250,750,lambda(k));
    % [fp,~] = mTRFpredict(foreDs{trial},eegDs{trial},fore);
    % plot(zscore(fp(:,8)),'linewidth',1.5)
    % legend({'eeg','all','single'})

    % trial = 566;
    % imagesc(linspace(0,3.5,size(bPred{4},1)),1:64,eegDs{trial}')
    % title('Example DIN Trial EEG Sub 275')
    % set(gca,'ydir','normal')
    % set(gca,'Fontsize',14)
    % colormap jet
    % xlim([0 3.5])
    % ylabel('Channels')
    % xlabel('Time (s)')
    % box off
    % xlabel('Time (s)')
    % pbaspect([6 2 1])
    % colormap jet
    % cb = colorbar;
    % caxis([-10 10])
    % cb.Label.String = 'uV';
    % hold on
    % sfinal = fullfile(finalsounds(trial).folder,finalsounds(trial).name);
    % [sfinal, Fs] = audioread(sfinal);
    % x = linspace(0,3.5,size(sfinal,1));
    % y = sfinal(:,2);
    % plot(x,y * 10,'k-','linewidth',2)
    % plot(linspace(0,3.5,size(eegDs{4},1)),33 + 3 * zscore(fPred{trial}(:,33))','k-','linewidth',2)
    % 
    % % Regularize reference covariance matrix
    % gamma = 1e-2;
    % bCov = bCov * (1 - gamma) +  gamma * mean(eig(bCov)) * eye(size(bCov));
    % eCov = eCov * (1 - gamma) +  gamma * mean(eig(eCov)) * eye(size(eCov));
    % 
    % % Run GED
    % [V(k,:,:),D] = eig(fCov,bCov);
    % [~,idx] = sort(diag(abs(D)),'descend');
    % V(k,:,:) = V(k,:,idx);
    % D = D(idx,idx);
    % V(k,:,:) = V(k,:,:) ./ vecnorm(V(k,:,:));
    % 
    % % Get topographies & time series rep
    % nC = 10;
    % top(k,:,:) = squeeze(V(k,:,1:nC))' * dCov;
    % eeg = squeeze(mean(data(1).erpForeBP{:},3));
    % ts(k,:,:) = squeeze(V(k,:,1:nC))' * eeg;


end

%% Post process
% 
% % Plot & save first n components
% maps = top;
% tsrs = ts;
% % 
% % for id = 1:10
% %     for n = 1:nC
% %     subplot(10,10,(id - 1) * 10 + n)
% %     topoplot((top(id,n,:)),chanlocs)
% %     camzoom(1.3)
% %     end
% % end
% 
% % Loop through each component
% for n = 1:nC
% 
% % Find component indices for maximum of first component
% muTop = squeeze(mean(maps(:,n,:)));
% cc = reshape(abs(corr(muTop,reshape(maps(:,n:end,:),[],64)')),length(IDs),nC - (n - 1));
% [~,idx] = max(cc,[],2);
% 
% % Get new averages
% for sub = 1:size(IDs,1)
% 
%     maps(sub,n,:) = top(sub,idx(sub),:);
%     tsrs(sub,n,:) = ts(sub,idx(sub),:);
% 
%     if corr(squeeze(maps(sub,n,:)),muTop) < 0
%         maps(sub,n,:) = -maps(sub,n,:);
%         tsrs(sub,n,:) = -tsrs(sub,n,:);
%     end
% 
% end
% end
% 
% 
% f0 = figure();
% for n = 1:nC
%     subplot(2,nC,n)
%     topoplot(mean(maps(:,n,:)),chanlocs)
%     camzoom(1.3)
%     title(sprintf('Component %d',n))
%     subplot(2,nC,n + 10)
%     plot(data(1).tFore,squeeze(mean(tsrs(:,n,:))),'linewidth',2)
%     box off
%     pbaspect([2 1 1])
% end
% 
% % New figure
% f = figure();
% n = 1;
% subplot(2,1,1)
% topoplot(mean(maps(:,n,:)),chanlocs)
% camzoom(1.3)
% subplot(2,1,2)
% plot(data(1).tFore,squeeze(mean(tsrs(:,n,:))),'linewidth',2)
% 
% % MTRF 
% M = figure();
% subplot(2,1,1)
% contourf(t,freqs,zscore(squeeze(mean((bMTRF(:,:,:,8)))),[],'all'),40)
% colormap jet
% % yscale log
% xlim([-250 500])
% subplot(2,1,2)
% contourf(t,freqs,zscore(squeeze(mean((fMTRF(:,:,:,8)))),[],'all'),40)
% colormap jet
% % yscale log
% xlim([-250 500])
% 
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
color = [0.0000 0.4470 0.7410;  % Blue
         0.6350 0.0780 0.1840]; % Red

f0 = figure;
% Background TRF
plot(t,(muBTRF) ./ data(1).fs,'color',color(1,:),'LineWidth',2)
hold on
plot([0 0],[-0.3 0.3],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)
plot([min(t) max(t)],[0 0],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)
fill([t fliplr(t)],(seBTRF) ./ data(1).fs,color(1,:),'FaceAlpha',0.3,'EdgeColor','none')
box off
grid off
pbaspect([3 2 1])
xlim([-200 500])
ylim([-0.1 0.1])
xlabel('Time (ms)')

ylabel('Magnitude (a.u.)')
title('Background TRFs C3 (1 - 30 Hz)')
set(gca,'fontsize',14)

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
ylim([-0.05 0.05])
pbaspect([3 2 1])
xlabel('Time (ms)')
ylabel('Magnitude (a.u.)')
title('Foreground TRFs C3 (1 - 30 Hz)')
set(gca,'fontsize',14)

%% Topographic maps


f2 = figure
subplot(1,3,1)
tIdx1 = find(t == 80);
topoplot(squeeze(mean(bTRF(:,tIdx1,:))) ./ data(1).fs,chanlocs)
colormap jet
colorbar
caxis([-0.08 0.08])
subplot(1,3,2)
tIdx2 = find(t == 160);
topoplot(squeeze(mean(bTRF(:,tIdx2,:))) ./ data(1).fs,chanlocs)
colormap jet
colorbar
caxis([-0.08 0.08])
subplot(1,3,3)
tIdx3 = find(t == 240);
topoplot(squeeze(mean(bTRF(:,tIdx3,:))) ./ data(1).fs,chanlocs)
colormap jet
colorbar
caxis([-0.08 0.08])


f3 = figure
subplot(1,3,1)
tIdx1 = find(t == 80);
topoplot(squeeze(mean(fTRF(:,tIdx1,:))) ./ data(1).fs,chanlocs)
colormap jet
colorbar
caxis([-0.02 0.02])
subplot(1,3,2)
tIdx2 = find(t == 160);
topoplot(squeeze(mean(fTRF(:,tIdx2,:))) ./ data(1).fs,chanlocs)
colormap jet
colorbar
caxis([-0.02 0.02])
subplot(1,3,3)
tIdx3 = find(t == 240);
topoplot(squeeze(mean(fTRF(:,tIdx3,:))) ./ data(1).fs,chanlocs)
colormap jet
colorbar
caxis([-0.02 0.02])


% 
% 
% % Background Topography
% idx = find(t >= 0 & t < 500);
% for time = 1:length(idx)
% 
% f2 = figure('position',[500 500 420 350]);
% sgtitle('TRF Topographies +3 dB')
% 
% subplot(4,2,[1 3 5])
% topoplot(mean(bTRF(:,idx(time),:)),chanlocs)
% colormap jet
% title('Background')
% set(gca,'fontsize',14)
% 
% subplot(4,2,[2 4 6])
% topoplot(mean(fTRF(:,idx(time),:)),chanlocs)
% colormap jet
% title('Foreground')
% set(gca,'fontsize',14)
% 
% subplot(4,2,[7 8])
% fill([t(idx(1):idx(time)) , fliplr(t(idx(1):idx(time)))],[zeros(1,time),ones(1,time)],color(2,:),'FaceAlpha',0.7,'EdgeColor','none')
% hold on
% xlim([0 500])
% pbaspect([2 0.1 1])
% grid off
% yticks([])
% if t(idx(time)) < 500 & t(idx(time)) > 0
%     xticks([0 t(idx(time)) 500])
% else
%     xticks([0 500])
% end
% xticklabels({'',sprintf('%0.1f',t(idx(time))),''})
% xlabel('Time (ms)')
% 
% frame = getframe(f2);
% im{n - 1} = frame2im(frame);
% [A,map] = rgb2ind(im{n - 1},164);
% filename = 'TRF movie.gif';
% if time == 1
%     imwrite(A,map,filename,"gif",LoopCount=Inf, ...
%         DelayTime=0.17)
% else
%     imwrite(A,map,filename,"gif",WriteMode="append", ...
%         DelayTime=0.17)
% end
% 
% end


