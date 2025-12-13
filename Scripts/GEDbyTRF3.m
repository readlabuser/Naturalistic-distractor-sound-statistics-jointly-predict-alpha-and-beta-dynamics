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
 
%% Process all data

% Loop through participants
for sub = 1:length(IDs)

    % Load dataset %
    % Loop ID
    tic
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to load
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'postGEIG/%s.mat'),data(1).ID);
    load(str);

    % grab bad trials
    [All,Bad,missing] = GetGoodTrials(data);

    % Grab foreground activity
    fDat = double(data(1).erpFore);

    % Define function mapping to foreground
    b2f = @(x) reshape(((x - 1) * 3 + [1 2 3])',[],1);

    % Find all good & correct trials
    fDat(:,:,b2f(Bad)) = [];

    % Run actual GED %
    % Get Signal & Reference Covariance matrices for erp
    chanlocs = data(1).EEG.chanlocs;
    uf = mean(fDat(:,:,1:3:end),3)';
    trf = squeeze(fore.w);
    uf = uf - mean(uf,1);
    uf = uf ./ std(uf,0,1);
    fCovERP = cov(uf);

    % Cross varidation (k-fold cross-validation)
    cv = cvpartition(length(goodTrials),'holdout',0.2);
    testids  = cv.test;
    trainids = setdiff(1:length(goodTrials),testids);

    % Build S and R from held-out ŷ_fg and residuals
    C = size(eegDs{1}, 2);
    S = zeros(C); R = zeros(C); SigX = zeros(C);
    for tr = 1:length(trainids)
        X = eegDs{tr};  X = X - mean(X,1);  %X = X ./ std(X,0,1);
        Y = fPred{tr};  Y = Y - mean(Y,1);  %Y = Y ./ std(Y,0,1);
        Z = bPred{tr};  Z = Z - mean(Z,1);  %Z = Z ./ std(Z,0,1);
        Res = X - Y;

        S = S + (Y.'   * Y  ) / (size(Y,1)  - 1);
        R = R + (X.' * X) / (size(Z,1)- 1);
        SigX = SigX + (X.'   * X  ) / (size(X,1)  - 1);
    end
    S = S / numel(trainids);
    R = R / numel(trainids);
    SigX = SigX / numel(trainids);

    % Shrink R to its diagonal
    gamma = 1e-2;
    R = (1-gamma)*R + gamma*diag(diag(R));

    % Get whitened stimulus matrix
    [S, R] = deal((S+S.')/2, (R+R.')/2);
    [VR, DR] = eig(R); DR = diag(max(diag(DR), eps));
    Rminhalf = VR * diag(1./sqrt(diag(DR))) * VR.';
    Swh = (Rminhalf * S * Rminhalf + (Rminhalf * S * Rminhalf)')/2;

    % Generalized eigendecomposition
    [U, D] = eig(Swh); 
    [evals_train, ord] = sort(real(diag(D)),'descend');
    u1 = U(:,ord(1));
    w  = Rminhalf * u1;
    w  = w / sqrt(real(w' * R * w));

    % Get rayleigh and WEF
    lambda.train(sub) = real(w' * S * w);
    wef.train(sub)    = evals_train(1) / sum(evals_train);

    % Get evaluations from testing 
    Sstar = zeros(C); Rstar = zeros(C);
    for tr = 1:numel(testids)
        X = eegDs{tr};  X = X - mean(X,1);  %X = X ./ std(X,0,1);
        Y = fPred{tr};  Y = Y - mean(Y,1);  %Y = Y ./ std(Y,0,1);
        Z = bPred{tr};  Z = Z - mean(Z,1);  %Z = Z ./ std(Z,0,1);
        Res = X - Y;

        Sstar = Sstar + (Y.'   * Y   ) / (size(Y,  1) - 1);
        Rstar = Rstar + (X.' * X) / (size(Z,1) - 1);
    end
    Sstar = Sstar / numel(testids);
    Rstar = Rstar / numel(testids);
    Sstar = (Sstar+Sstar.')/2; Rstar = (Rstar+Rstar.')/2;

    % Get rayleigh and WEF
    lambda.test(sub) = real( (w' * Sstar * w) / (w' * Rstar * w) );

    % Eigendecomposition for WEF
    [Vrt, Drt] = eig(Rstar); Drt = diag(max(diag(Drt),eps));
    Rstar_minhalf = Vrt * diag(1./sqrt(diag(Drt))) * Vrt.';
    Swh_test = Rstar_minhalf * Sstar * Rstar_minhalf; Swh_test = (Swh_test+Swh_test.')/2;

    % Evaluate optimal WEF for testing trial
    evals_test = sort(real(eig(Swh_test)),'descend');
    wef.test_oracle(sub) = evals_test(1) / sum(evals_test);

    % Training as fraction of optimal
    w_tilde = Rstar_minhalf * w;
    wef.test_w(sub) = real( (w_tilde' * Swh_test * w_tilde) / trace(Swh_test) );

    % Haufe topography
    topo = SigX * w; topo = topo / max(abs(topo));
 
    % Project to component time course
    comp = uf * w;                           % T×1

    % Baseline-correct component (e.g., −250–0 ms)
    t = data(1).tFore;                       % time in seconds
    baseIdx = t >= -0.25 & t < 0;            % adjust to your epoch
    comp = comp - mean(comp(baseIdx));

    % % Find N100 and set polarity once
    % n1Idx = t >= 0.075 & t <= 0.25;         % 75–125 ms
    % [~, pk] = min(comp(n1Idx));              % most negative point
    % % If for some reason the most extreme is positive, flip to enforce negativity
    % if comp(find(n1Idx,1,'first') + pk - 1) > 0
    %     w    = -w;
    %     topo = -topo;
    %     comp = -comp;
    % end

    % Save for plotting
    Vtrf(sub,:)  = w.';        % weights
    trfTop(sub,:)= topo.';     % forward/activation map

    % % Plot (Haufe pattern already computed)
    % subplot(6,7,sub)
    % topoplot(topo, chanlocs);

    evo(sub,:) = comp;

    % Finished
    fprintf('finished %s in %0.1f minutes\n',IDs(sub,:),toc / 60);

end

for sub = 1:length(IDs)
    if corr(mean(trfTop)',trfTop(sub,:)') < 0
        Vtrf(sub,:) = -Vtrf(sub,:);
        trfTop(sub,:) = -trfTop(sub,:);
        evo(sub,:) = -evo(sub,:);
    end
end
% 
% for sub = 1:length(IDs)
%   % Plot (Haufe pattern already computed)
%     subplot(6,7,sub)
%     topoplot(trfTop(sub,:), chanlocs);
% 
% end
% % 
mu = mean(trfTop);
nanmean(corr(mu',trfTop'))
% % % Triple check directionality
% % % for iter = 1:100
% 
% % % end

%%
for sub = 1:length(IDs)
    subplot(6,7,sub)
    topoplot(trfTop(sub,:), chanlocs);
    idx = setdiff(1:length(IDs),sub);
    mu = mean(trfTop(idx,:))';
    cc(sub) = corr(mu,trfTop(sub,:)');
end

%% Get Histogram

c = atanh(cc);
c(c > 1) = 1;
histogram(c,25,'Normalization','probability')
box off
pbaspect([2 1 1])
xlabel('Correlation')
ylabel('Probability')
title('Correlation to Avg Topography')
hold on 
plot([mean(c) mean(c)],[0 1],'--','color',[0.5 0.5 0.5])
text(0.45,0.2,sprintf('Mean = %0.2f',mean(c)))
ylim([0 0.4])
xlim([0 1])

%% Nice histogram

% Setp plots
color = [0.6350 0.0780 0.1840;
         0.0000 0.4470 0.7410];

% Get density fit
x = 0:0.02:1;
c = atanh(cc);
c(c > 1) = 1;
pd  = fitdist(c','kernel');
fit = pdf(pd,x);
Y = fit ./ sum(fit,2);                 

% Plot using a sqrt visual scale without changing reported units
plot(x, Y, 'LineWidth', 2,'color',color(2,:));    
hold on

% Setup histogram and grab colors
dx      = mean(diff(x));              
edges   = 0:0.05:1;             
centers = edges(1:end-1) + diff(edges)/2;         

% Plot histogram re-scaled to density plot
H_pdf = histcounts(c, edges, 'Normalization','pdf');
H_Y   = H_pdf * dx;
bar(centers, (H_Y), 1.0, ...
    'FaceColor', color(2,:), ...
    'FaceAlpha', 0.20, ...
    'EdgeColor', 'none', ...
    'HandleVisibility','off');

% Average plot
plot([mean(c) mean(c)],[0 1],'--','color',[0.5 0.5 0.5])

% Labels and Other fun stuff
xlim([0 1])
xticks([0:0.25:1])
ylabel('Probability density')         
xlabel('atanh(\rho)')
pbaspect([2 1 1]); 
ylim([0 0.15])
box off
title('Correlation to Avg Comp')

%% Plot average projections
evoMu = mean(evo);
evoSe = std(evo) ./sqrt(size(evo,1));
evoSe = [evoMu + evoSe, fliplr(evoMu - evoSe)];
plot(t,evo,'-','color',[0.5 0.5 0.5],'linewidth',0.7)
hold on
plot(t,evoMu,'-','color',color(2,:),'linewidth',2)
fill([t,fliplr(t)],evoSe,color(2,:),'FaceAlpha',0.2,'EdgeColor','none')
ylabel('Magnitude (au)')
xlabel('Time (s)')
box off
xlim([-0.25 0.5])
pbaspect([2 1 1])
title('Foreground Projections')

%% Get projections and build table 
 
% Initialize GAM table 
tbl = table([],[],[],[],[],[],[],[],'VariableNames', ...
    {'Subject','Trial','Time','Correct','TRF','Stat','Dist','ARStart'});

% Load sound statistics file
load('Distances.mat')
m = m';

% Resize stationarity and distance measures
m = repelem(m,3);
v = repelem(v,3);

% Loop through participants
for sub = 1:length(IDs)
    
    % Load dataset %
    % Loop ID
    tic
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to load
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'postGEIG/%s.mat'),data(1).ID);
    load(str,'data');


    % Grab trial labels and idx for bad eeg 
    % Process correct/incorrect trials
    data(1).digit = 1;
    data(1).blocks = 1:4;
    data = processSNRTrials(data);
    crct = data(1).idx;
    
    % Filter and epoch
    data(1).filtType = "band";
    data(1).fwin = [-0.25 0.75];
    data = epoch(data);

    % grab bad trials
    [All,Bad,missing] = GetGoodTrials(data);

    % Grab foreground activity
    fDat = double(data(1).erpFore);

    % Define function mapping to foreground
    b2f = @(x) reshape(((x - 1) * 3 + [1 2 3])',[],1);

    % Remove bad trials from eeg
    goodTrials = All;
    goodTrials(Bad) = [];
    goodTrials = b2f(goodTrials');
    fDat(:,:, b2f(Bad)) = [];

    % Find all good & correct trials
    [~,gg,~] = intersect(goodTrials, crct,'rows');

    % Snatch eigenvectors
    % verp = Verp(sub,:)';
    vtrf = Vtrf(sub,:)';

    % Get Signal & Reference Covariance matrices
    chanlocs = data(1).EEG.chanlocs;
    uf = mean(fDat,3);
    % fCovERP = squeeze(cov(uf'));
    fCovTRF = squeeze(mean(fC));

    % Initialize accuracy & time matrices
    t = data(1).tFore;
    acc = [];
    time = [];
    trials = [];
    % respERP = [];
    respTRF = [];
    stat = [];
    dist = [];
    arstart = [];   

    % Loop through trials
    for trial = 1:length(goodTrials)

        % Get trial projection
        % respERP(:,trial) = verp' * fDat(:,:,trial);
        X = (fDat(:,:,trial))';     % T x C
        X = X - mean(X,1);
        respTRF(:,trial) = X * vtrf;

        % Baseline normalize
        baseIdx = t >= -0.25 & t < 0;
        respTRF(:,trial) = respTRF(:,trial) - mean(respTRF(baseIdx,trial), 1);

        % Check if goodtrial
        if ismember(trial,gg)
            acc = [acc , ones(size(respTRF(:,trial)))];
        else
            acc = [acc , zeros(size(respTRF(:,trial)))];
        end

        % Setup distance and stationarity
        stat = [stat , ones(size(respTRF(:,trial))) .* -v(goodTrials(trial))];
        dist = [dist , ones(size(respTRF(:,trial))) .* -m(goodTrials(trial))];

        % Setup time array
        time = [time , t'];

        % Setup trials array
        trials = [trials, repelem(trial,length(t),1)];

        % Flag trial starts for autocorrelation in gam
        arstart = [arstart , [1; zeros(length(t) - 1,1)]];

    end

    % Get cleaned averages
    % uERP(:,sub) = mean(respERP,2);
    uTRF(:,sub) = mean(respTRF,2);
    % erpTop(sub,:) = verp' * fCovERP;
    % trfTop(sub,:) = vtrf' * fCovTRF;

    % Build tables for GAM %
    % Build small table
    id = repmat({IDs(sub,:)},size(acc,1), size(acc,2));
    smltbl = table(id(:),trials(:),time(:),acc(:),respTRF(:), ...
        stat(:),dist(:),arstart(:), ...
        'VariableNames',{'Subject','Trial','Time','Correct','TRF','Stat','Dist','ARStart'});

    % Build big table
    tbl = [tbl ; smltbl];

    % Finished
    fprintf('finished %s in %0.1f minutes\n',IDs(sub,:),toc / 60);

end

% Save important stuff
writetable(tbl,'./preprocessed2/GEDgamBack2.csv')
save('./preprocessed2/GEDgamBack2.mat','-v7.3')


%% Figures after R
% Load 
stat = readtable('/Applications/Toolbox/DIN/preprocessed2/GED_Stat.csv');
dist = readtable('/Applications/Toolbox/DIN/preprocessed2/GED_Dist.csv');

% Basic figure parameters
set(0,'defaultLineLineWidth',2);
set(0,'defaultAxesFontSize',14);
set(0,'defaultAxesXGrid','off')
set(0,'defaultAxesYGrid','off')

% Initiate stat figure
f0 = figure;
U = unique(stat.Stat);

% Define colormap
color = [0      0.4470 0.7410;
         0.6350 0.0780 0.1840];

% Get blue and red
blue = color(1,:) .* linspace(0.2,1.2,6)';
red = color(2,:) .* linspace(0.2,1.2,6)';

% Get plots
for u = 1:length(U)

    % Indices
    idx = find(stat.Stat == U(u));
    
    % Unload
    time = stat.Time(idx);
    fit = stat.fit(idx);
    ci = [stat.ci_lo(idx); stat.ci_hi(idx)];

    % Plot
    plot(time,fit,'color',blue(u,:))
    hold on
end

% Get axes data
ax = gca; co = ax.ColorOrder;

% Get plots
for u = 1:length(U)
    % Indices
    idx = find(stat.Stat == U(u));
    
    % Unload
    time = stat.Time(idx);
    fit = stat.fit(idx);
    ci = [stat.ci_lo(idx); flipud(stat.ci_hi(idx))];

    % Fill
    fill([time;flipud(time)],ci,blue(u,:),'FaceAlpha',0.2,'EdgeColor','none')
    hold on
end

% Basic griding
plot([0 0],[-10 10],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)
plot([min(time) max(time)],[0 0],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)

% Generalities
box off
pbaspect([2 1 1])
xlim([-0.250 0.500])
ylim([-3 1.5])
yticks([-3:1.5:1.5])
xlabel('Time (s)')
ylabel('Magnitude (au)')
legend({'-3','-2','-1','0','1'})
title('Foreground ERP by Stationarity')






% Initiate stat figure
f1 = figure;
U = unique(dist.Dist);

% Define colormap
color = [0      0.4470 0.7410;
         0.6350 0.0780 0.1840];

% Get plots
for u = 1:length(U)

    % Indices
    idx = find(dist.Dist == U(u));
    
    % Unload
    time = dist.Time(idx);
    fit = dist.fit(idx);
    ci = [dist.ci_lo(idx); dist.ci_hi(idx)];

    % Plot
    plot(time,fit,'color',red(u,:))
    hold on
end

% Get axes data
ax = gca; co = ax.ColorOrder;

% Get plots
for u = 1:length(U)
    % Indices
    idx = find(dist.Dist == U(u));
    
    % Unload
    time = dist.Time(idx);
    fit = dist.fit(idx);
    ci = [dist.ci_lo(idx); flipud(dist.ci_hi(idx))];

    % Fill
    fill([time;flipud(time)],ci,red(u,:),'FaceAlpha',0.2,'EdgeColor','none')
    hold on
end

% Basic griding
plot([0 0],[-10 10],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)
plot([min(time) max(time)],[0 0],'--','color',[0.5 0.5 0.5 0.5],'LineWidth',2)

% Generalities
box off
pbaspect([2 1 1])
xlim([-0.250 0.500])
ylim([-3 1.5])
yticks([-3:1.5:1.5])
xlabel('Time (s)')
ylabel('Magnitude (au)')
legend(({'-3','-2','-1','0','1'}))
title('Foreground ERP by Dist')


