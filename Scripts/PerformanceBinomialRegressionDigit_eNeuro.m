%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Tylor J Harlow 3/12/2026 and Laila Almotwaly 11/29/2026

% Housekeeping
clear
clc

% Set directory bases
base = './data2/';
base2 = './preprocessed2/';

% Grab files of interest
basedir = append(base2,'final/');
files = dir(basedir);
files = files(3:end);

% Get list of subject IDs & dates
names = cell2mat({files.name}.');
IDs = names(:,1:7);

% % Get excluded indices
load(fullfile(base2,'Exclude.mat'))

% Get reduced
inc = setdiff(1:size(IDs,1),exclude);
IDs = IDs(inc,:);

% Load sound statistics file
load('./preprocessed2/DistancesDigit_eNeuro.mat')

%% Gather participant data

tbl = table([],[],[],[],[],[],[],'VariableNames',{'ID','Mdist','Invar','Correct','Trial','SoundCond','Digit'});

% Reshape
V = v';
M = m';

% Choose participant
for sub = 1:length(IDs)

    % Start counter
    tic
    fprintf('Running %s...\n',IDs(sub,:))

    % Set dataset to clean
    data = initialize();
    data.ID = IDs(sub,:);

    % Check if previous version exists
    str = sprintf(append(base2,'final/%s.mat'),data(1).ID);
    load(str,'data');

    % Gather responses
    data(1).digit = 1;
    data(1).blocks = 1:4;
    data = processSNRTrials(data);
    resp = zeros(size(data(1).response,1),1);
    idx = data(1).trials;
    type = data(1).type;
    type = repelem(type,1,3)';

    % Check sizing
    assert(3*numel(idx) == numel(resp))

    % Index correct trials
    crct = data(1).idx;
    resp(crct) = 1;

    % Get digit level average performance
    mu(sub) = length(crct) ./ length(resp);

    % Build small table
    id = repmat(sub,length(resp),1);
    m = M(:,idx); v = V(:,idx);
    m = m(:); v = v(:);
    trial = repelem(idx(:)', 3)';
    sound = type(:);
    digit = repmat((1:3)', numel(idx), 1);
    smltbl = table(id,m,-v,resp,trial,sound,digit,'VariableNames',{'ID','Mdist','Invar','Correct','Trial','SoundCond','Digit'});
    tbl = cat(1,tbl,smltbl);
end

%% Post process
f0 = "Correct ~ Digit + Invar + Mdist + SoundCond + (1 | ID) + (1 | Trial)";
f1 = "Correct ~ Digit + Invar + Mdist + (1 | ID) + (1 | Trial)";
f2 = "Correct ~ Digit + Invar + (1 | ID) + (1 | Trial)";

% Categorical ID
tbl.ID = categorical(tbl.ID);
tbl.SoundCond = categorical(tbl.SoundCond);

% (optional but usually better than MPL for GLME)
mdl0 = fitglme(tbl, f0, 'Distribution','binomial','Link','logit','FitMethod','Laplace');
mdl1 = fitglme(tbl, f1, 'Distribution','binomial','Link','logit','FitMethod','Laplace');
mdl2 = fitglme(tbl, f2, 'Distribution','binomial','Link','logit','FitMethod','Laplace');
mdl  = mdl1;
cp = compare(mdl1,mdl2)

cp1 = compare(mdl0,mdl1)

Name = mdl1.CoefficientNames(:); Estimate = fixedEffects(mdl1); SE = sqrt(diag(mdl1.CoefficientCovariance));
muInvar = mean(tbl.Invar,'omitnan'); sdInvar = std(tbl.Invar,'omitnan');
muMdist = mean(tbl.Mdist,'omitnan'); sdMdist = std(tbl.Mdist,'omitnan');
save(fullfile(base2,'BehaviourModel_eNeuro.mat'),'Name','Estimate','SE','muInvar','sdInvar','muMdist','sdMdist')

disp(mdl2.Coefficients); disp(mdl1.Coefficients); disp(mdl0.Coefficients); disp(anova(mdl0))
c1 = mdl1.Coefficients; k = ~strcmp(c1.Name,'(Intercept)');
p = c1.pValue(k); [ps,o] = sort(p); n = numel(p);
q = ps .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(o) = min(q,1);
disp(table(c1.Name(k), c1.Estimate(k), c1.SE(k), p, q, ...
    'VariableNames',{'Term','Estimate','SE','p_uncorrected','p_BH'}))

tbl.IDTrial = categorical(strcat(string(tbl.ID), '_', string(tbl.Trial)));
isoRE = {'(1 | ID) + (1 | Trial) + (1 | IDTrial)', ...
         '(1 | ID) + (Invar - 1 | ID) + (Mdist - 1 | ID) + (1 | Trial)'};
isoLab = {'a: + participant-by-trial intercept', 'b: + per-participant SI and CS slopes'};
for ii = 1:numel(isoRE)
    mi = fitglme(tbl, ['Correct ~ Digit + Invar + Mdist + ' isoRE{ii}], 'Distribution','binomial','Link','logit','FitMethod','Laplace');
    fprintf('\n===== Isolation model %s =====\n', isoLab{ii}); disp(mi.Coefficients)
    [psi,~,~] = covarianceParameters(mi); for g = 1:numel(psi), fprintf('  RE %d variance: %s\n', g, mat2str(diag(psi{g})',4)); end
    fprintf('  AIC %.1f  BIC %.1f  (Table 2 model: AIC %.1f  BIC %.1f)\n', mi.ModelCriterion.AIC, mi.ModelCriterion.BIC, mdl1.ModelCriterion.AIC, mdl1.ModelCriterion.BIC);
end

f = 'Correct ~ SoundCond + (1 | ID) + (1 | Trial)';
mdl = fitglme(tbl,f, 'Distribution','binomial','Link','logit','FitMethod','Laplace');
anova(mdl)

%% Models with full random-effects structure
tbl.IDTrial = categorical(strcat(string(tbl.ID), '_', string(tbl.Trial)));
reBP = {'(1 | ID)', '(Invar - 1 | ID)', '(Mdist - 1 | ID)', '(1 | Trial)', '(1 | IDTrial)'};
fprintf('\n===== Best-practice models (E7, simplified per E9) =====\n');
bp2 = fitSimplify(tbl, 'Correct ~ Digit + Invar', reBP([1 2 4 5]));
bp1 = fitSimplify(tbl, 'Correct ~ Digit + Invar + Mdist', reBP);
bp0 = fitSimplify(tbl, 'Correct ~ Digit + Invar + Mdist + SoundCond', reBP);
disp(bp2.Coefficients); disp(bp1.Coefficients); disp(bp0.Coefficients); disp(anova(bp0))
c1 = bp1.Coefficients; k = ~strcmp(c1.Name,'(Intercept)');
p = c1.pValue(k); [ps,o] = sort(p); n = numel(p);
q = ps .* n ./ (1:n)'; q = flipud(cummin(flipud(q))); q(o) = min(q,1);
fprintf('Best-practice model 2 (Digit + SI + CS), BH across Digit/SI/CS, uncorrected alongside:\n');
disp(table(c1.Name(k), c1.Estimate(k), c1.SE(k), p, q, ...
    'VariableNames',{'Term','Estimate','SE','p_uncorrected','p_BH'}))

labs6 = {'Babble','Factory','Fire','Freeway','Water','WN'};
cats = categories(tbl.SoundCond);
nd = table(repmat(tbl.ID(1),numel(cats),1), zeros(numel(cats),1), zeros(numel(cats),1), zeros(numel(cats),1), ...
    zeros(numel(cats),1), categorical(cats, cats), repmat(2,numel(cats),1), ...
    'VariableNames',{'ID','Mdist','Invar','Correct','Trial','SoundCond','Digit'});
[pc, ci] = predict(mdl, nd, 'Conditional', false);
uIDs = categories(tbl.ID); raw = nan(numel(uIDs), numel(cats));
for i = 1:numel(uIDs), for c = 1:numel(cats)
    s = tbl.ID == uIDs{i} & tbl.SoundCond == cats{c}; raw(i,c) = 100*mean(tbl.Correct(s));
end, end
fprintf('\nPer-category accuracy (E11): model estimate (model SE) | raw mean +- SEM across subjects\n');
for c = 1:numel(cats)
    fprintf('  %-8s %7.3f%% (%.3f) | %7.3f%% +- %.3f\n', labs6{str2double(cats{c})}, 100*pc(c), 100*diff(ci(c,:))/3.92, ...
        mean(raw(:,c),'omitnan'), std(raw(:,c),'omitnan')/sqrt(sum(~isnan(raw(:,c)))));
end

%% Figures

color = [0      0.4470 0.7410;
         0.6350 0.0780 0.1840];

% 1) Grid over Invar (hold Mdist constant at its mean)
invarRange = linspace(min(tbl.Invar,[],'omitnan'), max(tbl.Invar,[],'omitnan'), 200).';
mdist_const = mean(tbl.Mdist, 'omitnan');

dummyID = tbl.ID(1);

scCats = categories(tbl.SoundCond);
scRef  = categorical(scCats(1), scCats);

newtbl = table( ...
    repmat(dummyID, numel(invarRange), 1), ...
    repmat(mdist_const, numel(invarRange), 1), ...
    invarRange, ...
    zeros(numel(invarRange),1), ...
    [1:numel(invarRange)]', ...
    repmat(scRef, numel(invarRange), 1), ...
    repmat(2, numel(invarRange), 1), ...           % Digit held at the middle digit (2)
    'VariableNames', {'ID','Mdist','Invar','Correct','Trial','SoundCond','Digit'});

% 2) Population curve with 95% CI
[pop_pred, pop_CI] = predict(mdl1, newtbl, 'Conditional', false, 'Alpha', 0.05);

figure; hold on;
% Shaded CI band
x = invarRange;
ci_lo = pop_CI(:,1);
ci_hi = pop_CI(:,2);
fill([x; flipud(x)], [ci_lo; flipud(ci_hi)], color(1,:), ...
     'EdgeColor','none', 'FaceAlpha',0.3);

% Population mean curve
plot(x, pop_pred, 'color',color(1,:), 'LineWidth', 2);

mdistRange  = linspace(min(tbl.Mdist,[],'omitnan'), ...
                       max(tbl.Mdist,[],'omitnan'), 200).';
invar_const = mean(tbl.Invar, 'omitnan');

newtbl_m = table( ...
    repmat(dummyID,     numel(mdistRange), 1), ...
    mdistRange, ...
    repmat(invar_const, numel(mdistRange), 1), ...
    zeros(numel(mdistRange), 1), ...
    (1:numel(mdistRange))', ...
    repmat(scRef,       numel(mdistRange), 1), ...
    repmat(2,           numel(mdistRange), 1), ...   % Digit held at the middle digit (2)
    'VariableNames', {'ID','Mdist','Invar','Correct','Trial','SoundCond','Digit'});

[pop_pred_m, pop_CI_m] = predict(mdl1, newtbl_m, ...
                                 'Conditional', false, 'Alpha', 0.05);

xm      = mdistRange;
ci_lo_m = pop_CI_m(:,1);
ci_hi_m = pop_CI_m(:,2);
fill([xm; flipud(xm)], [ci_lo_m; flipud(ci_hi_m)], color(2,:), ...
     'EdgeColor','none', 'FaceAlpha',0.3);
plot(xm, pop_pred_m, 'color', color(2,:), 'LineWidth', 2);

% 4) Cosmetics
xlabel('Predictor (z-score)');
ylabel('P(Correct)');
title('Distractor Stationarity & Performance');
ylim([0 1]);
xlim([-4.5 1.5])
xticks([-4.5:0.5:2])
axis square
grid on;
uistack(findobj(gca,'Type','line','-and','Color',[0 0 0]), 'top');
legend({'','Stationarity', ...
        '','Cosine Similarity'}, ...
       'Location','best');
hold off;

labels = {'Babble','Factory','Fire','Freeway','Water','WN'};
uconds = unique(tbl.SoundCond);
cmap = lines(numel(uconds));

figure;
tlo = tiledlayout(4, 4, 'TileSpacing','compact', 'Padding','compact');

ax_t = nexttile(tlo, 1, [1 3]); hold(ax_t,'on');
ax_s = nexttile(tlo, 5, [3 3]); hold(ax_s,'on');
ax_r = nexttile(tlo, 8, [3 1]); hold(ax_r,'on');

% Basic figure parameters
set(0,'defaultLineLineWidth',2);
set(0,'defaultAxesFontSize',14);
set(0,'defaultAxesXGrid','on')
set(0,'defaultAxesYGrid','on')

scH = gobjects(numel(uconds),1);
for c = 1:numel(uconds)
    cond = uconds(c);
    sel  = tbl.SoundCond == cond;
    if ~any(sel), continue; end
    x_c = tbl.Invar(sel);
    y_c = tbl.Mdist(sel);
    col = cmap(c,:);

    if c <= numel(labels)
        nm = labels{c};
    else
        nm = sprintf('Cond %g', double(cond));
    end

    % Top: Invar histogram + KDE
    histogram(ax_t, x_c, 'Normalization','pdf', ...
              'EdgeColor','none', 'FaceColor',col, 'FaceAlpha',0.2, ...
              'HandleVisibility','off');
    pdx = fitdist(x_c, 'kernel');
    xg  = linspace(min(x_c), max(x_c), 200);
    plot(ax_t, xg, pdf(pdx, xg), 'Color',col, 'LineWidth',1.5, ...
         'HandleVisibility','off');

    % Right: Mdist histogram + KDE (horizontal)
    histogram(ax_r, y_c, 'Normalization','pdf', ...
              'EdgeColor','none', 'FaceColor',col, 'FaceAlpha',0.2, ...
              'Orientation','horizontal', 'HandleVisibility','off');
    pdy = fitdist(y_c, 'kernel');
    yg  = linspace(min(y_c), max(y_c), 200);
    plot(ax_r, pdf(pdy, yg), yg, 'Color',col, 'LineWidth',1.5, ...
         'HandleVisibility','off');

    scH(c) = scatter(ax_s, x_c, y_c, 18, col, 'filled');
    scH(c).MarkerFaceAlpha = 0.7;
    scH(c).MarkerEdgeColor = 'none';
    scH(c).DisplayName     = nm;
end

set(ax_t, 'XTickLabel',[], 'YTickLabel',[]);
box(ax_t,'off'); grid(ax_t,'on');

xlabel(ax_s, 'Stationarity (z-score)');
ylabel(ax_s, 'Cosine Similarity (z-score)');
axis(ax_s, 'square'); grid(ax_s,'on');

set(ax_r, 'XTickLabel',[], 'YTickLabel',[]);
box(ax_r,'off'); grid(ax_r,'on');

linkaxes([ax_t, ax_s], 'x');
linkaxes([ax_s, ax_r], 'y');

legend(ax_s, scH, 'Location','bestoutside');
title(tlo, 'Cosine Similarity vs Stationarity by Condition');

uIDs    = unique(tbl.ID);
perfMat = nan(numel(uIDs), numel(uconds));
for i = 1:numel(uIDs)
    for c = 1:numel(uconds)
        sel = tbl.ID == uIDs(i) & tbl.SoundCond == uconds(c);
        if any(sel)
            perfMat(i,c) = mean(tbl.Correct(sel), 'omitnan');
        end
    end
end

[~, order] = sort(mean(perfMat, 1, 'omitnan'), 'descend');
perfMat    = perfMat(:, order);
sortedLab  = labels(order);
sortedCmap = cmap(order, :);

figure;
hold on
for k = 1:size(perfMat,2), al_goodplot(perfMat(:,k), k, 0.5, sortedCmap(k,:), 'bilateral'); end
set(gca,'XTick',1:size(perfMat,2),'XTickLabel',sortedLab)
title(sprintf('Accuracy by background sound (best \\rightarrow worst, n = %d)', numel(uIDs)));
box off;
