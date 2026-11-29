%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Laila Almotwaly 11/29/2026

clear; clc
root = pwd;
main = pwd;
P = fullfile(root,'preprocessed2'); FD = fullfile(root,'figures'); if ~exist(FD,'dir'), mkdir(FD); end
F = load(fullfile(P,'AlphaBetaFOOOF_eNeuro.mat'),'Mu','MuB','hz');
C = load(fullfile(P,'AlphaBetaFOOOFclusters_eNeuro.mat'),'clusters');
L = load(fullfile(main,'Chanlocs.mat'),'chanlocs');
Mu = F.Mu; MuB = F.MuB; hz = F.hz;
Y = cell2mat({L.chanlocs.Y}.'); left = find(Y > 0); right = find(Y < 0);
mid = find(endsWith(lower({L.chanlocs.labels}),'z'))'; left = setdiff(left, mid); right = setdiff(right, mid);

red = [0.70 0.08 0.18]; blue = [0.00 0.45 0.74];
roi = {intersect(C.clusters.alpha, left),  'Left Alpha',   red,  [7 13];
       intersect(C.clusters.alpha, right), 'Right Alpha',  red,  [7 13];
       C.clusters.beta,                    'Central Beta', blue, [15 25]};
nR = size(roi,1);
for r = 1:nR, fprintf('%-12s %s\n', roi{r,2}, strjoin({L.chanlocs(roi{r,1}).labels},' ')); end
winLab = {'Background Only','Foreground-Background'};
light = @(c) 1 - 0.45*(1 - c);

fs = 8; lw = 1.6;
f = figure('Color','w','Units','centimeters','Position',[2 2 18 6.3*nR]);
auc = cell(nR,1); tl = tiledlayout(f,nR,3,'TileSpacing','compact','Padding','compact');
for r = 1:nR
    ch = roi{r,1}; col = roi{r,3}; band = hz >= roi{r,4}(1) & hz <= roi{r,4}(2);
    S = squeeze(mean(Mu(:,:,ch,:),3));
    SB = squeeze(mean(MuB(:,ch,:),2));
    hb = hz(band);
    auc{r} = squeeze(trapz(hb, S(:,:,band), 3)) - trapz(hb, SB(:,band), 2);
    ax = nexttile(tl,[1 2]); hold on
    if contains(roi{r,2},'Alpha'), cols = {col, light(col)};
    else, cols = {light(col), col}; end
    h = gobjects(2,1);
    for w = 1:2
        m = squeeze(mean(S(:,w,:),1))'; se = squeeze(std(S(:,w,:),0,1))'/sqrt(size(S,1));
        fill([hz fliplr(hz)], [m+se fliplr(m-se)], cols{w}, 'EdgeColor','none','FaceAlpha',0.25);
        h(w) = plot(hz, m, 'Color', cols{w}, 'LineWidth', lw);
    end
    yl = ylim; plot(roi{r,4}, [1 1]*yl(1), 'Color',[0.55 0.55 0.55], 'LineWidth', 3)
    xlim([1 40]); box off; set(ax,'FontSize',fs,'TickDir','out')
    xlabel('Frequency (Hz)'); ylabel('Periodic Power (Log_{10})','FontWeight','bold'); title(roi{r,2},'FontSize',12,'FontWeight','bold')
    legend(h, winLab, 'Location','east','Box','off','FontSize',fs,'FontWeight','bold')
    text(ax,-0.09,1.1,char('A'+r-1),'Units','normalized','FontSize',11,'FontWeight','bold')
    a = auc{r}; ax = nexttile(tl); hold on
    plot([1 2], a', '-', 'Color', [0.80 0.80 0.80], 'LineWidth', 0.5)
    for w = 1:2
        violinplot(ax, w*ones(size(a,1),1), a(:,w), 'FaceColor', cols{w}, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
        boxchart(ax, w*ones(size(a,1),1), a(:,w), 'Notch','on', 'BoxFaceColor', cols{w}, 'BoxFaceAlpha', 0.6, ...
            'BoxEdgeColor','none', 'MarkerStyle','none', 'WhiskerLineColor','none', 'BoxWidth', 0.5, 'LineWidth', 1.5);
        scatter(w*ones(size(a,1),1), a(:,w), 12, cols{w}, 'filled', 'MarkerFaceAlpha', 0.9)
        plot(w, mean(a(:,w)), 'o', 'MarkerFaceColor', [0.35 0.35 0.35], 'MarkerEdgeColor','none', 'MarkerSize', 5)
    end
    [~,p,~,st] = ttest(a(:,1), a(:,2));
    fprintf('%-12s window 1 vs 2: t(%d) = %.2f, p = %.4g (mean %.3f vs %.3f)\n', roi{r,2}, st.df, st.tstat, p, mean(a(:,1)), mean(a(:,2)));
    xlim([0.4 2.6]); box off; grid on; ylim([min(a(:)) - 0.05*range(a(:)), max(a(:)) + 0.08*range(a(:))])
    set(ax,'XTick',[1 2],'XTickLabel',{'BO','FB'},'FontSize',fs,'TickDir','out')
    if contains(roi{r,2},'Alpha'), bl = 'Alpha'; else, bl = 'Beta'; end
    ylabel(['\Delta ' bl ' AUC (log_{10})'])
    text(ax,-0.3,1.1,char('A'+nR+r-1),'Units','normalized','FontSize',11,'FontWeight','bold')
    axD(r) = ax; %#ok<SAGROW>
end
aa = [auc{1}(:);auc{2}(:)]; yA = [min(aa) - 0.05*range(aa), max(aa) + 0.08*range(aa)]; ylim(axD(1),yA); ylim(axD(2),yA);
if nR == 4
    bb = [auc{3}(:);auc{4}(:)]; yB = [min(bb) - 0.05*range(bb), max(bb) + 0.08*range(bb)]; ylim(axD(3),yB); ylim(axD(4),yB);
end
pv = zeros(1,nR); tv = zeros(1,nR); dz = zeros(1,nR); ci = zeros(nR,2); n = size(Mu,1);
for r = 1:nR
    dd = auc{r}(:,1) - auc{r}(:,2); [~,pv(r),~,st] = ttest(dd); tv(r) = st.tstat;
    dz(r) = mean(dd)/std(dd); se = sqrt(1/n + dz(r)^2/(2*n)); ci(r,:) = dz(r) + [-1.96 1.96]*se;
end
[ps,o] = sort(pv); q = min(1, ps .* nR ./ (1:nR)); for k = nR-1:-1:1, q(k) = min(q(k), q(k+1)); end; pBH = zeros(1,nR); pBH(o) = q;
for r = 1:nR
    fprintf('%-12s t(%d) = %.2f, p = %.3g, p_BH = %.3g, d_z = %.2f [%.2f, %.2f]\n', roi{r,2}, n-1, tv(r), pv(r), pBH(r), dz(r), ci(r,1), ci(r,2));
end
for r = 1:nR
    ax = axD(r); yl = ylim(ax); h = range(yl); yb = yl(2) + 0.04*h;
    plot(ax, [1 1 2 2], yb - [0.03 0 0 0.03]*h, 'k-', 'LineWidth', 0.8, 'HandleVisibility','off')
    text(ax, 1.5, yb + 0.02*h, ['p ' pstr(pv(r))], 'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',fs)
    ylim(ax, [yl(1), yl(2) + 0.16*h])
end
out = fullfile(FD,'Fig4_eNeuro');
exportgraphics(f,[out '.png'],'Resolution',300); exportgraphics(f,[out '.tif'],'Resolution',300); print(f,[out '.svg'],'-dsvg','-vector');
fprintf('Fig. 4 written to %s (n = %d)\n', FD, size(Mu,1));

function s = pstr(p)
if p < .001, s = '< .001'; else, s = ['= ' regexprep(sprintf('%.3f',p),'^0','')]; end
end
