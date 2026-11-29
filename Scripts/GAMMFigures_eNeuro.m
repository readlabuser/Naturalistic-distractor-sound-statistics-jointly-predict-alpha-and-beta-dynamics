%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Laila Almotwaly 11/29/2026

clear; clc
root = pwd;
main = pwd;
P = fullfile(root,'preprocessed2'); RX = fullfile(P,'R_exports'); FD = fullfile(root,'figures');
if ~exist(FD,'dir'), mkdir(FD); end
red = [0.70 0.08 0.18]; blue = [0.00 0.45 0.74]; grey = [0.45 0.45 0.45];
tMax = 0.415;

D = load(fullfile(P,'DistancesDigit_eNeuro.mat'),'m','v');
Bm = load(fullfile(P,'BehaviourModel_eNeuro.mat'));
cf = @(n) Bm.Estimate(strcmp(Bm.Name,n)); se = @(n) Bm.SE(strcmp(Bm.Name,n));
zsi = (-D.v(:) - Bm.muInvar)/Bm.sdInvar; zcs = (D.m(:) - Bm.muMdist)/Bm.sdMdist;
b0 = cf('(Intercept)') + cf('Invar')*Bm.muInvar + cf('Mdist')*Bm.muMdist; bD = cf('Digit');
bSI = cf('Invar')*Bm.sdInvar; seSI = se('Invar')*Bm.sdInvar;
bCS = cf('Mdist')*Bm.sdMdist; seCS = se('Mdist')*Bm.sdMdist;
f2 = figure('Color','w','Units','centimeters','Position',[2 2 12 9]); hold on
curves = {zsi, bSI, seSI, blue, 'Stationarity Index'; zcs, bCS, seCS, red, 'Cosine Similarity'};
h = gobjects(2,1);
for k = 1:2
    x = linspace(min(curves{k,1}), max(curves{k,1}), 200);
    eta = b0 + 2*bD + curves{k,2}*x; half = 1.96*curves{k,3}*abs(x);
    lo = 1./(1+exp(-(eta-half))); hi = 1./(1+exp(-(eta+half))); p = 1./(1+exp(-eta));
    fill([x fliplr(x)], [lo fliplr(hi)], curves{k,4}, 'EdgeColor','none', 'FaceAlpha',0.3);
    h(k) = plot(x, p, 'Color', curves{k,4}, 'LineWidth', 2.5);
end
ylim([0.90 1.00]); xlim([-6 2]); grid on; box off
xlabel('Acoustical Statistics (z-score)'); ylabel('Proportion Correct')
legend(h, curves(:,5), 'Location','southeast'); set(gca,'FontSize',12)
text(-0.12, 1.04, 'B', 'Units','normalized', 'FontSize',18, 'FontWeight','bold')

C = readtable(fullfile(RX,'AlphaBeta_Stat_effect_curves_long.csv'));
B = readtable(fullfile(RX,'AlphaBeta_beta_simultaneous_bands.csv'));
W = readtable(fullfile(RX,'AlphaBeta_itemperm_windows.csv'), 'TreatAsMissing','NA');
specF = fullfile(P,'SpectrogramsGroup_eNeuro.mat'); haveSpec = exist(specF,'file') == 2;
if haveSpec, Sg = load(specF); frex = linspace(Sg.frange(1), Sg.frange(2), Sg.nsteps); end
bands = {'AlphaL','Left Alpha',red,'AlphaLSpec'; 'AlphaR','Right Alpha',red,'AlphaRSpec'; 'Beta','Central Beta',blue,'BetaSpec'};
nR = size(bands,1);
isA = startsWith(B.Band,'Alpha') & ismember(B.Band,bands(:,1)); isB = startsWith(B.Band,'Beta') & ismember(B.Band,bands(:,1));
yBa = padlim([B.lower(isA); B.upper(isA)]); yBb = padlim([B.lower(isB); B.upper(isB)]);
f5 = figure('Color','w','Units','centimeters','Position',[2 2 30 10*nR]);
lets = 'ABCDEFGH';
for r = 1:nR
    bd = bands{r,1}; col = bands{r,3};
    ax = subplot(nR,2,(r-1)*2+1);
    if haveSpec
        S = Sg.(bands{r,4});
        lin = 10.^(S/10); bI = Sg.t > -0.25 & Sg.t < 0;
        S = 10*log10(lin ./ mean(lin(:,:,bI),3));
        contourf(Sg.t, frex, squeeze(mean(S,1)), 30, 'LineColor','none'); colormap(ax, jet); cb = colorbar; cb.Label.String = 'Power change (dB)';
        hold on; plot([0 0], [frex(1) frex(end)], '--', 'Color',[0.5 0.5 0.5], 'LineWidth',2)
        xlabel('Time (s)'); ylabel('Frequency (Hz)')
    else
        axis off; text(0.5,0.5,'spectrogram: SpectrogramsGroup\_eNeuro.mat pending','HorizontalAlignment','center')
    end
    title(bands{r,2}); text(-0.12,1.06,lets((r-1)*2+1),'Units','normalized','FontSize',18,'FontWeight','bold')
    pos = subplot(nR,2,(r-1)*2+2); p0 = pos.Position; delete(pos);
    a1 = axes('Position',[p0(1) p0(2)+p0(4)*0.42 p0(3) p0(4)*0.58]); hold on
    c = C(strcmp(C.Band,bd),:); lv = unique(c.Level); shade = [0.35 0.65 1];
    hh = gobjects(numel(lv),1);
    for k = 1:numel(lv)
        ck = c(c.Level == lv(k),:); cc = 1 - shade(k)*(1-col);
        fill([ck.Time; flipud(ck.Time)], [ck.ci_lo; flipud(ck.ci_hi)], cc, 'EdgeColor','none','FaceAlpha',0.25);
        hh(k) = plot(ck.Time, ck.fit, 'Color', cc, 'LineWidth', 2);
    end
    shade_windows(a1, W(strcmp(W.Band,bd) & strcmp(W.given,'-'),:), tMax)
    plot([0 0], ylim, '--', 'Color',grey); yline(0,'--','Color',grey); xlim([-0.25 0.7]); box off
    ylabel('Power change (\muV^2)'); title(bands{r,2}); set(a1,'XTickLabel',[])
    lg = legend(hh, {'5th pct','50th pct','95th pct'}, 'Location','southwest', 'Box','on'); title(lg, 'Stationarity (SI) percentile')
    text(-0.12,1.06,lets((r-1)*2+2),'Units','normalized','FontSize',18,'FontWeight','bold')
    a2 = axes('Position',[p0(1) p0(2) p0(3) p0(4)*0.32]); hold on
    b = B(strcmp(B.Band,bd),:);
    fill([b.Time; flipud(b.Time)], [b.lower; flipud(b.upper)], grey, 'EdgeColor','none','FaceAlpha',0.4);
    if startsWith(bd,'Alpha'), ylim(a2, yBa); else, ylim(a2, yBb); end; shade_windows(a2, W(strcmp(W.Band,bd) & strcmp(W.given,'-'),:), tMax)
    plot(b.Time, b.beta, 'k', 'LineWidth', 1.5); yline(0,'--','Color',grey); plot([0 0], ylim, '--', 'Color',grey)
    xlim([-0.25 0.7]); box off; xlabel('Time (s)'); ylabel('B(t) (\muV^2)'); title('SI effect (simultaneous 95%)','FontWeight','normal')
end
save_fig(f5, fullfile(FD,'Fig5_eNeuro'));

G = readtable(fullfile(RX,'GED_beta_simultaneous_bands.csv'));
Wg = readtable(fullfile(RX,'GED_itemperm_windows.csv'), 'TreatAsMissing','NA');
L = load(fullfile(P,'GEDbyTRF_eNeuro.mat'),'trfGED'); M = cat(1, L.trfGED(:).map); M = M ./ vecnorm(M,2,2);
Lc = load(fullfile(main,'Chanlocs.mat'),'chanlocs');
fs = 8; joint = 'stationarity + cosine similarity';
f7 = figure('Color','w','Units','centimeters','Position',[2 2 18 16]);
axA = axes('Position',[0.03 0.30 0.26 0.40]);
topoplot(zscore(mean(M,1)), Lc.chanlocs, 'electrodes','on', 'plotrad',0.65, 'emarkersize',2); colormap(axA, jet)
cb = colorbar(axA,'Position',[0.30 0.36 0.012 0.28]); cb.FontSize = fs-1; cb.Label.String = 'z';
set(axA,'Position',[0.03 0.30 0.26 0.40]); title(axA,'Spatial filter (group map)','FontWeight','normal','FontSize',fs+1)
text(axA,-0.05,1.12,'A','Units','normalized','FontSize',11,'FontWeight','bold')
fSI = fullfile(RX,'GED_TRF_curves_SI_joint_long.csv'); haveSI = exist(fSI,'file') == 2;
if haveSI, Tc = readtable(fSI); end
fCS = fullfile(RX,'GED_TRF_curves_CS_long.csv'); haveCS = exist(fCS,'file') == 2;
if haveCS, Tcs = readtable(fCS); end
specs = {'Stat_z', red,  'mTRF Stationarity', 'Stationarity (SI) percentile', 'B', 0.56; ...
         'Dist_z', blue, 'mTRF Cosine Similarity', 'Cosine similarity (CS) percentile', 'C', 0.075};
Gj = G(strcmp(G.Model,joint),:); yG = padlim([Gj.lower; Gj.upper]);
for k = 1:2
    y0 = specs{k,6}; col = specs{k,2};
    ax1 = axes('Position', [0.44 y0+0.16 0.53 0.22]); hold on
    if k == 1, ok = haveSI; if ok, cv = Tc; lvCol = 'Stat_z'; end, else, ok = haveCS; if ok, cv = Tcs; lvCol = 'Dist_z'; end, end
    if ok
        lv = unique(cv.(lvCol)); shade = [0.35 0.65 1]; hh = gobjects(numel(lv),1);
        for j = 1:numel(lv)
            cj = cv(abs(cv.(lvCol) - lv(j)) < 1e-9,:); cc = 1 - shade(j)*(1-col);
            fill([cj.Time; flipud(cj.Time)], [cj.ci_lo; flipud(cj.ci_hi)], cc, 'EdgeColor','none','FaceAlpha',0.25);
            hh(j) = plot(cj.Time, cj.fit, 'Color', cc, 'LineWidth', 1.6);
        end
        lg = legend(hh, {'5th pct','50th pct','95th pct'}, 'Box','on', 'FontSize',fs-1, 'AutoUpdate','off'); title(lg, specs{k,4})
        lg.Position(1:2) = [0.07, y0 + 0.12 + 0.12*(k == 1)];
    else
        text(0.5,0.5,'joint-model curves pending (R02b rerun)','Units','normalized','HorizontalAlignment','center')
    end
    xline(0,'--','Color',grey); yline(0,'--','Color',grey); xlim([-0.25 0.7]); box off; grid on
    set(ax1,'FontSize',fs,'TickDir','out','XTickLabel',[]); ylabel('mTRF (a.u.)'); title(specs{k,3},'FontWeight','normal','FontSize',fs+1)
    text(ax1,-0.12,1.12,specs{k,5},'Units','normalized','FontSize',11,'FontWeight','bold')
    ax = axes('Position', [0.44 y0 0.53 0.12]); hold on
    g = Gj(strcmp(Gj.Var,specs{k,1}),:);
    fill([g.Time; flipud(g.Time)], [g.lower; flipud(g.upper)], col, 'EdgeColor','none','FaceAlpha',0.25);
    ylim(ax, yG); shade_windows(ax, Wg(strcmp(Wg.Model,joint) & strcmp(Wg.Var,specs{k,1}),:), tMax)
    plot(g.Time, g.beta, 'Color', col, 'LineWidth', 1.4); yline(0,':','Color',grey); xline(0,':','Color',grey)
    xlim([-0.25 0.7]); box off; set(ax,'FontSize',fs,'TickDir','out')
    ylabel('\beta(t) per SD','FontSize',fs-1); if k == 2, xlabel('Time after digit onset (s)'); end
end
save_fig(f7, fullfile(FD,'Fig7_eNeuro'));
fprintf('Figs 2B, 5, 7 written to %s (spectrograms %s)\n', FD, string(haveSpec));

function shade_windows(ax, Wt, tMax)
drawnow; yl = ylim(ax);
hs = patch(ax, [0 tMax tMax 0], [yl(1) yl(1) yl(2) yl(2)], [0.94 0.94 0.94], 'EdgeColor','none');
for i = 1:height(Wt)
    if ~isnan(Wt.from(i)) && Wt.p_uncorrected(i) < .05
        hs(end+1) = patch(ax, [Wt.from(i) Wt.to(i) Wt.to(i) Wt.from(i)], [yl(1) yl(1) yl(2) yl(2)], [0.84 0.84 0.84], 'EdgeColor','none'); %#ok<AGROW>
    end
end
ylim(ax, yl); if numel(hs) > 1, uistack(hs(2:end), 'bottom'); end; uistack(hs(1), 'bottom')
end

function yl = padlim(v)
v = v(isfinite(v)); yl = [min(v) max(v)]; yl = yl + [-1 1]*0.08*diff(yl);
end

function save_fig(f, out)
exportgraphics(f, [out '.png'], 'Resolution',300);
exportgraphics(f, [out '.tif'], 'Resolution',300);
print(f, [out '.svg'], '-dsvg', '-vector');
end
