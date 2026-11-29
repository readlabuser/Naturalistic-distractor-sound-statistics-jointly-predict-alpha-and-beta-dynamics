%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Laila Almotwaly 11/29/2026

clear; clc
root = pwd;
main = pwd;
P = fullfile(root,'preprocessed2'); FD = fullfile(root,'figures'); if ~exist(FD,'dir'), mkdir(FD); end
Lc = load(fullfile(main,'Chanlocs.mat'),'chanlocs'); chanlocs = Lc.chanlocs; lab = {chanlocs.labels};

files = dir(fullfile(P,'postGEIG','sub_*.mat')); IDs = erase({files.name},'.mat');
nS = numel(IDs); fprintf('%d participants in postGEIG\n', nS);
for s = 1:nS
    L = load(fullfile(P,'postGEIG',[IDs{s} '.mat']),'mdl','statsStack','lambdas','lambdaStack');
    if s == 1, t = L.mdl.t; bT = nan(nS,numel(t),size(L.mdl.w,3)); fT = bT; rObs = nan(nS,1); end
    bT(s,:,:) = L.mdl.w(1,:,:); fT(s,:,:) = L.mdl.w(2,:,:);
    if isfield(L,'statsStack') && isfield(L.statsStack,'r')
        lb = L.lambdaStack; if numel(lb) > 1, lb = lb(find(lb > 0,1,'first')); end
        [~,iL] = min(abs(L.lambdas - lb)); rb = squeeze(L.statsStack.r(:,iL,:)); rObs(s) = mean(rb(:),'omitnan');
    end
end
nullDir = fullfile(P,'TRFnull'); haveNull = exist(nullDir,'dir') && ~isempty(dir(fullfile(nullDir,'sub_*.mat')));

blue = [0.00 0.45 0.74]; red = [0.70 0.08 0.18]; fs = 8; grey = [0.6 0.6 0.6];
f = figure('Color','w','Units','centimeters','Position',[2 2 18 22]);
let = @(ax,L,x,y) text(ax,x,y,L,'Units','normalized','FontSize',11,'FontWeight','bold');
chA = {'C1','FC2','CP5'}; tms = t(:)'; axA = gobjects(3,1);
for k = 1:3
    c = find(strcmpi(lab, chA{k}), 1);
    ax = axes('Position',[0.09 0.835-0.125*(k-1) 0.38 0.095]); hold on; axA(k) = ax;
    for g = 1:2
        W = bT; col = blue; if g == 2, W = fT; col = red; end
        m = mean(W(:,:,c),1); se = std(W(:,:,c),0,1)/sqrt(nS);
        fill([tms fliplr(tms)], [m+se fliplr(m-se)], col, 'EdgeColor','none','FaceAlpha',0.25);
        h(g) = plot(tms, m, 'Color', col, 'LineWidth', 1.4); %#ok<SAGROW>
    end
    yline(0,':','Color',grey); xline(0,':','Color',grey); box off; xlim([-200 500])
    set(ax,'FontSize',fs,'TickDir','out'); text(ax,0.02,0.95,chA{k},'Units','normalized','FontSize',fs,'VerticalAlignment','top')
    if k < 3, set(ax,'XTickLabel',[]); else, xlabel('Time (ms)'); end
    if k == 2, ylabel('Magnitude (a.u.)'); end
    if k == 1, legend(h,{'Background','Foreground'},'Box','off','FontSize',fs-1,'Location','northeast'); let(ax,'A',-0.2,1.12); end
end
linkaxes(axA,'y');
% B: LOOCV r
ax = axes('Position',[0.62 0.75 0.34 0.18]); hold on
histogram(rObs, 12, 'Normalization','pdf', 'FaceColor',[0.55 0.45 0.85], 'EdgeColor','none', 'FaceAlpha',0.55);
xline(mean(rObs,'omitnan'),'--','Color',[0.1 0.2 0.5],'LineWidth',1.2);
if haveNull
    nl = []; for s = 1:nS, q = fullfile(nullDir,[IDs{s} '.mat']); if exist(q,'file'), N = load(q,'null'); nl = [nl; N.null(:)]; end, end %#ok<AGROW>
    histogram(nl, 40, 'Normalization','pdf', 'FaceColor',[0.6 0.6 0.6], 'EdgeColor','none', 'FaceAlpha',0.5);
    lg = legend({'Observed','Observed mean','Null'},'Box','off','FontSize',fs-1); lg.Position = [0.70 0.855 0.11 0.06];
end
xlabel('LOOCV correlation (r)'); ylabel('Density'); box off; set(ax,'FontSize',fs,'TickDir','out')
title(sprintf('Prediction accuracy (mean r = %.3f)', mean(rObs,'omitnan')),'FontWeight','normal','FontSize',fs+1)
let(ax,'B',-0.22,1.12)
tw = tms >= 0 & tms <= 500; isc = zeros(2,size(bT,3));
for g = 1:2
    W = bT; if g == 2, W = fT; end
    for c = 1:size(W,3)
        r2 = nan(nS,1);
        for s = 1:nS
            o = setdiff(1:nS,s); a = W(s,tw,c); b = mean(W(o,tw,c),1);
            r2(s) = corr(a(:), b(:))^2;
        end
        isc(g,c) = mean(r2,'omitnan');
    end
end
ttl = {'Background','Foreground'};
for g = 1:2
    ax = axes('Position',[0.585+0.17*(g-1) 0.50 0.16 0.16]);
    topoplot(isc(g,:), chanlocs, 'electrodes','on','plotrad',0.65,'emarkersize',2); clim([0 max(isc(:))]); colormap(ax, parula)
    title(ttl{g},'FontWeight','normal','FontSize',fs)
    if g == 1, let(ax,'C',-0.35,1.25); text(ax,1.05,1.32,'Inter-subject consistency (R^2, 0-500 ms)','Units','normalized','FontSize',fs+1,'HorizontalAlignment','center'); end
    if g == 2, cb = colorbar(ax,'Position',[0.925 0.52 0.012 0.12]); cb.FontSize = fs-1; cb.Label.String = 'R^2'; set(ax,'Position',[0.585+0.17 0.50 0.16 0.16]); end
end
lat = [80 160 240]; [~,iT] = arrayfun(@(x) min(abs(tms - x)), lat);
mapsB = squeeze(mean(bT(:,iT,:),1)); mapsF = squeeze(mean(fT(:,iT,:),1));
lim = max(abs([mapsB(:); mapsF(:)]));
for g = 1:2
    M = mapsB; if g == 2, M = mapsF; end
    y0 = 0.235 - 0.215*(g-1);
    for k = 1:3
        pos = [0.08+0.27*(k-1) y0 0.21 0.17];
        ax = axes('Position',pos);
        topoplot(M(k,:), chanlocs, 'electrodes','on','plotrad',0.65,'emarkersize',2); clim([-lim lim]); colormap(ax, jet)
        title(sprintf('%d ms', lat(k)),'FontWeight','normal','FontSize',fs)
        if k == 1, let(ax,char('D'+g-1),-0.3,1.22); text(ax,-0.05,1.22,sprintf('%s mTRF', ttl{g}),'Units','normalized','FontSize',fs+1); end
        axDE(g,k) = ax; %#ok<SAGROW>
    end
end
for ax = axDE(:)', colormap(ax, jet); clim(ax, [-lim lim]); end
cb = colorbar(axDE(1,3),'Position',[0.90 0.06 0.012 0.33]); cb.FontSize = fs-1; cb.Label.String = 'Magnitude (a.u.), D and E';
set(axDE(1,3),'Position',[0.08+0.27*2 0.235 0.21 0.17]);
if haveNull
    ob = nan(nS,1); nm = nan(nS,1); ps = nan(nS,1);
    for s = 1:nS
        q = fullfile(nullDir,[IDs{s} '.mat']); if ~exist(q,'file'), continue, end
        N = load(q,'obs','null','pSub'); ob(s) = mean(N.obs(:),'omitnan'); nm(s) = mean(N.null(:),'omitnan'); ps(s) = N.pSub;
    end
    [~,pT,~,stT] = ttest(ob, nm);
    fprintf('LOOCV r = %.4f (SEM %.4f) vs null %.4f: paired t(%d) = %.2f, p = %.3g; %d of %d participants p < .05\n', ...
        mean(ob,'omitnan'), std(ob,'omitnan')/sqrt(sum(~isnan(ob))), mean(nm,'omitnan'), stT.df, stT.tstat, pT, sum(ps < .05), sum(~isnan(ps)));
end
for spec = {{'C1',70},{'FC2',160},{'C1',80},{'FC2',80},{'C1',160},{'FC2',160}}
    c = find(strcmpi(lab, spec{1}{1}),1); [~,it] = min(abs(tms - spec{1}{2}));
    [~,pp,~,st] = ttest(fT(:,it,c), bT(:,it,c));
    fprintf('%s %d ms, foreground vs background: t(%d) = %.2f, p = %.3g\n', spec{1}{1}, round(tms(it)), st.df, st.tstat, pp);
end
out = fullfile(FD,'Fig6_eNeuro');
exportgraphics(f,[out '.png'],'Resolution',300); exportgraphics(f,[out '.tif'],'Resolution',300); print(f,[out '.svg'],'-dsvg','-vector');
fprintf('Fig. 6 written (n = %d, mean LOOCV r = %.3f, shared topo limit = %.3f, null %s)\n', nS, mean(rObs,'omitnan'), lim, string(haveNull));
