%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Laila Almotwaly 11/29/2026

clear; clc
root = pwd;
P = fullfile(root,'preprocessed2'); FD = fullfile(root,'figures'); if ~exist(FD,'dir'), mkdir(FD); end
D = load(fullfile(P,'DistancesDigit_eNeuro.mat'),'m','v','type');
labels = {'Babble','Factory','Fire','Freeway','Water','WN'};
u = unique(D.type);
dg = 1:3;
stat = zeros(numel(dg)*sum(D.type == u(1)), numel(u));
for s = 1:numel(u)
    vs = D.v(D.type == u(s), dg);
    stat(:,s) = vs(:);
    fprintf('%-8s SI %.2f (SD %.2f), n = %d digit windows\n', labels{s}, mean(-vs(:)), std(-vs(:)), numel(vs));
end

f = figure('Color','w','Units','centimeters','Position',[2 2 10.85 8.83]);
fn = 'Arial';
x = -4.5:0.01:4.5;
fit = zeros(numel(u), numel(x));
for s = 1:numel(u)
    pd = fitdist(stat(:,s),'kernel');
    fit(s,:) = pdf(pd,x);
end
Y = fit ./ sum(fit,2);
ax = axes(f); hold(ax,'on'); co = ax.ColorOrder; nc = size(co,1);
dx = mean(diff(x)); edges = -4.5:0.15:4.5; centers = edges(1:end-1) + diff(edges)/2;
for s = 1:numel(u)
    H = histcounts(-stat(:,s), edges, 'Normalization','pdf') * dx;
    bar(ax, centers, sqrt(H), 1.0, 'FaceColor', co(mod(s-1,nc)+1,:), 'FaceAlpha', 0.20, 'EdgeColor','none', 'HandleVisibility','off');
end
for s = 1:numel(u)
    plot(ax, -x, sqrt(Y(s,:)), 'LineWidth', 2, 'Color', co(mod(s-1,nc)+1,:), 'HandleVisibility','off');
end
lg = gobjects(numel(u),1);
for s = 1:numel(u), lg(s) = patch(ax, NaN, NaN, co(mod(s-1,nc)+1,:), 'EdgeColor','none'); end
nice = [0 0.005 0.01 0.02 0.05 0.1];
set(ax, 'YTick', sqrt(nice), 'YTickLabel', [{'0'} compose('%.3f', nice(2:end))]);
ylim(ax,[0 sqrt(0.1)]); xlim(ax,[-4.5 1.5]); set(ax,'XTick',[-4.5 -3.5 -2.5 -1.5 -0.5 0 0.5 1.5],'XTickLabelRotation',0)
grid(ax,'on'); ax.GridAlpha = 0.15; box(ax,'off'); set(ax,'FontName',fn,'FontSize',12,'TickDir','in','LineWidth',1)
ylabel(ax,'Probability density'); xlabel(ax,'Stationarity (z-score)')
names = labels; names{strcmp(names,'WN')} = 'White Noise';
legend(lg, names, 'Location','northwest','FontName',fn,'FontSize',10.5,'Box','on','LineWidth',1.2);
[pb,ib] = max(Y(1,:)); text(ax, -x(ib), sqrt(pb) + 0.012, 'Babble', 'HorizontalAlignment','center','VerticalAlignment','bottom','FontName',fn,'FontSize',13);
text(ax, -mean(stat(:,end)), sqrt(0.1), {'White','Noise'}, 'HorizontalAlignment','center','VerticalAlignment','bottom','FontName',fn,'FontSize',13);
text(ax, -0.25, 1.17, 'A', 'Units','normalized', 'FontName',fn,'FontSize',18, 'FontWeight','bold')
ax.Position = [0.20 0.15 0.76 0.67];

out = fullfile(FD,'Fig2A_eNeuro');
exportgraphics(f,[out '.png'],'Resolution',300); exportgraphics(f,[out '.tif'],'Resolution',300); print(f,[out '.svg'],'-dsvg','-vector');
fprintf('Fig. 2A written to %s\n', FD);
