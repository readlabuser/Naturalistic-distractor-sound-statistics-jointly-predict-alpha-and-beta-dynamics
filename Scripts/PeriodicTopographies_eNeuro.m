%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Laila Almotwaly 11/29/2026

clear; clc
root = pwd;
main = pwd;
assert(exist('topoplot','file') == 2, 'topoplot not found: add EEGLAB to the path');

P = fullfile(root,'preprocessed2');
S = load(fullfile(P,'AlphaBetaFOOOF_eNeuro.mat'),'hz','Mu','apPar');
C = load(fullfile(P,'AlphaBetaFOOOFclusters_eNeuro.mat'),'clusters');
L = load(fullfile(main,'Chanlocs.mat'),'chanlocs'); chanlocs = L.chanlocs;

aMask = S.hz >= 7 & S.hz <= 13; bMask = S.hz >= 15 & S.hz <= 25;
alphaW = squeeze(sum(S.Mu(:,:,:,aMask),4));
betaW  = squeeze(sum(S.Mu(:,:,:,bMask),4));
expW   = abs(squeeze(S.apPar(:,:,:,end)));
zrow = @(m) (m - mean(m,2)) ./ std(m,0,2);
maps = {zrow(squeeze(mean(alphaW,1,'omitnan'))), zrow(squeeze(mean(betaW,1,'omitnan'))), squeeze(mean(expW,1,'omitnan'))};
roi  = {C.clusters(1).alpha, C.clusters(1).beta, []};
assert(numel(chanlocs) == size(maps{1},2), 'S07b: %d channel locations, %d channels in the maps', numel(chanlocs), size(maps{1},2));

cols  = {'Alpha Periodic','Beta Periodic','Aperiodic Exponent'};
wins  = {sprintf('Background Only\n(0-700 ms)'), sprintf('Foreground-Background\n(700-3000 ms)')};
units = {'Periodic power (z)','Periodic power (z)','Exponent'};
lets  = 'ABCDEF';

f = figure('Color','w','Units','centimeters','Position',[2 2 28 18]);
colormap(f, jet(256));
colX = [0.04 0.37 0.70]; rowY = [0.50 0.04]; W = 0.21; H = 0.34;
for c = 1:3
    lim = [min(maps{c}(:)) max(maps{c}(:))];
    if c < 3, lim = [-1 1] * max(abs(lim)); end
    lim = [floor(lim(1)*10) ceil(lim(2)*10)]/10;
    for w = 1:2
        ax = axes(f, 'Position', [colX(c) rowY(w) W H]);
        topoplot(maps{c}(w,:), chanlocs, 'electrodes','on', 'plotrad',0.65, 'maplimits',lim);
        if ~isempty(roi{c})
            hold on
            topoplot([], chanlocs, 'style','blank', 'plotrad',0.65, 'plotchans',roi{c}, 'emarkersize',14, 'interplimits','head');
        end
        clim(ax, lim);
        title(sprintf('%s\n%s', cols{c}, wins{w}), 'FontSize',11, 'FontWeight','bold');
        annotation(f, 'textbox', [colX(c)-0.035 rowY(w)+H+0.075 0.03 0.04], 'String', lets((w-1)*3 + c), ...
                   'FontSize',16, 'FontWeight','bold', 'EdgeColor','none', 'VerticalAlignment','bottom');
        if w == 1
            cb = colorbar(ax, 'Position',[colX(c)+W+0.01, 0.30, 0.011, 0.40]);
            cb.Label.String = units{c}; cb.FontSize = 9;
        end
    end
end

if ~exist(fullfile(root,'figures'),'dir'), mkdir(fullfile(root,'figures')); end
out = fullfile(root,'figures','Fig3_eNeuro');
exportgraphics(f, [out '.png'], 'Resolution',300);
exportgraphics(f, [out '.pdf'], 'ContentType','vector');
exportgraphics(f, [out '.tif'], 'Resolution',300);
print(f, [out '.svg'], '-dsvg', '-vector');
fprintf('Fig. 3 written: %s.png/.pdf\n', out);
fprintf('Colour limits: alpha [%.2f %.2f], beta [%.2f %.2f], exponent [%.2f %.2f]\n', ...
        min(maps{1}(:)), max(maps{1}(:)), min(maps{2}(:)), max(maps{2}(:)), min(maps{3}(:)), max(maps{3}(:)));
