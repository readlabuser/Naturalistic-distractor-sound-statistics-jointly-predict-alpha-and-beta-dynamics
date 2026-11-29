%% Part of code created for Manuscript titled:
% "Naturalistic distractor sound statistics jointly shape alpha and beta dynamics, evoked response potentials, and speech-in-noise task performance"
% Tylor J Harlow, Laila Almotwaly, Akshat Viswanath, James Chrobak, Heather L. Read
%
% Written Laila Almotwaly 11/29/2026

clear; clc
base2 = './preprocessed2/';
f = dir(fullfile(base2,'final','sub_*.mat')); names = sort({f.name});
load(fullfile(base2,'Exclude.mat'))
IDs = erase(names(setdiff(1:numel(names), exclude)), '.mat');
outDir = fullfile(base2,'TRFnull'); if ~exist(outDir,'dir'), mkdir(outDir); end
nPerm = 1000;
fsD = 200; lagMin = -250; lagMax = 500;

for s = 1:numel(IDs)
    ID = IDs{s}; of = fullfile(outDir, [ID '.mat']);
    t0 = tic;
    L = load(fullfile(base2,'postGEIG',[ID '.mat']), 'stackDs','eegDs','statsStack','lambdas');
    [~, iL] = max(mean(L.statsStack.r, [1 3])); lam = L.lambdas(iL);
    rObs = squeeze(mean(L.statsStack.r(:,iL,:), 1));
    obs  = mean(rObs);
    stim = L.stackDs; eeg = L.eegDs; nTr = numel(stim);
    null = nan(nPerm, 1);
    parfor p = 1:nPerm
        rs = RandStream('Threefry', 'Seed', 1e6*s + p);
        perm = randperm(rs, nTr);
        sP = cell(1, nTr); eP = cell(1, nTr);
        for i = 1:nTr
            e = eeg{perm(i)}; x = stim{i}; n = min(size(e,1), size(x,1));
            e = e(1:n,:);
            sh = randi(rs, [round(0.1*n) round(0.9*n)]);
            eP{i} = circshift(e, sh, 1); sP{i} = x(1:n,:);
        end
        st = mTRFcrossval(sP, eP, fsD, 1, lagMin, lagMax, lam, 'zeropad', 1, 'verbose', 0);
        null(p) = mean(st.r, 'all');
    end
    pSub = (sum(null >= obs) + 1) / (nPerm + 1);
    save(of, 'ID', 'lam', 'obs', 'rObs', 'null', 'pSub', 'nPerm');
    fprintf('%s: lambda %.3g, observed r = %.4f, null mean %.4f (95th %.4f), p = %.4g (%.1f min)\n', ...
        ID, lam, obs, mean(null), prctile(null, 95), pSub, toc(t0)/60);
end

done = cellfun(@(id) exist(fullfile(outDir,[id '.mat']), 'file') == 2, IDs);
if all(done)
    S = cellfun(@(id) load(fullfile(outDir,[id '.mat'])), IDs);
    obs = [S.obs]'; nullMean = arrayfun(@(x) mean(x.null), S)'; pSub = [S.pSub]';
    [~, pT, ~, stT] = ttest(obs, nullMean);
    T = table(string(IDs(:)), [S.lam]', obs, nullMean, pSub, ...
        'VariableNames', {'ID','lambda','r_observed','r_null_mean','p_subject'});
    writetable(T, fullfile(base2,'TRFnull_summary.csv'));
    grp = struct('n', numel(obs), 'r_mean', mean(obs), 'r_sem', std(obs)/sqrt(numel(obs)), ...
        'null_mean', mean(nullMean), 't', stT.tstat, 'df', stT.df, 'p', pT);
    save(fullfile(base2,'TRFnull_summary.mat'), 'T', 'grp');
    fprintf('\nmTRF LOOCV r (observed): %.4f +- %.4f (SEM), n = %d   [manuscript: 0.0688 +- 0.0045]\n', ...
        grp.r_mean, grp.r_sem, grp.n);
    fprintf('Null mean %.4f; paired t(%d) = %.3f, p = %.3g; subjects with p < .05: %d of %d\n', ...
        grp.null_mean, grp.df, grp.t, grp.p, sum(pSub < .05), numel(pSub));
elseif ~all(done)
    fprintf('%d of %d subjects done; summary waits for the rest.\n', sum(done), numel(done));
end
