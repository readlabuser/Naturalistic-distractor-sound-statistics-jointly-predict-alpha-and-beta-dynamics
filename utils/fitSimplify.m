function mdl = fitSimplify(tbl, fixedPart, reTerms, varargin)
% Fits a (G)LME with the given random-effects terms, then simplifies it in a fixed order
% (Bates et al. 2015; Barr et al. 2013; Matuschek et al. 2017): the term with the smallest
% SD is dropped while a likelihood-ratio test allows it (p > 0.2).
%   mdl = fitSimplify(tbl, 'y ~ Digit + x', {'(1 | ID)','(x - 1 | ID)','(1 | Trial)'})
% Default family: binomial, logit link, Laplace.
% Default family: binomial, logit link, Laplace.

opts = {'Distribution','binomial','Link','logit','FitMethod','Laplace'};
if ~isempty(varargin)
    opts = varargin;
    if ~any(strcmpi(opts(1:2:end), 'FitMethod')), opts = [opts {'FitMethod','Laplace'}]; end
end
alphaLRT = 0.2;

mdl = bestFit(tbl, fixedPart, reTerms, opts);
while numel(reTerms) > 1
    sd = termSD(mdl);
    for i = 1:numel(reTerms), fprintf('   %-24s max SD = %.4g\n', reTerms{i}, sd(i)); end
    [~, i] = min(sd);
    cand = reTerms; cand(i) = [];
    mRed = bestFit(tbl, fixedPart, cand, opts);
    lr = 2*(mdl.LogLikelihood - mRed.LogLikelihood); lr = max(lr, 0);
    p = 1 - chi2cdf(lr, 1);
    fprintf('   LRT for dropping %s: chi2(1) = %.3f, p = %.3g -> %s\n', reTerms{i}, lr, p, ...
        ifelse(p > alphaLRT, 'dropped', 'kept; stop'));
    if p > alphaLRT
        mdl = mRed; reTerms = cand;
    else
        break
    end
end
fprintf('E9 final random effects: %s\n', strjoin(reTerms, ' + '));
end

function best = bestFit(tbl, fixedPart, reTerms, opts)
f = sprintf('%s + %s', fixedPart, strjoin(reTerms, ' + '));
fprintf('E9 fit: %s\n', f);
tries = {{}, {'Optimizer','fminunc'}, {'StartMethod','random'}};
best = []; ll = -Inf;
for k = 1:numel(tries)
    try
        lastwarn('');
        m = fitglme(tbl, f, opts{:}, tries{k}{:});
        [w, wid] = lastwarn;
        fprintf('   start %d: logLik = %.3f%s\n', k, m.LogLikelihood, ifelse(isempty(w), '', [' (warning ' wid ')']));
        if m.LogLikelihood > ll + 1e-6, best = m; ll = m.LogLikelihood; end
    catch ME
        fprintf('   start %d failed: %s\n', k, ME.message);
    end
end
if isempty(best), error('fitSimplify:noFit', 'no start converged for: %s', f); end
end

function sd = termSD(m)
psi = covarianceParameters(m);
sd  = cellfun(@(P) max(sqrt(max(diag(P),0))), psi);
end

function out = ifelse(c, a, b)
if c, out = a; else, out = b; end
end
