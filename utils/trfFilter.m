function w = trfFilter(trfGED, ID, base2)
% A subject's TRF-GED spatial filter in microvolt units.
% The TRFs are fitted on z-scored channels, so the filter is divided by each channel's SD.
%   trfGED : the subject's element of GEDbyTRF_eNeuro.mat's trfGED
%   ID     : subject ID, base2: preprocessed folder (reads TRFscale/<ID>.mat)
f = fullfile(base2, 'TRFscale', [strtrim(ID) '.mat']);
assert(exist(f, 'file') == 2, 'trfFilter: %s missing -- run GetTRFs_eNeuro.m first', f);
S = load(f, 'sdE');
w = trfGED.V(:,1) ./ S.sdE(:);
end
