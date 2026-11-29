function f = keepIncluded(f, root)
% Keeps the files of included subjects (sorted final/ list minus Exclude.mat).
%   f : dir() struct or cellstr of file names containing the subject ID
if nargin < 2 || isempty(root), root = pwd; end
fin = dir(fullfile(root,'preprocessed2','final','sub_*.mat')); fin = sort({fin.name});
E = load(fullfile(root,'preprocessed2','Exclude.mat'),'exclude');
inc = erase(fin(setdiff(1:numel(fin), E.exclude)), '.mat');
if isstruct(f), nm = {f.name}; else, nm = cellstr(f); end
id = regexp(nm, 'sub_\d+', 'match', 'once');
keep = ismember(id, inc);
if any(~keep), fprintf('keepIncluded: ignoring %d file(s) of excluded subjects: %s\n', sum(~keep), strjoin(nm(~keep), ', ')); end
missing = setdiff(inc, id);
if ~isempty(missing), fprintf('keepIncluded: no file for %d included subject(s): %s\n', numel(missing), strjoin(missing, ', ')); end
f = f(keep);
end
