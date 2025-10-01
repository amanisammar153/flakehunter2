function files = listImages(folder, varargin)
%LISTIMAGES  Return full paths of image files in folder with natural sorting.
% 
%   files = detector.listImages(folder)
%   files = detector.listImages(folder, 'Pattern', {'*.png','*.jpg'}, 'Recursive', true)
%
% Name–Value pairs:
%   'Pattern'       : char | string | cellstr of filename patterns
%                     Default = {'*.png','*.jpg','*.jpeg','*.tif','*.tiff','*.bmp'}
%   'Recursive'     : logical (default = false). If true, search subfolders.
%   'Unique'        : logical (default = true). Remove duplicate paths.
%   'IncludeHidden' : logical (default = false). If false, skip names starting with '.'.
%
% Output:
%   files : cellstr of absolute file paths in natural (human) order.
%
% Notes:
% - Uses detector.natsortfiles for deterministic ordering with numeric parts.
% - Keeps only files (not folders) that match any of the patterns.
%
% See also: detector.natsortfiles, dir
%

ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('Pattern', {'*.png','*.jpg','*.jpeg','*.tif','*.tiff','*.bmp'}, ...
    @(p) ischar(p)||isstring(p)||iscellstr(p));
ip.addParameter('Recursive', false, @(b) islogical(b)||isscalar(b));
ip.addParameter('Unique', true, @(b) islogical(b)||isscalar(b));
ip.addParameter('IncludeHidden', false, @(b) islogical(b)||isscalar(b));
ip.parse(varargin{:});
opt = ip.Results;

% normalize patterns
if ischar(opt.Pattern) || isstring(opt.Pattern)
    pats = cellstr(opt.Pattern);
else
    pats = opt.Pattern;
end
pats = pats(:).';
if isempty(pats)
    pats = {'*.*'};
end

L = [];
for i = 1:numel(pats)
    pat = pats{i};
    if opt.Recursive
        D = dir(fullfile(folder, '**', pat));
    else
        D = dir(fullfile(folder, pat));
    end
    if isempty(D), continue; end
    % keep only files
    D = D(~[D.isdir]);
    if ~opt.IncludeHidden
        D = D(arrayfun(@(s) ~(~isempty(s.name) && s.name(1)=='.'), D));
    end
    L = [L; D]; %#ok<AGROW>
end

% make full paths
files = fullfile({L.folder}, {L.name});

% unique
if opt.Unique
    files = unique(files, 'stable');
end

% natural sort
if ~isempty(files)
    files = detector.natsortfiles(files);
end

% ensure cellstr output
if isstring(files)
    files = cellstr(files);
end
end
