function out = exportFlakes(outJsonPath, flakesTable, meta, varargin)
% DETECTOR.EXPORTFLAKES  Persist per-image detections to a JSON file.
%
%   out = detector.exportFlakes(outJsonPath, flakesTable, meta, ...
%           'ImageSize', [], 'RoundDigits', 3, 'Pretty', true)
%
% Inputs
%   outJsonPath  : char/string, where to write JSON
%   flakesTable  : table of detections from detector.postprocess (after final keep)
%   meta         : struct with image-level metadata (any fields; commonly:
%                  image_path, params_source, model_name, model_version,
%                  used_channels, channel_order_in, um_per_pixel, confidence_threshold)
%
% Name–Value options (all optional)
%   'ImageSize'   : [H W] to include in each flake (image_h/w). Default [].
%   'RoundDigits' : integer rounding for numeric exports. Default 3.
%   'Pretty'      : logical, pretty-print JSON if supported. Default true.
%
% Output
%   out : struct with fields:
%         .json_path   : written path
%         .num_flakes  : number of flakes exported
%         .meta        : meta struct actually written
%
% Notes
% - Uses detector.flakeStruct to normalize/rename fields (snake_case) and
%   to include false_positive_probability & optional class_id.
% - If table is empty, writes {"meta": {...}, "flakes": []}.
% - This function deliberately does not write CSV, overlays, or crops.

% -------------------- parse --------------------
ip = inputParser; ip.CaseSensitive=false;
ip.addParameter('ImageSize', [], @(x) isempty(x) || (isnumeric(x)&&numel(x)==2));
ip.addParameter('RoundDigits', 3, @(x) isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('Pretty', true, @(b) islogical(b)||isscalar(b));
ip.parse(varargin{:});
opt = ip.Results;

% -------------------- sanitize inputs --------------------
if ~(ischar(outJsonPath) || isstring(outJsonPath))
    error('exportFlakes:BadPath','outJsonPath must be char/string.');
end
outJsonPath = char(outJsonPath);

if ~istable(flakesTable)
    error('exportFlakes:BadFlakes','flakesTable must be a table (from postprocess).');
end
if ~isstruct(meta)
    error('exportFlakes:BadMeta','meta must be a struct.');
end

% Ensure parent folder exists
outDir = fileparts(outJsonPath);
if ~exist(outDir,'dir'), mkdir(outDir); end

% -------------------- build flake structs --------------------
N = height(flakesTable);
flakes = repmat(struct(), 0, 1);
if N > 0
    flakes(N,1) = struct(); % preallocate
    for i = 1:N
        row = flakesTable(i,:);
        flakes(i) = detector.flakeStruct(row, ...
                          'ImageSize', opt.ImageSize, ...
                          'RoundDigits', opt.RoundDigits, ...
                          'IncludeRawStats', false);
    end
else
    flakes = struct([]); % empty array
end

% -------------------- assemble document --------------------
J = struct();
J.meta   = meta;
J.flakes = flakes;

% -------------------- encode JSON --------------------
txt = '';
didPretty = false;
try
    % PrettyPrint option exists in recent MATLAB versions
    if opt.Pretty
        txt = jsonencode(J, 'PrettyPrint', true);
        didPretty = true;
    else
        txt = jsonencode(J);
    end
catch
    % older MATLAB: jsonencode without PrettyPrint
    txt = jsonencode(J);
end

% Fallback manual pretty (very light) if needed
if opt.Pretty && ~didPretty
    txt = local_pretty(txt);
end

% -------------------- write --------------------
fid = fopen(outJsonPath,'w');
if fid<0, error('exportFlakes:IO','Cannot open %s for writing.', outJsonPath); end
fwrite(fid, txt);
fclose(fid);

% -------------------- return --------------------
out = struct();
out.json_path  = outJsonPath;
out.num_flakes = N;
out.meta       = meta;

end

% ============================= helpers =============================

function txt2 = local_pretty(txt)
% very small pretty-printer: newline after braces/brackets/commas
txt2 = regexprep(txt, '(,)', '$1\n');
txt2 = regexprep(txt2, '({)', '$1\n');
txt2 = regexprep(txt2, '(})', '\n$1');
txt2 = regexprep(txt2, '(\[)', '$1\n');
txt2 = regexprep(txt2, '(\])', '\n$1');
end
