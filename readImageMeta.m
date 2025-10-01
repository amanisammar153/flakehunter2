function M = readImageMeta(imgPath, varargin)
% DETECTOR.READIMAGEMETA  Robust metadata reader for a single image.
%
%   M = detector.readImageMeta(imgPath, ...
%         'DefaultMag', [], ...
%         'DefaultUmPerPx', [], ...
%         'PreferUmPerPx', true)
%
% Inputs
%   imgPath         : path to an image file
%
% Name–Value (optional)
%   DefaultMag      : numeric or char, e.g., 20 or '20x' (used if none found)
%   DefaultUmPerPx  : numeric µm/px (used if none found)
%   PreferUmPerPx   : logical. If true (default), favor direct µm/px over
%                     magnification → index → table lookups.
%
% Output struct fields (present; [] if unknown)
%   .imagePath
%   .imageName
%   .jsonPath
%   .magnification          (numeric, e.g., 20)
%   .magnificationIndex     (numeric index, e.g., 3 for 20x)
%   .umPerPixel             (µm per pixel, numeric)
%   .stageXY_mm             ([X Y] stage position in mm)
%
% Behavior
% - If a sidecar JSON `<basename>.json` exists, we read common keys:
%       magnification: "20" | 20 | "20x" | "mag20"
%       magnification_index: 3
%       um_per_pixel: 0.325
%       stage_xy_mm / stage_pos / motor_pos: [X Y]
% - If missing/partial, we parse the filename for patterns like:
%       *_20x_*.png, *_x20_*.png, *_mag20_*.png
%       *_umpp0.325*.png or *_upp0.325um*.png
%       *x=12.3mm_y=-4.5mm* (stage)
% - If only magnification is known, we map it to an index using
%   detector.magnificationToIndex, and finally to um/px via
%   detector.umPerPixel if the latter is still empty.
%
% See also: detector.magnificationToIndex, detector.umPerPixel

ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('DefaultMag', [], @(x) (isnumeric(x)&&isscalar(x)) || ischar(x) || isstring(x) || isempty(x));
ip.addParameter('DefaultUmPerPx', [], @(x) isempty(x) || (isnumeric(x)&&isscalar(x)&&x>0));
ip.addParameter('PreferUmPerPx', true, @(b) islogical(b) || isscalar(b));
ip.parse(varargin{:});
opt = ip.Results;

imgPath = char(imgPath);
[folder, base, ~] = fileparts(imgPath);
jsonPath = fullfile(folder, [base '.json']);

M = struct('imagePath', imgPath, ...
           'imageName', base, ...
           'jsonPath', '', ...
           'magnification', [], ...
           'magnificationIndex', [], ...
           'umPerPixel', [], ...
           'stageXY_mm', []);

% ---------- 1) Try sidecar JSON ----------
J = struct();
if exist(jsonPath, 'file') == 2
    try
        J = jsondecode(fileread(jsonPath));
        M.jsonPath = jsonPath;
    catch ME
        warning('readImageMeta:BadJSON','Failed to parse sidecar JSON: %s', ME.message);
    end
end

% Extract from JSON if present
mag_json    = fetch_mag(J);
midx_json   = fetch_num(J, {'magnification_index','mag_index','magnificationIndex'});
umpp_json   = fetch_num(J, {'um_per_pixel','umpp','micrometer_per_pixel','micrometers_per_pixel','umPerPixel'});
stage_json  = fetch_vec2(J, {'stage_xy_mm','stage_xy','stage_pos','motor_pos','stage'});

% ---------- 2) Fallback: parse from filename ----------
nameGuess = parse_from_name(base);

% ---------- 3) Merge with defaults & resolve conflicts ----------
% Normalize DefaultMag if given
mag_default = normalize_mag(opt.DefaultMag);

% Decide order of preference
if opt.PreferUmPerPx
    umPerPx = first_nonempty(umpp_json, nameGuess.umPerPixel, opt.DefaultUmPerPx);
    magn    = first_nonempty(mag_json, nameGuess.magnification, mag_default);
    midx    = first_nonempty(midx_json, nameGuess.magnificationIndex, magnification_to_index_safe(magn));
else
    magn    = first_nonempty(mag_json, nameGuess.magnification, mag_default);
    midx    = first_nonempty(midx_json, nameGuess.magnificationIndex, magnification_to_index_safe(magn));
    umPerPx = first_nonempty(umpp_json, nameGuess.umPerPixel, opt.DefaultUmPerPx);
end

% If we still don't have um/px but we do have an index → try table
if isempty(umPerPx) && ~isempty(midx)
    try
        umPerPx = detector.umPerPixel(midx);
    catch
        % leave empty; caller may override via loadParams
    end
end

% If we still don't have index but have magnification → map it
if isempty(midx) && ~isempty(magn)
    [midx, ~] = detector.magnificationToIndex(magn);
end

% Stage XY
stageXY = first_nonempty(stage_json, nameGuess.stageXY_mm, []);

% ---------- 4) Pack output ----------
M.magnification      = magn;
M.magnificationIndex = midx;
M.umPerPixel         = umPerPx;
M.stageXY_mm         = stageXY;

end

% ============================ helpers ============================

function n = fetch_num(S, keys)
% Return first numeric scalar value found in struct S for any of keys
n = [];
if ~isstruct(S) || isempty(S), return; end
for i=1:numel(keys)
    k = keys{i};
    if isfield(S, k)
        v = S.(k);
        if ischar(v) || isstring(v)
            v2 = str2double(v);
            if isfinite(v2), n = v2; return; end
        elseif isnumeric(v) && isscalar(v) && isfinite(v)
            n = double(v); return;
        end
    end
end
end

function v = fetch_vec2(S, keys)
v = [];
if ~isstruct(S) || isempty(S), return; end
for i=1:numel(keys)
    k = keys{i};
    if isfield(S, k)
        x = S.(k);
        if isnumeric(x) && numel(x)>=2 && all(isfinite(x(1:2)))
            v = double(x(1:2));
            return;
        end
        if ischar(x) || isstring(x)
            tok = regexp(char(x), '([-+]?\d+(\.\d+)?)\s*,\s*([-+]?\d+(\.\d+)?)', 'tokens', 'once');
            if ~isempty(tok)
                v = [str2double(tok{1}) str2double(tok{3})];
                return;
            end
        end
    end
end
end

function m = fetch_mag(S)
% Accept '20', '20x', 'mag20', 20
m = [];
if ~isstruct(S) || isempty(S), return; end
candidates = {'magnification','mag','objective_mag','objective'};
for i=1:numel(candidates)
    k = candidates{i};
    if isfield(S,k)
        v = S.(k);
        m = normalize_mag(v);
        if ~isempty(m), return; end
    end
end
end

function m = normalize_mag(x)
m = [];
if isempty(x), return; end
if ischar(x) || isstring(x)
    s = lower(strtrim(char(x)));
    % '20x' or 'x20'
    tok = regexp(s, '(^|\D)([0-9]+(?:\.[0-9]+)?)(\s*x)?(\D|$)', 'tokens', 'once');
    if ~isempty(tok)
        m = str2double(tok{2});
        if isfinite(m), return; end
    end
    % 'mag20'
    tok = regexp(s, 'mag\s*([0-9]+(?:\.[0-9]+)?)', 'tokens', 'once');
    if ~isempty(tok)
        m = str2double(tok{1});
        if isfinite(m), return; end
    end
elseif isnumeric(x) && isscalar(x) && isfinite(x)
    m = double(x);
end
end

function idx = magnification_to_index_safe(mag)
idx = [];
if isempty(mag), return; end
try
    [idx, ~] = detector.magnificationToIndex(mag);
catch
    % ignore
end
end

function y = first_nonempty(varargin)
y = [];
for i=1:nargin
    v = varargin{i};
    if ~(isempty(v) || (isnumeric(v)&&isscalar(v)&&~isfinite(v)))
        y = v; return;
    end
end
end

function G = parse_from_name(name)
% Heuristic filename parsing for:
%  - magnification: '*_20x_*', '*_x20_*', '*_mag20_*'
%  - um/px: '*_umpp0.325*' or '*_upp0.325um*'
%  - stage XY: 'x=12.34mm_y=-5.6mm' or 'xy12.3,4.5mm'
s = lower(strrep(char(name), ' ', ''));
G = struct('magnification',[],'magnificationIndex',[],'umPerPixel',[],'stageXY_mm',[]);

% 20x or x20
tok = regexp(s, '(?:^|[_-])(?:([0-9]+(?:\.[0-9]+)?)\s*x|x\s*([0-9]+(?:\.[0-9]+)?))', 'tokens', 'once');
if ~isempty(tok)
    nums = tok(~cellfun(@isempty,tok));
    val = str2double(nums{1});
    if isfinite(val), G.magnification = val; end
end

% mag20
if isempty(G.magnification)
    tok = regexp(s, '(?:^|[_-])mag\s*([0-9]+(?:\.[0-9]+)?)', 'tokens', 'once');
    if ~isempty(tok)
        val = str2double(tok{1}); if isfinite(val), G.magnification = val; end
    end
end

% um per pixel: umpp0.325 or upp0.325um
tok = regexp(s, '(?:umpp|upp)\s*([0-9]*\.?[0-9]+)\s*um?', 'tokens', 'once');
if ~isempty(tok)
    G.umPerPixel = str2double(tok{1});
end

% stage XY in mm: x=..mm_y=..mm
tok = regexp(s, 'x=([-+]?[0-9]*\.?[0-9]+)mm[_-]?y=([-+]?[0-9]*\.?[0-9]+)mm', 'tokens', 'once');
if ~isempty(tok)
    G.stageXY_mm = [str2double(tok{1}) str2double(tok{2})];
end
% alternative: xy12.3,4.5mm
if isempty(G.stageXY_mm)
    tok = regexp(s, 'xy\s*([-+]?[0-9]*\.?[0-9]+)\s*,\s*([-+]?[0-9]*\.?[0-9]+)\s*mm', 'tokens', 'once');
    if ~isempty(tok)
        G.stageXY_mm = [str2double(tok{1}) str2double(tok{2})];
    end
end

% derive index if magnification found
if ~isempty(G.magnification)
    try
        [G.magnificationIndex, ~] = detector.magnificationToIndex(G.magnification);
    catch
        % ignore
    end
end
end
