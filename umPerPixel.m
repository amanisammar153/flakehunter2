function umpx = umPerPixel(val, varargin)
% DETECTOR.UMPERPIXEL  Convert magnification or index -> micrometers per pixel.
%
%   umpx = detector.umPerPixel(val)
%   umpx = detector.umPerPixel(val, 'By','magnification', ...)
%   umpx = detector.umPerPixel(val, 'By','index', ...)
%
% Name–Value options:
%   'By'               : 'auto'|'magnification'|'index' (default 'auto')
%   'Table'            : struct/map for direct lookups (overrides formula), e.g.:
%                         Table.byMagnification = containers.Map({5,10,20,50,100}, ...
%                                                                {1.30,0.65,0.325,0.13,0.065});
%                         Table.byIndex         = containers.Map({1,2,3,4,5},    ...
%                                                                {1.30,0.65,0.325,0.13,0.065});
%   'ObjectiveMagList' : vector of objective magnifications corresponding to indices
%                         (used when 'By'='index' or 'auto' detects an index). Default [5 10 20 50 100].
%   'CameraPixelSizeUm': sensor pixel size in µm (default 6.5 µm, common for sCMOS)
%   'CameraAdapterMag' : relay/camera adapter magnification (default 1.0×).
%
% Output:
%   umpx : micrometers per pixel (same shape as val)
%
% Behavior / precedence:
%   1) If 'Table' is provided and contains the key, its value is returned.
%   2) Else, if input is an **index**, convert index -> magnification using
%      'ObjectiveMagList' or detector.magnificationToIndex() inverse mapping.
%   3) Else compute via the thin-lens approximation:
%        um/px = CameraPixelSizeUm / (CameraAdapterMag * ObjectiveMagnification)
%
% Notes:
% - This function is deliberately simple and deterministic. For exact scaling,
%   prefer reading scale from metadata (see detector.readImageMeta) or pass
%   'UmPerPixel' directly to loadParams / runner.

ip = inputParser; ip.CaseSensitive=false;
ip.addParameter('By','auto', @(s) any(strcmpi(s,{'auto','magnification','index'})));
ip.addParameter('Table', struct(), @(x) isstruct(x) || isa(x,'containers.Map'));
ip.addParameter('ObjectiveMagList', [5 10 20 50 100], @(x) isnumeric(x) && isvector(x) && all(x>0));
ip.addParameter('CameraPixelSizeUm', 6.5, @(x) isnumeric(x) && isscalar(x) && x>0);
ip.addParameter('CameraAdapterMag', 1.0, @(x) isnumeric(x) && isscalar(x) && x>0);
ip.parse(varargin{:});
opt = ip.Results;

% Support vectorized inputs
val = double(val);
sz  = size(val);
val = val(:);

% Normalize lookup tables (optional)
tblMag = [];
tblIdx = [];
if isa(opt.Table, 'containers.Map')
    % heuristically decide if keys are likely magnifications or indices
    k = opt.Table.keys; k = [k{:}];
    if all(k <= 100 & k > 0) && any(k>=5) && ~any(mod(k,1)~=0 & k<5)
        % ambiguous; accept as-byMagnification
        tblMag = opt.Table;
    else
        tblMag = opt.Table; % keep generic
    end
elseif isstruct(opt.Table)
    if isfield(opt.Table,'byMagnification') && isa(opt.Table.byMagnification,'containers.Map')
        tblMag = opt.Table.byMagnification;
    end
    if isfield(opt.Table,'byIndex') && isa(opt.Table.byIndex,'containers.Map')
        tblIdx = opt.Table.byIndex;
    end
end

% Decide interpretation per element (magnification vs index)
by = lower(char(opt.By));
isIndex = false(size(val));
switch by
    case 'magnification'
        isIndex(:) = false;
    case 'index'
        isIndex(:) = true;
    otherwise
        % auto: if value is a small positive integer and in plausible index range, treat as index.
        isIndex = (val == floor(val)) & (val >= 1) & (val <= max(numel(opt.ObjectiveMagList), 12));
end

% Prepare outputs
umpx = nan(size(val));

% --- Try table lookups first ---
for i = 1:numel(val)
    v = val(i);
    if isIndex(i)
        if ~isempty(tblIdx) && isKey(tblIdx, v)
            umpx(i) = double(tblIdx(v));
            continue;
        end
    else
        if ~isempty(tblMag) && isKey(tblMag, v)
            umpx(i) = double(tblMag(v));
            continue;
        end
    end
end

% --- For remaining, compute from formula (possibly after index->mag) ---
need = isnan(umpx);
if any(need)
    vneed = val(need);
    idxMask = isIndex(need);

    % convert indices -> magnification values
    mags = nan(size(vneed));
    if any(idxMask)
        mags(idxMask) = index_to_mag(vneed(idxMask), opt.ObjectiveMagList);
    end
    if any(~idxMask)
        mags(~idxMask) = vneed(~idxMask);
    end

    % compute um/px: camera pixel size divided by total magnification
    umpx(need) = opt.CameraPixelSizeUm ./ (opt.CameraAdapterMag .* mags);
end

% reshape to original
umpx = reshape(umpx, sz);
end

% ============================= helpers =============================

function m = index_to_mag(idxVec, magList)
% Map 1-based indices to magnification values; fallback to magnificationToIndex if available.
m = nan(size(idxVec));
idxVec = round(idxVec);
% direct list
K = numel(magList);
valid = idxVec >= 1 & idxVec <= K;
m(valid) = magList(idxVec(valid));

% if some still NaN and we have magnificationToIndex available, try its inverse map
remain = isnan(m);
if any(remain) && exist('detector.magnificationToIndex','file')==2
    try
        % Build inverse mapping from whatever detector.magnificationToIndex knows
        % Probe common mags to construct a candidate mapping
        cand = [5 10 20 50 100 2 4 40 60 80  objectives_guess()];
        cand = unique(cand);
        idxMap = nan(numel(cand),1);
        for j=1:numel(cand)
            [ix,~] = detector.magnificationToIndex(cand(j));
            idxMap(j) = ix;
        end
        % for each remaining index, pick any cand with matching index
        for k = find(remain).'
            want = idxVec(k);
            j = find(idxMap==want, 1, 'first');
            if ~isempty(j), m(k) = cand(j); end
        end
    catch
        % ignore; leave NaN
    end
end
end

function v = objectives_guess()
% Extra guesses to widen inverse mapping attempt
v = [1 2.5 4 6.3 16 25 40 60 63 75];
end
