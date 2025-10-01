function P = loadParams(varargin)
% DETECTOR.LOADPARAMS  Build a robust parameter struct for detection + light preprocessing.
%
% Key points in this version:
%   • Guarantees detection-critical fields (ConfThresh, StdThresh, UsedChannels, GMM)
%   • Adds validated preprocessing knobs used by detector.preprocess:
%       FlatfieldMode / Flatfield / FlatfieldEps / ResizeFlatfield
%       PostFlatfieldClamp  <-- NEW (parity with Python)
%       ClipPercentiles / ClipByChannel / GrayWorldWB / ReturnClass
%   • Normalizes common synonyms and allows NV overrides.
%   • Optional: load GMM JSON via detector.readGmmParams.
%
% USAGE
%   P = detector.loadParams();
%   P = detector.loadParams('ParamsFile','Parameters/GMM_Parameters/graphene_90nm.json');
%   P = detector.loadParams(P0, 'ConfThresh',0.9, 'PostFlatfieldClamp',[0 230/255]);
%
% Name-Value (all optional)
%   'ParamsFile'         : char/str, path to GMM .json (readGmmParams).
%   'GMM'                : struct, bypass file if provided.
%   'ConfThresh'         : scalar in [0,1], default 0.60.
%   'StdThresh'          : >=0, default 5.0.
%   'UsedChannels'       : 'RGB'|'RG'|'RB'|'GB'|'R'|'G'|'B', default [] (defer to GMM).
%   'Verbose'            : logical, default true.
%   -- Preprocess knobs (mirrored to P for detector.preprocess) --
%   'FlatfieldMode'      : 'none'|'divide'|'subtract' (default 'none')
%   'Flatfield'          : scalar | 1x3 | HxWx(1|3) map (default [])
%   'FlatfieldEps'       : eps for divide, default 1e-6
%   'ResizeFlatfield'    : logical, default true
%   'PostFlatfieldClamp' : [] (off) OR [low high] in 0..1 or 0..255
%   'ClipPercentiles'    : [] (off) OR [low high] in percent, e.g., [1 99]
%   'ClipByChannel'      : logical, default false (joint clip if false)
%   'GrayWorldWB'        : logical, default false
%   'ReturnClass'        : 'like'|'single'|'double'|'uint8'|'uint16' (default 'like')
%
% Outputs
%   P : struct with canonical fields (plus lowercase mirrors for legacy code).
%
% See also: detector.readGmmParams, detector.preprocess, detector.inferGMM

% ------------------- defaults -------------------
D = struct();
% detection
D.ConfThresh       = 0.60;
D.StdThresh        = 5.0;
D.UsedChannels     = [];
D.GMM              = [];
D.Verbose          = true;
% preprocessing (kept light)
D.FlatfieldMode      = 'none';
D.Flatfield          = [];
D.FlatfieldEps       = 1e-6;
D.ResizeFlatfield    = true;
D.PostFlatfieldClamp = [];          % off by default
D.ClipPercentiles    = [];          % e.g., [1 99]
D.ClipByChannel      = false;
D.GrayWorldWB        = false;
D.ReturnClass        = 'like';

% ------------------- parse inputs -------------------
% allow initial struct as first arg
if ~isempty(varargin) && isstruct(varargin{1})
    Pin = varargin{1};
    varargin = varargin(2:end);
else
    Pin = struct();
end

ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('ParamsFile',   '', @(s)ischar(s)||isstring(s));
ip.addParameter('GMM',          [], @(s) isempty(s) || isstruct(s));
ip.addParameter('ConfThresh',   D.ConfThresh, @(x)isnumeric(x)&&isscalar(x));
ip.addParameter('StdThresh',    D.StdThresh,  @(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('UsedChannels', D.UsedChannels, @(s) isempty(s) || ischar(s) || isstring(s));
ip.addParameter('Verbose',      D.Verbose, @(b)islogical(b)||isscalar(b));
% preprocess args
ip.addParameter('FlatfieldMode',      D.FlatfieldMode, @(s)ischar(s)||isstring(s));
ip.addParameter('Flatfield',          D.Flatfield,     @(x) true);
ip.addParameter('FlatfieldEps',       D.FlatfieldEps,  @(x)isnumeric(x)&&isscalar(x)&&x>0);
ip.addParameter('ResizeFlatfield',    D.ResizeFlatfield, @(b)islogical(b)||isscalar(b));
ip.addParameter('PostFlatfieldClamp', D.PostFlatfieldClamp, @(x) isempty(x) || (isnumeric(x) && numel(x)==2));
ip.addParameter('ClipPercentiles',    D.ClipPercentiles, @(x) isempty(x) || (isnumeric(x) && numel(x)==2));
ip.addParameter('ClipByChannel',      D.ClipByChannel, @(b)islogical(b)||isscalar(b));
ip.addParameter('GrayWorldWB',        D.GrayWorldWB, @(b)islogical(b)||isscalar(b));
ip.addParameter('ReturnClass',        D.ReturnClass, @(s)ischar(s)||isstring(s));
ip.parse(varargin{:});
opt = ip.Results;

% start with defaults → merge Pin → normalize synonyms → apply NV overrides
P = D;
P = merge_structs(P, Pin);

% ------------------- normalize synonyms from Pin -------------------
% ConfThresh/confThresh
if isfield(P,'confThresh') && ~isfield(P,'ConfThresh')
    P.ConfThresh = P.confThresh;
end
% StdThresh/stdThresh
if isfield(P,'stdThresh') && ~isfield(P,'StdThresh')
    P.StdThresh = P.stdThresh;
end
% usedStr/UsedChannels
if isfield(P,'usedStr') && ~isfield(P,'UsedChannels')
    P.UsedChannels = P.usedStr;
end
% GMM/gmm
if isfield(P,'gmm') && ~isfield(P,'GMM')
    P.GMM = P.gmm;
end
% Older preprocess aliases (lenient)
if isfield(P,'postFlatfieldClamp') && ~isfield(P,'PostFlatfieldClamp')
    P.PostFlatfieldClamp = P.postFlatfieldClamp;
end
if isfield(P,'clipPercentiles') && ~isfield(P,'ClipPercentiles')
    P.ClipPercentiles = P.clipPercentiles;
end

% ------------------- apply NV overrides -------------------
% detection
if ~isempty(opt.UsedChannels),    P.UsedChannels = char(opt.UsedChannels); end
P.ConfThresh   = opt.ConfThresh;
P.StdThresh    = opt.StdThresh;
P.Verbose      = opt.Verbose;
if ~isempty(opt.GMM),             P.GMM = opt.GMM; end
% preprocess
P.FlatfieldMode      = char(opt.FlatfieldMode);
P.Flatfield          = opt.Flatfield;
P.FlatfieldEps       = opt.FlatfieldEps;
P.ResizeFlatfield    = logical(opt.ResizeFlatfield);
P.PostFlatfieldClamp = opt.PostFlatfieldClamp;
P.ClipPercentiles    = opt.ClipPercentiles;
P.ClipByChannel      = logical(opt.ClipByChannel);
P.GrayWorldWB        = logical(opt.GrayWorldWB);
P.ReturnClass        = char(opt.ReturnClass);

% ------------------- load GMM if requested -------------------
if ~isempty(opt.ParamsFile)
    gmmFile = char(opt.ParamsFile);
    if exist(gmmFile,'file') ~= 2
        error('loadParams:ParamsFileNotFound','ParamsFile not found: %s', gmmFile);
    end
    try
        G = detector.readGmmParams(gmmFile);
    catch ME
        error('loadParams:ReadGMMFailed','Failed to read GMM params from "%s": %s', gmmFile, ME.message);
    end
    P.GMM = G;
    if P.Verbose
        fprintf('[loadParams] Loaded GMM from %s (K=%d, used="%s")\n', gmmFile, size(G.mu,2), char(G.usedStr));
    end
end

% ------------------- final normalization & validation -------------------
% UsedChannels canonicalization
if ~isempty(P.UsedChannels)
    P.usedStr = upper(char(P.UsedChannels));
else
    if isfield(P,'GMM') && isstruct(P.GMM) && isfield(P.GMM,'usedStr') && ~isempty(P.GMM.usedStr)
        P.usedStr = upper(char(P.GMM.usedStr));
    else
        P.usedStr = 'RGB';
    end
end
P.UsedChannels = P.usedStr;

% ConfThresh
if ~isnumeric(P.ConfThresh) || ~isscalar(P.ConfThresh) || isnan(P.ConfThresh)
    warning('loadParams:BadConfThresh','ConfThresh invalid; resetting to 0.60.');
    P.ConfThresh = 0.60;
end
P.ConfThresh = max(0, min(1, P.ConfThresh));

% StdThresh
if ~isnumeric(P.StdThresh) || ~isscalar(P.StdThresh) || isnan(P.StdThresh) || P.StdThresh < 0
    warning('loadParams:BadStdThresh','StdThresh invalid; resetting to 5.0.');
    P.StdThresh = 5.0;
end

% Preprocess validation
% FlatfieldMode
validFF = {'none','divide','subtract'};
if ~any(strcmpi(P.FlatfieldMode, validFF))
    warning('loadParams:FlatfieldMode','Unknown FlatfieldMode "%s"; using ''none''.', P.FlatfieldMode);
    P.FlatfieldMode = 'none';
end

% PostFlatfieldClamp normalize to [0,1] or []
if ~isempty(P.PostFlatfieldClamp)
    v = double(P.PostFlatfieldClamp(:).');
    if numel(v) ~= 2 || any(~isfinite(v))
        warning('loadParams:Clamp','PostFlatfieldClamp must be [low high]; disabling.');
        P.PostFlatfieldClamp = [];
    else
        if any(v > 1.0001) % interpret as 8-bit
            v = v / 255.0;
        end
        v = max(0, min(1, v));
        if v(2) < v(1), v = fliplr(v); end
        P.PostFlatfieldClamp = single(v);
    end
end

% ClipPercentiles
if ~isempty(P.ClipPercentiles)
    pr = double(P.ClipPercentiles(:).');
    if numel(pr) ~= 2 || any(~isfinite(pr)) || pr(1) < 0 || pr(2) > 100 || pr(1) >= pr(2)
        warning('loadParams:ClipPercentiles','Invalid ClipPercentiles; disabling.');
        P.ClipPercentiles = [];
    else
        P.ClipPercentiles = single(pr);
    end
end

% ReturnClass check (informational)
validRC = {'like','single','double','uint8','uint16'};
if ~any(strcmpi(P.ReturnClass, validRC))
    warning('loadParams:ReturnClass','Unknown ReturnClass "%s"; using ''like''.', P.ReturnClass);
    P.ReturnClass = 'like';
end

% legacy mirrors
P.confThresh = P.ConfThresh;
P.stdThresh  = P.StdThresh;

% Inform if UsedChannels conflicts with GMM.usedStr (FYI only)
if isfield(P,'GMM') && isstruct(P.GMM) && isfield(P.GMM,'usedStr') && ~isempty(P.GMM.usedStr)
    gUsed = upper(char(P.GMM.usedStr));
    if ~isempty(P.usedStr) && ~isequal(gUsed, P.usedStr) && P.Verbose
        fprintf('[loadParams] Notice: P.usedStr="%s" but GMM.usedStr="%s". Inference will follow provided options.\n', ...
            P.usedStr, gUsed);
    end
end

end % function

% ------------------- helpers -------------------
function S = merge_structs(A,B)
S = A;
if ~isstruct(B), return; end
fn = fieldnames(B);
for i=1:numel(fn)
    S.(fn{i}) = B.(fn{i});
end
end
