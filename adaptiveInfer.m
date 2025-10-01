function varargout = adaptiveInfer(Icorr, P, varargin)
% DETECTOR.ADAPTIVEINFER  Run inferGMM with project defaults, then
% adapt (tighten/relax) thresholds once on outlier foreground coverage.
%
% This wrapper is resilient to parameter-struct naming differences and
% works with the unified detector.inferGMM API (struct return) while
% remaining backward-compatible with legacy multi-output callers.
%
% USAGE (preferred)
%   OUT = detector.adaptiveInfer(Icorr, P, Name,Value,...)
%     OUT.mask        : HxW logical (if ConfThresh resolved)
%     OUT.labelMap    : HxW uint16 (0 for background if mask available)
%     OUT.confMap     : HxW single
%     OUT.minD2       : HxW single
%     OUT.usedParams  : struct with fields: StdThresh, ConfThresh
%
% USAGE (legacy)
%   [MASK, LABELMAP, CONFMAP, D2MIN, USEDPARAMS] = detector.adaptiveInfer(...)
%
% Name-Value options
%   'UseRadiusGating' : true (default)
%   'MaxFGpct'        : 20   (percent). If FG > MaxFGpct, tighten once.
%   'MinFGpct'        : 0.3  (percent). If 0 < FG < MinFGpct, relax once.
%   'TightenStep'     : struct('std',-0.3,'conf',+0.05)
%   'RelaxStep'       : struct('std',+0.3,'conf',-0.05)
%   'StdThreshInit'   : [] -> derive from P or default 5.0
%   'ConfThreshInit'  : [] -> derive from P or default 0.60
%   'UsedChannels'    : [] -> derive from P (P.usedStr if present)
%
% See also: detector.inferGMM, detector.loadParams

% ----------------------- parse -----------------------
ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('UseRadiusGating', true, @(b)islogical(b)||isscalar(b));
ip.addParameter('MaxFGpct', 20, @(x)isnumeric(x)&&isscalar(x));
ip.addParameter('MinFGpct', 0.3, @(x)isnumeric(x)&&isscalar(x));
ip.addParameter('TightenStep', struct('std',-0.3,'conf',+0.05), @isstruct);
ip.addParameter('RelaxStep',   struct('std',+0.3,'conf',-0.05), @isstruct);
ip.addParameter('StdThreshInit', [], @(x) isempty(x) || (isscalar(x)&&isnumeric(x)&&x>=0));
ip.addParameter('ConfThreshInit',[], @(x) isempty(x) || (isscalar(x)&&isnumeric(x)&&x>=0&&x<=1));
ip.addParameter('UsedChannels',   [], @(s) isempty(s) || ischar(s) || isstring(s));
ip.parse(varargin{:});
opt = ip.Results;

% ------------------ derive inputs from P ------------------
% GMM struct (accept both P.GMM and P.gmm)
if isfield(P,'GMM')
    G = P.GMM;
elseif isfield(P,'gmm')
    G = P.gmm;
else
    error('adaptiveInfer:MissingGMM','P must contain GMM parameters in P.GMM or P.gmm.');
end

% Used channels (prefer explicit NV, else P.usedStr, else P.UsedChannels)
if ~isempty(opt.UsedChannels)
    usedStr = char(opt.UsedChannels);
elseif isfield(P,'usedStr') && ~isempty(P.usedStr)
    usedStr = char(P.usedStr);
elseif isfield(P,'UsedChannels') && ~isempty(P.UsedChannels)
    usedStr = char(P.UsedChannels);
else
    usedStr = 'RGB';
end

% Seeds for thresholds
if ~isempty(opt.StdThreshInit)
    stdT = opt.StdThreshInit;
elseif isfield(P,'StdThresh') && ~isempty(P.StdThresh)
    stdT = P.StdThresh;
elseif isfield(P,'stdThresh') && ~isempty(P.stdThresh)
    stdT = P.stdThresh;
else
    stdT = 5.0; % sane default
end

if ~isempty(opt.ConfThreshInit)
    confT = opt.ConfThreshInit;
elseif isfield(P,'ConfThresh') && ~isempty(P.ConfThresh)
    confT = P.ConfThresh;
elseif isfield(P,'confThresh') && ~isempty(P.confThresh)
    confT = P.confThresh;
else
    confT = 0.60;
end

% ------------------ first pass inference ------------------
OUT = detector.inferGMM(Icorr, G, ...
    'UsedChannels', usedStr, ...
    'StdThresh', stdT, 'ConfThresh', confT, ...
    'UseRadiusGating', opt.UseRadiusGating, ...
    'ReturnLabels0ForBG', true);

mask = [];
if isfield(OUT,'mask'), mask = OUT.mask; end
if isempty(mask)
    fgPct = 0;
else
    fgPct = 100 * nnz(mask) / numel(mask);
end

% ------------------ optional one-step adapt ------------------
didAdjust = false;
if fgPct > opt.MaxFGpct
    stdT  = max(2.5, stdT + opt.TightenStep.std);
    confT = min(0.95, confT + opt.TightenStep.conf);
    OUT = detector.inferGMM(Icorr, G, ...
        'UsedChannels', usedStr, ...
        'StdThresh', stdT, 'ConfThresh', confT, ...
        'UseRadiusGating', opt.UseRadiusGating, ...
        'ReturnLabels0ForBG', true);
    didAdjust = true;
elseif fgPct > 0 && fgPct < opt.MinFGpct
    stdT  = min(6.0, stdT + opt.RelaxStep.std);
    confT = max(0.40, confT + opt.RelaxStep.conf);
    OUT = detector.inferGMM(Icorr, G, ...
        'UsedChannels', usedStr, ...
        'StdThresh', stdT, 'ConfThresh', confT, ...
        'UseRadiusGating', opt.UseRadiusGating, ...
        'ReturnLabels0ForBG', true);
    didAdjust = true;
end

% package used params
usedParams = struct('StdThresh',stdT,'ConfThresh',confT,'Adjusted',didAdjust);

% enrich OUT with usedParams and ensure required fields
OUT.usedParams = usedParams;
if ~isfield(OUT,'labelMap'), OUT.labelMap = []; end
if ~isfield(OUT,'mask'),     OUT.mask     = []; end

% ------------------ legacy varargout bridge ------------------
if nargout <= 1
    varargout{1} = OUT;
else
    varargout{1} = OUT.mask;
    varargout{2} = OUT.labelMap;
    varargout{3} = OUT.confMap;
    varargout{4} = OUT.minD2;
    if nargout >= 5
        varargout{5} = usedParams;
    end
end
end
