function varargout = inferGMM(I, G, varargin)
% DETECTOR.INFERGMM  Pixelwise GMM inference: confidence, labels, distances.
%
% This version unifies the API used across the project and is backward-
% compatible with older calls that expected multiple positional outputs.
%
% USAGE (preferred – single struct):
%   OUT = detector.inferGMM(I, G, Name,Value, ...)
%     OUT.confMap      : HxW single, chi-square survival prob in [0,1]
%     OUT.minD2        : HxW single, min Mahalanobis^2 over components
%     OUT.labelMap     : HxW uint16, component index of argmax prob
%     OUT.mask         : HxW logical, (optional) confMap >= ConfThresh
%     OUT.perCompProb  : HxWxK single, per-component survival prob (opt)
%     OUT.params       : struct of resolved options for traceability
%
% USAGE (legacy – multiple outputs; kept for adaptiveInfer):
%   [MASK, LABELMAP, CONFMAP, MIN_D2] = detector.inferGMM(...)
%
% Inputs
%   I : HxWxC image (RGB order). Types: uint8/uint16/single/double.
%   G : struct from detector.readGmmParams:
%           .mu (C_used x K)
%           .invSigma (C_used x C_used x K)
%           .usedStr (char), subset of 'RGB' e.g. 'RG'
%           .radius (optional C_used x K), per-channel gating radii
%
% Name-Value options
%   'UsedChannels'      : override G.usedStr (e.g. 'RGB','RG','B')
%   'UseRadiusGating'   : [] (default) -> true if G.radius provided; else false
%   'StdThresh'         : [] by default. If scalar S is provided, additionally
%                         gate components s.t. only pixels with d2 <= S^2
%                         are considered for that component.
%   'ConfThresh'        : [] by default. If provided in [0,1], OUT.mask is
%                         computed as confMap >= ConfThresh, and if
%                         'ReturnLabels0ForBG'==true, labels for BG become 0.
%   'ReturnLabels0ForBG': false. See above.
%   'ReturnLabelMap'    : true
%   'ReturnPerComponent': false (computes OUT.perCompProb)
%   'Mask'              : [] or HxW logical ROI. Pixels outside become BG.
%   'AssumeImageScale'  : 'auto'|'unit'|'uint8'|'uint16' (normalization)
%   'ChunkSize'         : 1e6 (pixels per chunk)
%   'Eps'               : 1e-12 (numerical jitter for cov invert safety)
%
% Notes
% - Confidence per component is the chi-square survival probability with
%   df=C_used: Q = gammainc(d2/2, C/2, 'upper').
% - Radius gating: when enabled, a component's probability becomes ~0 for a
%   pixel if |I_c - mu_c| > radius_c in any used channel.
%
% See also: detector.adaptiveInfer, detector.readGmmParams
%
% Copyright (c) FlakeHunter

% -------------------------- parse options --------------------------
ip = inputParser;
ip.addParameter('UsedChannels', [], @(s)ischar(s) || isstring(s) || isempty(s));
ip.addParameter('UseRadiusGating', [], @(x) isempty(x) || islogical(x) || isscalar(x));
ip.addParameter('StdThresh', [], @(x) isempty(x) || (isscalar(x) && isnumeric(x) && x>=0));
ip.addParameter('ConfThresh', [], @(x) isempty(x) || (isscalar(x) && isnumeric(x) && x>=0 && x<=1));
ip.addParameter('ReturnLabels0ForBG', false, @(b)islogical(b)||isscalar(b));
ip.addParameter('ReturnLabelMap', true, @(b)islogical(b)||isscalar(b));
ip.addParameter('ReturnPerComponent', false, @(b)islogical(b)||isscalar(b));
ip.addParameter('Mask', [], @(m) isempty(m) || islogical(m));
ip.addParameter('AssumeImageScale','auto', @(s)ischar(s) || isstring(s));
ip.addParameter('ChunkSize', 1e6, @(x) isnumeric(x) && isscalar(x) && x>0);
ip.addParameter('Eps', 1e-12, @(x) isnumeric(x) && isscalar(x) && x>=0);
ip.parse(varargin{:});
opt = ip.Results;

% -------------------------- validate GMM ---------------------------
reqFields = {'mu','invSigma','usedStr'};
for f = reqFields
    if ~isfield(G, f{1})
        error('inferGMM:GMMFields','G must have field "%s" (from readGmmParams).', f{1});
    end
end
mu = single(G.mu);                    % C x K
invS = single(G.invSigma);            % C x C x K

% channel subset to use
if ~isempty(opt.UsedChannels)
    usedStr = char(opt.UsedChannels);
else
    usedStr = char(G.usedStr);
end

% default gating behavior
if isempty(opt.UseRadiusGating)
    opt.UseRadiusGating = isfield(G,'radius') && ~isempty(G.radius);
end
hasRadius = opt.UseRadiusGating && isfield(G,'radius') && ~isempty(G.radius);
if hasRadius
    radius = single(G.radius);        % C x K
else
    radius = [];
end

% dimensions
[H,W,C] = size(I);
if size(mu,1) ~= numel(usedStr)
    error('inferGMM:BadChannels','GMM uses %d channels ("%s"), but mu has %d rows.', ...
        numel(usedStr), usedStr, size(mu,1));
end
K = size(mu,2);

% -------------------------- normalize & select channels --------------------------
Iu = normalize_to_unit(I, opt.AssumeImageScale);  % HxWxC, single [0,1]
% I is in RGB order; map usedStr to [1..3]
idx = map_used_channels(usedStr);
if size(Iu,3) < max(idx)
    error('inferGMM:ImageChannels','Image has %d channels, but "%s" requires at least %d.', ...
        size(Iu,3), usedStr, max(idx));
end
Iu = Iu(:,:,idx);                  % HxWxC_used
Cused = size(Iu,3);

% sanity on invS, mu, radius sizes
if size(mu,1) ~= Cused || size(invS,1) ~= Cused || size(invS,2) ~= Cused
    error('inferGMM:GMMSizeMismatch','GMM dimensions inconsistent with UsedChannels "%s".', usedStr);
end
if hasRadius && ~isequal(size(radius), [Cused K])
    error('inferGMM:RadiusSize','G.radius must be size [%d x %d].', Cused, K);
end

% optional mask
if ~isempty(opt.Mask)
    if ~isequal(size(opt.Mask), [H W])
        error('inferGMM:MaskSize','Mask must be size [H W].');
    end
    mask = logical(opt.Mask);
else
    mask = true(H,W);
end
mask_vec = mask(:);

% -------------------------- allocate outputs (vectorized) --------------------------
N = H*W;
conf = zeros(N,1,'single');        % max survival prob per pixel
minD2 = inf(N,1,'single');
lbl = [];                          % created below if requested
if opt.ReturnLabelMap
    lbl = zeros(N,1,'uint16');
end
perComp = []; Kout = 0;
if opt.ReturnPerComponent
    perComp = zeros(N,K,'single');
    Kout = K;
end

% -------------------------- chunked compute --------------------------
X = reshape(Iu, [N Cused]);        % N x C
chunk = max(1, floor(opt.ChunkSize));
std2_gate = [];                    % d2 gate from StdThresh
if ~isempty(opt.StdThresh)
    std2_gate = single(opt.StdThresh).^2;
end

for s = 1:chunk:N
    e = min(N, s+chunk-1);
    sel = s:e;
    selMask = mask_vec(sel);
    if ~any(selMask)
        continue;
    end
    Xs = X(sel(selMask),:);        % n x C

    % per-component probabilities
    pc = zeros(size(Xs,1),K,'single');
    d2 = zeros(size(Xs,1),K,'single');

    for k = 1:K
        % Mahalanobis^2
        A = bsxfun(@minus, Xs, mu(:,k).');                % n x C
        IS = invS(:,:,k);                                 % C x C
        d2(:,k) = sum( (A*IS) .* A, 2, 'native' );        % n x 1

        % optional channel-wise radius gate
        if hasRadius
            rad_k = radius(:,k).';
            gate_r = all(abs(A) <= double(rad_k), 2);
        else
            gate_r = true(size(d2,1),1);
        end

        % optional std-threshold gate in Mahalanobis units
        if ~isempty(std2_gate)
            gate_s = d2(:,k) <= std2_gate;
        else
            gate_s = true(size(d2,1),1);
        end

        gate = gate_r & gate_s;
        if ~all(gate)
            d2(~gate,k) = single(Inf);
        end

        % chi-square survival (df=C)
        pc(:,k) = single(gammainc(double(d2(:,k))/2, Cused/2, 'upper'));
    end

    % max across components
    [conf_local, idxMax] = max(pc, [], 2, 'includenan');  %#ok<ASGLU>
    conf_local(~isfinite(conf_local)) = 0;

    % write back into full arrays (only masked)
    widx = find(selMask);
    conf(sel(widx)) = conf_local;
    minD2(sel(widx)) = min(d2, [], 2);
    if opt.ReturnLabelMap
        lbl(sel(widx)) = uint16(idxMax);
    end
    if opt.ReturnPerComponent
        perComp(sel(widx), :) = pc;
    end
end

% enforce outside-ROI values
conf(~mask_vec) = 0;
minD2(~mask_vec) = inf;
if opt.ReturnLabelMap
    lbl(~mask_vec) = 0;
end

% optional binary mask from ConfThresh
maskConf = [];
if ~isempty(opt.ConfThresh)
    maskConf = reshape(conf, [H W]) >= single(opt.ConfThresh);
end
% For ReturnLabels0ForBG, zero out labels where maskConf is false
if opt.ReturnLabelMap && ~isempty(maskConf) && opt.ReturnLabels0ForBG
    lbl(~maskConf(:)) = 0;
end

% -------------------------- pack outputs --------------------------
OUT = struct();
OUT.confMap = reshape(conf, [H W]);
OUT.minD2   = reshape(minD2, [H W]);
if opt.ReturnLabelMap
    OUT.labelMap = reshape(lbl, [H W]);
end
if opt.ReturnPerComponent
    OUT.perCompProb = reshape(perComp, [H W Kout]);
end
if ~isempty(maskConf)
    OUT.mask = maskConf;
end
% persist key params for traceability (+ include UsedChannels resolved)
opt_used = opt;
opt_used.UsedChannels = usedStr;
OUT.params = opt_used;

% -------------------------- varargout bridge --------------------------
if nargout <= 1
    varargout{1} = OUT;
else
    % Legacy ordering: [mask, labelMap, confMap, minD2]
    if isempty(maskConf)
        warning('inferGMM:NoConfThresh', ...
            ['Multiple-output form requested but ConfThresh not provided. ', ...
             'Returning mask=[]; consider providing ''ConfThresh''.']);
        varargout{1} = [];
    else
        varargout{1} = OUT.mask;
    end
    if isfield(OUT,'labelMap'), varargout{2} = OUT.labelMap; else, varargout{2} = []; end
    varargout{3} = OUT.confMap;
    varargout{4} = OUT.minD2;
    if nargout >= 5
        varargout{5} = OUT; % give caller the struct if asked
    end
end
end

% ============================== helpers ==============================
function Iu = normalize_to_unit(I, mode)
switch lower(char(mode))
    case 'unit'
        Iu = im2single(I);  % safe even if already [0,1]
    case 'uint8'
        Iu = single(I) / 255;
    case 'uint16'
        Iu = single(I) / 65535;
    otherwise % 'auto'
        if isa(I,'uint8')
            Iu = single(I)/255;
        elseif isa(I,'uint16')
            Iu = single(I)/65535;
        else
            % assume already in [0,1] but clip
            Iu = im2single(I);
        end
end
Iu = max(0,min(1,Iu));
end

function idx = map_used_channels(usedStr)
% Map 'RGB','RG','RB','GB','R','G','B' to 1..3 (RGB)
u = upper(char(usedStr));
map = struct('R',1,'G',2,'B',3);
idx = arrayfun(@(ch) map.(ch), u);
end
