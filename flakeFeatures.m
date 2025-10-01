function [X, names] = flakeFeatures(stats, confMap, labelMap, varargin) %#ok<INUSD>
% DETECTOR.FLAKEFEATURES  Build per-flake feature matrix for FP classifier.
%
%   [X, names] = detector.flakeFeatures(stats, confMap, labelMap, ...
%                   'UseBBoxConfidence', true, ...
%                   'RoundDigits', 6, ...
%                   'Standardize', false, ...
%                   'StandardizeParams', struct())
%
% Inputs
%   stats    : table from detector.postprocess (after early filters, before final FP gate)
%   confMap  : HxW single/double in [0,1] confidence map (used for a few bbox-level stats)
%   labelMap : (unused for now; reserved for future component-aware features)
%
% Name–Value options
%   UseBBoxConfidence : if true, compute mean confidence inside the flake's bounding box
%   RoundDigits       : round numeric outputs to this many decimals (to stabilize downstream)
%   Standardize       : if true, z-score features using StandardizeParams.mean/std if provided
%   StandardizeParams : struct with fields 'mean' and 'std' (1xF each) to apply
%
% Outputs
%   X      : N x F double feature matrix
%   names  : 1 x F cellstr of feature names (in column order of X)
%
% Notes
% - We rely only on fields produced by detector.postprocess, so this function
%   has no dependency on the region pixel lists. That keeps it fast and robust.
% - Add/remove features here only if the FP model is trained accordingly.

ip = inputParser; ip.CaseSensitive=false;
ip.addParameter('UseBBoxConfidence', true, @(b) islogical(b)||isscalar(b));
ip.addParameter('RoundDigits', 6, @(x) isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('Standardize', false, @(b) islogical(b)||isscalar(b));
ip.addParameter('StandardizeParams', struct(), @(s) isstruct(s));
ip.parse(varargin{:});
opt = ip.Results;

if isempty(stats) || height(stats)==0
    X = zeros(0,0); names = {}; return;
end
if ~istable(stats)
    error('flakeFeatures:InputType','stats must be a table from postprocess().');
end
[H,W] = size(confMap);

% --- Safe getters (return NaN if missing) ---
g = @(name, d) local_get_col(stats, name, d);

% Pull base columns (present in our postprocess)
Area_px         = g('Area_px', NaN);
Area_um2        = g('Area_um2', NaN);
Solidity        = g('Solidity', NaN);
Eccentricity    = g('Eccentricity', NaN);
MajorAxis       = g('MajorAxisLength', NaN);
MinorAxis       = g('MinorAxisLength', NaN);
OrientationDeg  = g('OrientationDeg', NaN);
BBoxX           = g('BoundingBoxX', NaN);
BBoxY           = g('BoundingBoxY', NaN);
BBoxW           = g('BoundingBoxW', NaN);
BBoxH           = g('BoundingBoxH', NaN);
CentroidX       = g('CentroidX', NaN);
CentroidY       = g('CentroidY', NaN);
MeanConf        = g('MeanConfidence', NaN);
MaxConf         = g('MaxConfidence', NaN);
Score           = g('Score', NaN);
ConfRegionQ     = g('confidence', NaN);     % region confidence summary (quantile)
RotW            = g('RotRectW', NaN);
RotH            = g('RotRectH', NaN);

N = height(stats);
epsv = 1e-9;

% --- Derived geometric features ---
AspectRatio     = MajorAxis ./ max(MinorAxis, epsv);
BBoxArea        = BBoxW .* BBoxH;
BBoxFill        = Area_px ./ max(BBoxArea, epsv);            % [0,1]ish
RotRectArea     = RotW .* RotH;
RotRectFill     = Area_px ./ max(RotRectArea, epsv);
AreaPxLog       = log(max(Area_px, 1));                      % damp heavy tail
% orientation features (wrap-safe)
AngCos          = cosd(OrientationDeg);
AngSin          = sind(OrientationDeg);

% centroid normalized by image size (robust across magnifications)
CxNorm          = CentroidX ./ max(W, 1);
CyNorm          = CentroidY ./ max(H, 1);

% confidence density (score per pixel)
ConfPerPx       = Score ./ max(Area_px, 1);

% --- BBox confidence context (optional) ---
BBoxMeanConf = nan(N,1);
if opt.UseBBoxConfidence && ~isempty(confMap)
    C = double(confMap);
    for i = 1:N
        bx = BBoxX(i); by = BBoxY(i); bw = BBoxW(i); bh = BBoxH(i);
        if any(isnan([bx by bw bh])) || bw<=0 || bh<=0
            BBoxMeanConf(i) = NaN; continue;
        end
        x1 = max(1, floor(bx)+1);
        y1 = max(1, floor(by)+1);
        x2 = min(W, max(x1, ceil(bx + bw)));
        y2 = min(H, max(y1, ceil(by + bh)));
        if x2<x1 || y2<y1
            BBoxMeanConf(i) = NaN; continue;
        end
        patch = C(y1:y2, x1:x2);
        if isempty(patch), BBoxMeanConf(i) = NaN;
        else, BBoxMeanConf(i) = mean(patch(:));
        end
    end
else
    BBoxMeanConf(:) = NaN;
end

% --- Assemble matrix ---
names = { ...
 'area_px_log', ...
 'area_um2', ...
 'solidity', ...
 'eccentricity', ...
 'aspect_ratio', ...
 'bbox_fill', ...
 'rotrect_fill', ...
 'mean_confidence', ...
 'max_confidence', ...
 'score', ...
 'conf_per_px', ...
 'conf_region_quantile', ...
 'bbox_mean_conf', ...
 'angle_cos', ...
 'angle_sin', ...
 'centroid_x_norm', ...
 'centroid_y_norm' ...
};

X = [ ...
    AreaPxLog, ...
    Area_um2, ...
    Solidity, ...
    Eccentricity, ...
    AspectRatio, ...
    BBoxFill, ...
    RotRectFill, ...
    MeanConf, ...
    MaxConf, ...
    Score, ...
    ConfPerPx, ...
    ConfRegionQ, ...
    BBoxMeanConf, ...
    AngCos, ...
    AngSin, ...
    CxNorm, ...
    CyNorm ...
    ];

% --- Round for stability (optional) ---
if opt.RoundDigits > 0
    X = round(X, opt.RoundDigits);
end

% --- Standardize if requested ---
if opt.Standardize
    mu = []; sg = [];
    if isfield(opt.StandardizeParams,'mean'), mu = opt.StandardizeParams.mean; end
    if isfield(opt.StandardizeParams,'std'),  sg = opt.StandardizeParams.std;  end
    if ~isempty(mu) && ~isempty(sg) && numel(mu)==numel(names) && numel(sg)==numel(names)
        X = (X - mu) ./ max(sg, epsv);
    else
        % fallback: compute z-score across current batch (not ideal for prod)
        mu = mean(X, 'omitnan');
        sg = std(X, 0, 'omitnan'); sg(sg==0) = 1;
        X = (X - mu) ./ sg;
    end
end

end

% ============================ helpers ============================

function col = local_get_col(T, name, defaultVal)
if ismember(name, T.Properties.VariableNames)
    col = T.(name);
else
    col = repmat(defaultVal, height(T), 1);
end
end
