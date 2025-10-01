function pp = postprocess(confMap, labelMap, varargin)
% DETECTOR.POSTPROCESS  Threshold + morphology + region filtering + stats (+ FP prob).
%
% pp = detector.postprocess(confMap, labelMap, ...
%       'ConfThresh',0.6, 'OpenRadiusPx',1, 'CloseRadiusPx',1, ...
%       'MinArea_um2',0, 'AutoAreaPct',[], 'umPerPixel',1, ...
%       'MinSolidity',0, 'KeepTopK',0, 'Connectivity',8, ...
%       'FillHoles',true, 'ConfidenceQuantile',0.75, ...
%       'FalsePositiveModel',[], 'ComputeFalsePositive',true)
%
% Inputs
%   confMap    : HxW single/double in [0,1] confidence map
%   labelMap   : HxW uint16 (0=bg; 1..K=component) or [] (optional)
%
% Name-Value Options
%   ConfThresh          : threshold on confMap to seed mask
%   OpenRadiusPx        : radius for strel('disk',r) in imopen (0 => skip)
%   CloseRadiusPx       : radius for imclose (0 => skip)
%   FillHoles           : logical (default true)
%   Connectivity        : 4 or 8 connectivity for components
%   MinArea_um2         : minimum region area in µm^2 (0 => no min)
%   AutoAreaPct         : if provided (0..100), raise min area to this percentile
%                         of the current regions' pixel-area distribution
%   umPerPixel          : micrometers per pixel (scalar); default 1
%   MinSolidity         : remove regions with solidity < this value (0..1)
%   KeepTopK            : keep only top-K by score (0 => keep all)
%   ConfidenceQuantile  : region confidence summary q in [0,1]; default 0.75
%   FalsePositiveModel  : [] | struct | filename for detector.falsePositivePredict
%   ComputeFalsePositive: logical; if true and falsePositivePredict exists,
%                         computes per-region false_positive_prob
%
% Output struct pp fields:
%   .mask      : HxW logical final mask of kept regions
%   .stats     : table with per-region stats (legacy + new columns)
%   .regions   : regionprops output (struct array) for kept regions
%   .params    : struct of parameters actually used
%
% Stats table columns (superset of legacy):
%   FlakeID, Component, Area_px, Area_um2, Solidity, Eccentricity,
%   MajorAxisLength, MinorAxisLength, OrientationDeg,
%   BoundingBoxX, BoundingBoxY, BoundingBoxW, BoundingBoxH,
%   CentroidX, CentroidY, MeanConfidence, MaxConfidence, Score,
%   RotRectCx, RotRectCy, RotRectW, RotRectH, RotRectAngleDeg,
%   confidence, false_positive_prob, class_id
%
% Notes
% - This function does NOT filter by false_positive_prob; that belongs in the runner.

% -------------------- parse & validate --------------------
ip = inputParser;
ip.addParameter('ConfThresh', 0.6, @(x)isnumeric(x)&&isscalar(x));
ip.addParameter('OpenRadiusPx', 1, @(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('CloseRadiusPx', 1, @(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('MinArea_um2', 0, @(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('AutoAreaPct', [], @(x) isempty(x) || (isscalar(x)&&x>=0&&x<=100));
ip.addParameter('umPerPixel', 1, @(x)isnumeric(x)&&isscalar(x)&&x>0);
ip.addParameter('MinSolidity', 0, @(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
ip.addParameter('KeepTopK', 0, @(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('Connectivity', 8, @(x) any(x==[4 8]));
ip.addParameter('FillHoles', true, @(b)islogical(b)||isscalar(b));
ip.addParameter('ConfidenceQuantile', 0.75, @(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
ip.addParameter('FalsePositiveModel', [], @(x) true);
ip.addParameter('ComputeFalsePositive', true, @(b) islogical(b)||isscalar(b));
ip.parse(varargin{:});
opt = ip.Results;

% conf map
validateattributes(confMap, {'single','double'},{'nonempty'});
conf = single(confMap);
conf(~isfinite(conf)) = 0;
conf = max(0, min(1, conf));
[H,W] = size(conf);

% label map (optional)
if nargin < 2 || isempty(labelMap)
    L = zeros(H,W,'uint16');
else
    validateattributes(labelMap, {'numeric'},{'size',[H W]});
    L = uint16(labelMap);
end

% -------------------- seed mask from conf/labels --------------------
seed = conf >= single(opt.ConfThresh);
if ~isempty(L)
    seed = seed & (L>0);
end

% -------------------- morphology --------------------
mask = seed;
if opt.OpenRadiusPx > 0
    se = strel('disk', round(opt.OpenRadiusPx));
    mask = imopen(mask, se);
end
if opt.CloseRadiusPx > 0
    se = strel('disk', round(opt.CloseRadiusPx));
    mask = imclose(mask, se);
end
if opt.FillHoles
    mask = imfill(mask, 'holes');
end

% Quick exit if nothing left
if ~any(mask(:))
    pp = local_empty_output(H,W,opt);
    return;
end

% -------------------- connected components --------------------
CC = bwconncomp(mask, opt.Connectivity);
if CC.NumObjects == 0
    pp = local_empty_output(H,W,opt);
    return;
end

% -------------------- early area-based filter --------------------
S_basic = regionprops(CC, 'Area','PixelIdxList');
N = numel(S_basic);
area_px = zeros(N,1,'double');
for i=1:N, area_px(i) = double(S_basic(i).Area); end

% Auto area -> derive min area from percentile of px areas
if ~isempty(opt.AutoAreaPct) && isfinite(opt.AutoAreaPct) && opt.AutoAreaPct>0
    minAreaPx_auto = prctile(area_px, double(opt.AutoAreaPct));
else
    minAreaPx_auto = 0;
end
pxPerUm = 1 / double(opt.umPerPixel);
minAreaPx_um = double(opt.MinArea_um2) * (pxPerUm^2);
minAreaPx_final = max([0, minAreaPx_auto, minAreaPx_um]);
if minAreaPx_final > 0
    keep_area = area_px >= minAreaPx_final;
    CC = local_filter_cc(CC, keep_area);
    if CC.NumObjects == 0
        pp = local_empty_output(H,W,opt);
        return;
    end
end

% -------------------- full region stats after size filter --------------------
S = regionprops(CC, 'Area','Solidity','Eccentricity', ...
                   'MajorAxisLength','MinorAxisLength','Orientation', ...
                   'Centroid','BoundingBox','PixelIdxList');

% solidity filter
if opt.MinSolidity > 0
    sol = [S.Solidity]';
    keep_sol = sol >= opt.MinSolidity;
    CC = local_filter_cc(CC, keep_sol);
    if CC.NumObjects == 0
        pp = local_empty_output(H,W,opt);
        return;
    end
    S = regionprops(CC, 'Area','Solidity','Eccentricity', ...
                       'MajorAxisLength','MinorAxisLength','Orientation', ...
                       'Centroid','BoundingBox','PixelIdxList');
end

% -------------------- per-region metrics --------------------
N = numel(S);
comp_ids = zeros(N,1,'double');  % majority labelMap component id
area_px  = zeros(N,1,'double');
area_um2 = zeros(N,1,'double');
solidity = zeros(N,1,'double');
ecc      = zeros(N,1,'double');
majax    = zeros(N,1,'double');
minax    = zeros(N,1,'double');
orient   = zeros(N,1,'double');
bbXYWH   = zeros(N,4,'double');
centXY   = zeros(N,2,'double');
meanC    = zeros(N,1,'double');
maxC     = zeros(N,1,'double');
score    = zeros(N,1,'double');   % sum of confidence inside region
confQ    = zeros(N,1,'double');   % quantile-based region confidence
rotCx    = zeros(N,1,'double');
rotCy    = zeros(N,1,'double');
rotW     = zeros(N,1,'double');
rotH     = zeros(N,1,'double');
rotAng   = zeros(N,1,'double');

q = double(opt.ConfidenceQuantile);

for i = 1:N
    pix = S(i).PixelIdxList(:);
    % component majority (ignore 0)
    if ~isempty(L)
        lbl = L(pix);
        lbl(lbl==0) = [];
        if isempty(lbl), comp_ids(i) = 0;
        else, comp_ids(i) = mode(lbl);
        end
    end

    % basic geom
    area_px(i) = double(S(i).Area);
    area_um2(i)= area_px(i) * double(opt.umPerPixel)^2;
    solidity(i)= double(S(i).Solidity);
    ecc(i)     = double(S(i).Eccentricity);
    majax(i)   = double(S(i).MajorAxisLength);
    minax(i)   = double(S(i).MinorAxisLength);
    orient(i)  = double(S(i).Orientation);
    bb         = double(S(i).BoundingBox);   % [x y w h]
    bbXYWH(i,:)= bb;
    c          = double(S(i).Centroid);
    centXY(i,:)= c;

    % confidence-based stats
    pc = double(conf(pix));
    if isempty(pc), pc = 0; end
    meanC(i) = mean(pc);
    maxC(i)  = max(pc);
    score(i) = sum(pc);                     % area-weighted confidence
    confQ(i) = quantile(pc, q);

    % rotated rectangle via PCA (approx min-area rect)
    [rcx, rcy, rw, rh, ra] = local_rotated_rect_from_mask(pix, H, W);
    rotCx(i)=rcx; rotCy(i)=rcy; rotW(i)=rw; rotH(i)=rh; rotAng(i)=ra;
end

% -------------------- keep top-K (optional) --------------------
keep = true(N,1);
if opt.KeepTopK > 0 && N > opt.KeepTopK
    [~, order] = sort(score, 'descend');
    keep(:) = false;
    keep(order(1:opt.KeepTopK)) = true;
end

% -------------------- build stats table --------------------
FlakeID        = (1:N)';
Component      = comp_ids;
Area_px        = area_px;
Area_um2       = area_um2;
Solidity       = solidity;
Eccentricity   = ecc;
MajorAxisLength= majax;
MinorAxisLength= minax;
OrientationDeg = orient;
BoundingBoxX   = bbXYWH(:,1);
BoundingBoxY   = bbXYWH(:,2);
BoundingBoxW   = bbXYWH(:,3);
BoundingBoxH   = bbXYWH(:,4);
CentroidX      = centXY(:,1);
CentroidY      = centXY(:,2);
MeanConfidence = meanC;
MaxConfidence  = maxC;
Score          = score;
RotRectCx      = rotCx;
RotRectCy      = rotCy;
RotRectW       = rotW;
RotRectH       = rotH;
RotRectAngleDeg= rotAng;
confidence     = confQ;          % new, region confidence summary
false_positive_prob = nan(N,1);  % to be filled if model available
class_id       = nan(N,1);       % placeholder until assignment step

% apply keep mask
FlakeID        = FlakeID(keep);
Component      = Component(keep);
Area_px        = Area_px(keep);
Area_um2       = Area_um2(keep);
Solidity       = Solidity(keep);
Eccentricity   = Eccentricity(keep);
MajorAxisLength= MajorAxisLength(keep);
MinorAxisLength= MinorAxisLength(keep);
OrientationDeg = OrientationDeg(keep);
BoundingBoxX   = BoundingBoxX(keep);
BoundingBoxY   = BoundingBoxY(keep);
BoundingBoxW   = BoundingBoxW(keep);
BoundingBoxH   = BoundingBoxH(keep);
CentroidX      = CentroidX(keep);
CentroidY      = CentroidY(keep);
MeanConfidence = MeanConfidence(keep);
MaxConfidence  = MaxConfidence(keep);
Score          = Score(keep);
RotRectCx      = RotRectCx(keep);
RotRectCy      = RotRectCy(keep);
RotRectW       = RotRectW(keep);
RotRectH       = RotRectH(keep);
RotRectAngleDeg= RotRectAngleDeg(keep);
confidence     = confidence(keep);
false_positive_prob = false_positive_prob(keep);
class_id       = class_id(keep);

% Table (legacy columns first to keep compatibility)
pp.stats = table(FlakeID, Component, Area_px, Area_um2, Solidity, Eccentricity, ...
                 MajorAxisLength, MinorAxisLength, OrientationDeg, ...
                 BoundingBoxX, BoundingBoxY, BoundingBoxW, BoundingBoxH, ...
                 CentroidX, CentroidY, MeanConfidence, MaxConfidence, Score, ...
                 RotRectCx, RotRectCy, RotRectW, RotRectH, RotRectAngleDeg, ...
                 confidence, false_positive_prob, class_id);

% -------------------- pack output (mask & regions) --------------------
% Rebuild CC & regionprops for kept regions (for mask + regions convenience)
mask_final = false(H,W);
if any(keep)
    idx_all = cat(1, S(keep).PixelIdxList);
    mask_final(idx_all) = true;
end
pp.mask    = mask_final;
pp.regions = S(keep);
pp.params  = opt;

% -------------------- optional false-positive probability --------------------
doFP = opt.ComputeFalsePositive && exist('detector.falsePositivePredict','file')==2;
if doFP
    try
        % Assemble features per region if feature fn exists
        feats = [];
        if exist('detector.flakeFeatures','file')==2
            feats = detector.flakeFeatures(pp.stats, conf, L);
        end
        fp = detector.falsePositivePredict(feats, opt.FalsePositiveModel);
        if isvector(fp) && numel(fp)==height(pp.stats)
            pp.stats.false_positive_prob = double(fp(:));
        end
    catch ME
        warning('postprocess:falsePositive','FP probability skipped: %s', ME.message);
    end
end

end

% ========================= helpers =========================
function pp = local_empty_output(H,W,opt)
pp.mask    = false(H,W);
pp.stats   = table('Size',[0 25], ...
    'VariableTypes', repmat("double",1,25), ...
    'VariableNames', {'FlakeID','Component','Area_px','Area_um2','Solidity','Eccentricity', ...
                      'MajorAxisLength','MinorAxisLength','OrientationDeg', ...
                      'BoundingBoxX','BoundingBoxY','BoundingBoxW','BoundingBoxH', ...
                      'CentroidX','CentroidY','MeanConfidence','MaxConfidence','Score', ...
                      'RotRectCx','RotRectCy','RotRectW','RotRectH','RotRectAngleDeg', ...
                      'confidence','false_positive_prob','class_id'});
pp.regions = struct('Area',{},'Solidity',{},'Eccentricity',{},'MajorAxisLength',{}, ...
                    'MinorAxisLength',{},'Orientation',{},'Centroid',{}, ...
                    'BoundingBox',{},'PixelIdxList',{});
pp.params  = opt;
end

function CC2 = local_filter_cc(CC, keepFlags)
% keepFlags length equals number of regions in CC
keepFlags = logical(keepFlags(:));
CC2 = CC;
CC2.PixelIdxList = CC.PixelIdxList(keepFlags);
CC2.NumObjects   = numel(CC2.PixelIdxList);
end

function [cx,cy,w,h,ang_deg] = local_rotated_rect_from_mask(pixIdx, H, W)
% Compute an oriented rectangle via PCA of pixel coordinates.
% Returns center (cx,cy), width w, height h (in px), and angle in degrees.
[y, x] = ind2sub([H W], pixIdx(:));
XY = [x y];
if size(XY,1) < 3
    cx = mean(x); cy = mean(y); w=0; h=0; ang_deg=0; return;
end
% center and principal axes
C = cov(double(XY));
[V,D] = eig(C);
[~,ix] = sort(diag(D), 'descend');
u1 = V(:,ix(1)); u2 = V(:,ix(2));
% project points
proj1 = XY*u1; proj2 = XY*u2;
min1 = min(proj1); max1 = max(proj1);
min2 = min(proj2); max2 = max(proj2);
w = max1 - min1;
h = max2 - min2;
c_local = [ (max1+min1)/2, (max2+min2)/2 ];
center = mean(XY,1) + c_local(1)*u1.' + c_local(2)*u2.';
cx = center(1);
cy = center(2);
ang = atan2(u1(2), u1(1));          % radians
ang_deg = rad2deg(ang);
% normalize angle to (-90,90]
if ang_deg <= -90, ang_deg = ang_deg + 180; end
if ang_deg >   90, ang_deg = ang_deg - 180; end
% safeguard very small extents
w = max(w, 0);
h = max(h, 0);
end
