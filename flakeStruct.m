function F = flakeStruct(row, varargin)
% DETECTOR.FLAKESTRUCT  Build a JSON-ready flake struct from one stats row.
%
%   F = detector.flakeStruct(row, ...
%           'ImageSize', [], ...          % [H W] (optional; adds image_h/w)
%           'RoundDigits', 3, ...         % numeric rounding for export
%           'IncludeRawStats', false)     % attach a 'raw' sub-struct (debug)
%
% Input
%   row : 1x1 table (preferred; from detector.postprocess) OR struct with fields.
%
% Output (scalar struct) fields (snake_case, Python-friendly):
%   id, component, area_px, area_um2, solidity, eccentricity,
%   major_axis_length, minor_axis_length, orientation_deg,
%   bounding_box.{x,y,w,h}, centroid.{x,y},
%   rotated_rect.{cx,cy,w,h,angle_deg},
%   mean_confidence, max_confidence, score,
%   confidence,                         % region-level confidence summary
%   false_positive_probability,         % in [0,1] if available
%   class_id (optional if present),
%   image_h, image_w (optional if ImageSize provided)
%
% Notes
% - Maps either 'false_positive_prob' or 'false_positive_probability' input
%   to output 'false_positive_probability'.
% - Silently fills missing fields with NaN or sensible defaults.

ip = inputParser; ip.CaseSensitive=false;
ip.addParameter('ImageSize', [], @(x) isempty(x) || (isnumeric(x)&&numel(x)==2));
ip.addParameter('RoundDigits', 3, @(x) isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('IncludeRawStats', false, @(b) islogical(b)||isscalar(b));
ip.parse(varargin{:});
opt = ip.Results;

% Normalize input to a plain struct of scalars
if istable(row)
    if height(row)~=1
        error('flakeStruct:Input','Provide a single row (1xN table).');
    end
    S = table2struct(row);
elseif isstruct(row)
    S = row;
else
    error('flakeStruct:InputType','row must be a 1x1 table or struct.');
end

rd = @(x) local_round(x, opt.RoundDigits);

% Fetchers with defaults
g   = @(f,d) local_get(S, f, d);
g1  = @(names, d) local_get_any(S, names, d); % try multiple fieldnames

% ---------- Core numeric fields ----------
F = struct();
F.id                 = rd(g('FlakeID', NaN));
F.component          = rd(g({'Component','component'}, NaN));
F.area_px            = rd(g({'Area_px','AreaPx','area_px'}, NaN));
F.area_um2           = rd(g({'Area_um2','AreaUm2','area_um2'}, NaN));
F.solidity           = rd(g({'Solidity','solidity'}, NaN));
F.eccentricity       = rd(g({'Eccentricity','eccentricity'}, NaN));
F.major_axis_length  = rd(g({'MajorAxisLength','major_axis_length'}, NaN));
F.minor_axis_length  = rd(g({'MinorAxisLength','minor_axis_length'}, NaN));
F.orientation_deg    = rd(g({'OrientationDeg','orientation','Orientation'}, NaN));

% ---------- Bounding box & centroid ----------
bx = g1({'BoundingBoxX','bbox_x','BoundingBox(1)'}, NaN);
by = g1({'BoundingBoxY','bbox_y','BoundingBox(2)'}, NaN);
bw = g1({'BoundingBoxW','bbox_w','BoundingBox(3)'}, NaN);
bh = g1({'BoundingBoxH','bbox_h','BoundingBox(4)'}, NaN);
cx = g1({'CentroidX','centroid_x'}, NaN);
cy = g1({'CentroidY','centroid_y'}, NaN);
F.bounding_box = struct('x',rd(bx),'y',rd(by),'w',rd(bw),'h',rd(bh));
F.centroid     = struct('x',rd(cx),'y',rd(cy));

% ---------- Rotated rectangle ----------
rr_cx = g1({'RotRectCx','rot_cx'}, NaN);
rr_cy = g1({'RotRectCy','rot_cy'}, NaN);
rr_w  = g1({'RotRectW','rot_w'}, NaN);
rr_h  = g1({'RotRectH','rot_h'}, NaN);
rr_a  = g1({'RotRectAngleDeg','rot_angle_deg'}, NaN);
F.rotated_rect = struct('cx',rd(rr_cx),'cy',rd(rr_cy),'w',rd(rr_w),'h',rd(rr_h),'angle_deg',rd(rr_a));

% ---------- Confidence & scores ----------
F.mean_confidence = rd(g({'MeanConfidence','mean_confidence'}, NaN));
F.max_confidence  = rd(g({'MaxConfidence','max_confidence'}, NaN));
F.score           = rd(g({'Score','score'}, NaN));
F.confidence      = rd(g({'confidence','Conf_Region'}, NaN)); % region summary

% ---------- False-positive probability ----------
fp = g1({'false_positive_prob','false_positive_probability'}, NaN);
if isempty(fp), fp = NaN; end
F.false_positive_probability = rd(fp);

% ---------- Optional class_id ----------
classId = g1({'class_id','ClassID','classId'}, []);
if ~isempty(classId) && ~isnan(classId)
    F.class_id = rd(classId);
end

% ---------- Optional image size ----------
if ~isempty(opt.ImageSize)
    F.image_h = opt.ImageSize(1);
    F.image_w = opt.ImageSize(2);
end

% ---------- Optional raw stats dump for debugging ----------
if opt.IncludeRawStats
    F.raw = S; % unrounded, original field names
end

end

% ============================ helpers ============================

function v = local_get(S, nameOrNames, defaultVal)
% Get field value by exact name; supports char/str scalar or cellstr of candidates.
if iscell(nameOrNames)
    v = local_get_any(S, nameOrNames, defaultVal);
    return;
end
name = char(nameOrNames);
if isfield(S, name)
    v = S.(name);
else
    v = defaultVal;
end
end

function v = local_get_any(S, names, defaultVal)
v = [];
for i=1:numel(names)
    n = char(names{i});
    if isfield(S, n)
        v = S.(n);
        return;
    end
end
if isempty(v), v = defaultVal; end
end

function y = local_round(x, nd)
try
    if isempty(x), y = x; return; end
    if isnumeric(x)
        y = round(double(x), nd);
    else
        y = x;
    end
catch
    y = x;
end
end
