function out = saveFlakeCrops(I, stats, outDir, varargin)
% DETECTOR.SAVEFLAKECROPS  Save per-flake image crops with robust naming.
%
%   out = detector.saveFlakeCrops(I, stats, outDir, ...
%           'CropMode','centroid', ...   % 'centroid' | 'bbox'
%           'CropHalfSize',128, ...      % px (used for 'centroid' mode)
%           'Pad', 8, ...                % extra px around bbox in 'bbox' mode
%           'ResizeTo', [], ...          % [] or [H W] to resize crops
%           'Format','png', ...          % 'png'|'jpg'|'tif'
%           'Quality', 95, ...           % for jpg
%           'Prefix','flake', ...        % filename prefix
%           'IncludeMeta', true, ...     % save a small JSON alongside each crop
%           'RoundDigits', 3)            % rounding for meta numbers
%
% Inputs
%   I      : source image (HxW or HxWx3), uint8/uint16/single/double
%   stats  : table from detector.postprocess (after final keep/filter)
%   outDir : destination folder for crops
%
% Output
%   out : struct with fields:
%         .num_crops
%         .paths (cellstr)     % crop image paths
%         .meta_paths (cellstr)% json meta paths (if saved)
%
% File naming:
%   <Prefix>_<id>_cls<cls>_conf<conf>_comp<c>.{ext}
%   - id   = FlakeID (zero-padded to 4)
%   - cls  = class_id if present, otherwise 'NA'
%   - conf = region confidence (q-quantile from postprocess)
%   - c    = Component label if present, otherwise 0

% -------------------- parse --------------------
ip = inputParser; ip.CaseSensitive=false;
ip.addParameter('CropMode','centroid', @(s) any(strcmpi(s,{'centroid','bbox'})));
ip.addParameter('CropHalfSize',128, @(x) isnumeric(x)&&isscalar(x)&&x>0);
ip.addParameter('Pad',8, @(x) isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('ResizeTo',[], @(x) isempty(x) || (isnumeric(x)&&numel(x)==2));
ip.addParameter('Format','png', @(s) any(strcmpi(s,{'png','jpg','jpeg','tif','tiff'})));
ip.addParameter('Quality',95, @(x) isnumeric(x)&&isscalar(x)&&x>=1&&x<=100);
ip.addParameter('Prefix','flake', @(s) ischar(s)||isstring(s));
ip.addParameter('IncludeMeta', true, @(b) islogical(b)||isscalar(b));
ip.addParameter('RoundDigits', 3, @(x) isnumeric(x)&&isscalar(x)&&x>=0);
ip.parse(varargin{:});
opt = ip.Results;

% -------------------- sanitize inputs --------------------
if ~istable(stats)
    error('saveFlakeCrops:BadStats','stats must be a table from postprocess (after filtering).');
end
if ~exist(outDir,'dir'), mkdir(outDir); end
fmt = lower(char(opt.Format));
if strcmp(fmt,'jpeg'), fmt = 'jpg'; end

% normalize image to uint8 for writing (but crop in original dynamic range)
Iwrite = normalize_for_write(I);

[H,W,~] = size(Iwrite);
N = height(stats);
paths = cell(N,1);
meta_paths = cell(N,1);

% convenience getters
gx   = @(name, default) getcol(stats, name, default);
gAny = @(names, default) getcol_any(stats, names, default);

FlakeID     = gx('FlakeID', (1:N).');
Component   = gx('Component', zeros(N,1));
ClassID     = gAny({'class_id','ClassID'}, nan(N,1));
ConfRegion  = gAny({'confidence','Conf_Region'}, nan(N,1));
BBoxX       = gx('BoundingBoxX', nan(N,1));
BBoxY       = gx('BoundingBoxY', nan(N,1));
BBoxW       = gx('BoundingBoxW', nan(N,1));
BBoxH       = gx('BoundingBoxH', nan(N,1));
CentroidX   = gx('CentroidX', nan(N,1));
CentroidY   = gx('CentroidY', nan(N,1));

for i = 1:N
    % ---------- compute crop window ----------
    switch lower(opt.CropMode)
        case 'centroid'
            cx = CentroidX(i); cy = CentroidY(i);
            if any(isnan([cx,cy])) || cx<=0 || cy<=0
                % fallback to bbox center
                cx = BBoxX(i) + BBoxW(i)/2;
                cy = BBoxY(i) + BBoxH(i)/2;
            end
            [x1,y1,x2,y2] = win_from_center(cx, cy, opt.CropHalfSize, H, W);
        otherwise % 'bbox'
            bx = BBoxX(i); by = BBoxY(i); bw = BBoxW(i); bh = BBoxH(i);
            if any(isnan([bx,by,bw,bh])) || bw<=0 || bh<=0
                % fallback to centroid window
                cx = CentroidX(i); cy = CentroidY(i);
                [x1,y1,x2,y2] = win_from_center(cx, cy, opt.CropHalfSize, H, W);
            else
                [x1,y1,x2,y2] = pad_bbox(bx,by,bw,bh,opt.Pad,H,W);
            end
    end

    % ---------- extract crop ----------
    crop = Iwrite(y1:y2, x1:x2, :);

    % optional resize
    if ~isempty(opt.ResizeTo)
        crop = imresize(crop, [opt.ResizeTo(1) opt.ResizeTo(2)], 'nearest');
    end

    % ---------- build filename ----------
    idStr  = sprintf('%04d', safe_num(FlakeID(i), i));
    clsVal = ClassID(i);
    if isnan(clsVal), clsStr = 'NA';
    else, clsStr = sprintf('%g', clsVal);
    end
    confVal = ConfRegion(i); if isnan(confVal), confVal = 0; end
    compVal = Component(i); if isnan(compVal), compVal = 0; end
    fname = sprintf('%s_%s_cls%s_conf%0.3f_comp%d.%s', ...
        char(opt.Prefix), idStr, clsStr, confVal, compVal, fmt);
    fpath = fullfile(outDir, fname);

    % ---------- write image ----------
    switch fmt
        case 'png'
            imwrite(crop, fpath, 'png');
        case 'jpg'
            imwrite(crop, fpath, 'jpg', 'Quality', opt.Quality);
        case {'tif','tiff'}
            imwrite(crop, fpath, 'tif', 'Compression', 'none');
        otherwise
            imwrite(crop, fpath);
    end
    paths{i} = fpath;

    % ---------- optional meta ----------
    if opt.IncludeMeta
        m = struct();
        m.flake_id     = safe_num(FlakeID(i), i);
        m.component    = compVal;
        m.class_id     = ClassID(i);
        m.confidence   = round(confVal, opt.RoundDigits);
        m.window_xyxy  = [x1 y1 x2 y2];
        m.crop_h       = size(crop,1);
        m.crop_w       = size(crop,2);
        m.filename     = fname;
        m.timestamp_utc= char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSSZZZZZ'));
        jpath = fullfile(outDir, sprintf('%s_%s_meta.json', char(opt.Prefix), idStr));
        fid = fopen(jpath,'w'); fwrite(fid, jsonencode(m)); fclose(fid);
        meta_paths{i} = jpath;
    end
end

out = struct('num_crops', N, 'paths', {paths}, 'meta_paths', {meta_paths});
end

% ============================= helpers =============================

function I8 = normalize_for_write(I)
% Convert to uint8 safely for writing crops (preserves visual appearance).
if isa(I,'uint8')
    I8 = I;
elseif isa(I,'uint16')
    I8 = uint8(double(I)/65535*255);
elseif isfloat(I)
    % assume in [0,1] or scale via robust range
    I = double(I);
    lo = prctile(I(:), 0.5);
    hi = prctile(I(:), 99.5);
    if ~isfinite(lo) || ~isfinite(hi) || hi<=lo
        I = max(0,min(1,I));
    else
        I = (I - lo) / max(hi-lo, eps);
        I = max(0,min(1,I));
    end
    I8 = im2uint8(I);
else
    I8 = im2uint8(I);
end
% ensure 3-channel
if ndims(I8)==2
    I8 = repmat(I8,[1 1 3]);
end
end

function [x1,y1,x2,y2] = win_from_center(cx, cy, r, H, W)
if isnan(cx) || isnan(cy)
    cx = W/2; cy = H/2;
end
x1 = max(1, floor(cx - r));
x2 = min(W, ceil(cx + r));
y1 = max(1, floor(cy - r));
y2 = min(H, ceil(cy + r));
end

function [x1,y1,x2,y2] = pad_bbox(bx,by,bw,bh,pad,H,W)
x1 = max(1, floor(bx) - pad);
y1 = max(1, floor(by) - pad);
x2 = min(W, ceil(bx + bw) + pad);
y2 = min(H, ceil(by + bh) + pad);
end

function v = safe_num(x, fallback)
if isempty(x) || ~isfinite(x), v = fallback; else, v = x; end
end

function col = getcol(T, name, defaultVal)
if ismember(name, T.Properties.VariableNames)
    col = T.(name);
else
    col = repmat(defaultVal, height(T), 1);
end
end

function col = getcol_any(T, names, defaultVal)
for i=1:numel(names)
    n = names{i};
    if ismember(n, T.Properties.VariableNames)
        col = T.(n); return;
    end
end
col = repmat(defaultVal, height(T), 1);
end
