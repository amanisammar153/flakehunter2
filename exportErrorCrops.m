function OUT = exportErrorCrops(I, predMask, gtMask, outDir, varargin)
% DETECTOR.EXPORTERRORCROPS  Save crops for FP/FN regions with overlays & JSON.
%
% OUT = detector.exportErrorCrops(I, predMask, gtMask, outDir, ...
%          'MarginPx',8, 'MinAreaPx',20, ...
%          'ColorFP',[1 0 0], 'ColorFN',[0 0.7 1], ...
%          'Alpha',0.35, 'EdgeAlpha',1.0, 'EdgeWidth',1, ...
%          'Prefix','sample', 'SaveJSON',true, ...
%          'SaveMasks',true, 'SaveConf',false, 'ConfMap',[])
%
% Inputs
%   I         : HxWx3 (or HxW) image. uint8/uint16/single/double OK.
%   predMask  : HxW logical predicted mask (1 = predicted flake)
%   gtMask    : HxW logical ground-truth mask (1 = true flake)
%   outDir    : folder to write outputs (created if missing)
%
% Name–Value
%   MarginPx   : padding around bbox for crops (default 8)
%   MinAreaPx  : reject regions smaller than this (default 20)
%   ColorFP    : RGB [0..1] overlay color for FP (default red)
%   ColorFN    : RGB [0..1] overlay color for FN (default cyan-ish)
%   Alpha      : overlay alpha for filled region (default 0.35)
%   EdgeAlpha  : overlay alpha for edges (default 1.0)
%   EdgeWidth  : outline width (default 1)
%   Prefix     : filename prefix (default 'sample')
%   SaveJSON   : write a JSON manifest (default true)
%   SaveMasks  : also save binary crop masks (default true)
%   SaveConf   : save confidence-map crops if ConfMap provided (default false)
%   ConfMap    : HxW numeric conf map in [0,1] for optional saving
%
% Output
%   OUT : struct with paths & counts:
%       .fpCount, .fnCount
%       .fpCrops, .fnCrops  (strings of image paths)
%       .fpMaskCrops, .fnMaskCrops (if saved)
%       .jsonPath (if saved)
%
% Notes
% - FP regions: pred=1 & gt=0.  FN regions: pred=0 & gt=1.
% - Uses 8-connectivity for components.
% - Robust to grayscale input (converted to RGB uint8 for saving).

% ------------------ parse options ------------------
ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('MarginPx',8,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('MinAreaPx',20,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('ColorFP',[1 0 0],@(v)isnumeric(v)&&numel(v)==3);
ip.addParameter('ColorFN',[0 0.7 1],@(v)isnumeric(v)&&numel(v)==3);
ip.addParameter('Alpha',0.35,@(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
ip.addParameter('EdgeAlpha',1.0,@(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
ip.addParameter('EdgeWidth',1,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
ip.addParameter('Prefix','sample',@(s)ischar(s)||isstring(s));
ip.addParameter('SaveJSON',true,@(b)islogical(b)||isscalar(b));
ip.addParameter('SaveMasks',true,@(b)islogical(b)||isscalar(b));
ip.addParameter('SaveConf',false,@(b)islogical(b)||isscalar(b));
ip.addParameter('ConfMap',[],@(x)isnumeric(x)||isempty(x));
ip.parse(varargin{:});
opt = ip.Results;

% ------------------ normalize inputs ------------------
Iu = normalize_image(I);
predMask = logical(predMask);
gtMask   = logical(gtMask);
assert(isequal(size(Iu,1), size(predMask,1)) && isequal(size(Iu,2), size(predMask,2)), ...
    'Image and mask sizes must match.');

[H,W,~] = size(Iu);
if ~isfolder(outDir), mkdir(outDir); end
dirFP  = fullfile(outDir,'FP');   if ~isfolder(dirFP),  mkdir(dirFP);  end
dirFN  = fullfile(outDir,'FN');   if ~isfolder(dirFN),  mkdir(dirFN);  end
dirMsk = fullfile(outDir,'mask'); if opt.SaveMasks && ~isfolder(dirMsk), mkdir(dirMsk); end
dirConf= fullfile(outDir,'conf'); if opt.SaveConf  && ~isfolder(dirConf), mkdir(dirConf); end

% ------------------ derive error masks ------------------
fpMask = predMask & ~gtMask;
fnMask = ~predMask & gtMask;

% ------------------ collect regions ------------------
FP = collect_regions(fpMask, opt.MinAreaPx);
FN = collect_regions(fnMask, opt.MinAreaPx);

% ------------------ write crops ------------------
fpCrops = strings(numel(FP),1);
fnCrops = strings(numel(FN),1);
fpMaskCrops = strings(0,1); fnMaskCrops = strings(0,1);
if opt.SaveMasks, fpMaskCrops = strings(numel(FP),1); fnMaskCrops = strings(numel(FN),1); end

% FP
for i=1:numel(FP)
    [y,x,h,w] = pad_and_clamp(FP(i).bbox, H, W, opt.MarginPx);
    crop = Iu(y:y+h-1, x:x+w-1, :);
    mSub = fpMask(y:y+h-1, x:x+w-1);
    ov   = detector.overlayMask(crop, mSub, ...
            'Alpha',opt.Alpha,'EdgeAlpha',opt.EdgeAlpha,'EdgeWidth',opt.EdgeWidth,'Color',opt.ColorFP);
    name = sprintf('%s_fp_%04d.png', char(opt.Prefix), i);
    outp = fullfile(dirFP, name);
    imwrite(ov, outp);
    fpCrops(i) = string(outp);

    if opt.SaveMasks
        mp = fullfile(dirMsk, strrep(name,'.png','_mask.png'));
        imwrite(uint8(mSub)*255, mp);
        fpMaskCrops(i) = string(mp);
    end
    if opt.SaveConf && ~isempty(opt.ConfMap)
        C = opt.ConfMap(y:y+h-1, x:x+w-1);
        cp = fullfile(dirConf, strrep(name,'.png','_conf.png'));
        imwrite(uint8(max(0,min(1,double(C)))*255), cp);
    end
end

% FN
for i=1:numel(FN)
    [y,x,h,w] = pad_and_clamp(FN(i).bbox, H, W, opt.MarginPx);
    crop = Iu(y:y+h-1, x:x+w-1, :);
    mSub = fnMask(y:y+h-1, x:x+w-1);
    ov   = detector.overlayMask(crop, mSub, ...
            'Alpha',opt.Alpha,'EdgeAlpha',opt.EdgeAlpha,'EdgeWidth',opt.EdgeWidth,'Color',opt.ColorFN);
    name = sprintf('%s_fn_%04d.png', char(opt.Prefix), i);
    outp = fullfile(dirFN, name);
    imwrite(ov, outp);
    fnCrops(i) = string(outp);

    if opt.SaveMasks
        mp = fullfile(dirMsk, strrep(name,'.png','_mask.png'));
        imwrite(uint8(mSub)*255, mp);
        fnMaskCrops(i) = string(mp);
    end
    if opt.SaveConf && ~isempty(opt.ConfMap)
        C = opt.ConfMap(y:y+h-1, x:x+w-1);
        cp = fullfile(dirConf, strrep(name,'.png','_conf.png'));
        imwrite(uint8(max(0,min(1,double(C)))*255), cp);
    end
end

% ------------------ JSON manifest ------------------
jsonPath = "";
if opt.SaveJSON
    manifest = struct();
    manifest.generated_at = char(datetime('now','Format','yyyy-MM-dd''T''HH:mm:ss'));
    manifest.image_size_px = [H W];
    manifest.prefix = char(opt.Prefix);
    manifest.min_area_px = double(opt.MinAreaPx);
    manifest.margin_px = double(opt.MarginPx);

    manifest.false_positives = arrayfun(@(r) region_json(r,'FP'), FP);
    manifest.false_negatives = arrayfun(@(r) region_json(r,'FN'), FN);

    jsonPath = fullfile(outDir, sprintf('%s_error_crops.json', char(opt.Prefix)));
    try
        if exist('utils.jsonencodePretty','file')==2 %#ok<EXIST>
            txt = utils.jsonencodePretty(manifest);
        else
            txt = jsonencode(manifest);
        end
        fid = fopen(jsonPath,'w'); fwrite(fid, txt, 'char'); fclose(fid);
    catch ME
        warning('exportErrorCrops:json','Failed to write JSON manifest: %s', ME.message);
        jsonPath = "";
    end
end

% ------------------ output struct ------------------
OUT = struct();
OUT.fpCount = numel(FP);
OUT.fnCount = numel(FN);
OUT.fpCrops = fpCrops;
OUT.fnCrops = fnCrops;
if opt.SaveMasks
    OUT.fpMaskCrops = fpMaskCrops;
    OUT.fnMaskCrops = fnMaskCrops;
else
    OUT.fpMaskCrops = strings(0,1);
    OUT.fnMaskCrops = strings(0,1);
end
OUT.jsonPath = jsonPath;
end

% ========================= helpers =========================
function Iu = normalize_image(I)
% Convert to uint8 RGB for saving
if isa(I,'uint8')
    Iu = I;
elseif isa(I,'uint16')
    Iu = uint8(double(I)/65535*255);
elseif isa(I,'double') || isa(I,'single')
    mx = max(I(:));
    if mx<=1.001
        Iu = uint8(max(0,min(1,double(I)))*255);
    else
        Iu = uint8(max(0,min(255,double(I))));
    end
else
    Iu = uint8(I);
end
if size(Iu,3)==1, Iu = repmat(Iu,1,1,3); end
end

function R = collect_regions(mask, minAreaPx)
R = struct('bbox',{},'area',{},'centroid',{});
if ~any(mask(:)), return; end
CC = bwconncomp(mask, 8);
S = regionprops(CC,'Area','BoundingBox','Centroid');
if isempty(S), return; end
keep = [S.Area] >= minAreaPx;
S = S(keep);
R = repmat(struct('bbox',[],'area',[],'centroid',[]), numel(S),1);
for i=1:numel(S)
    bb = double(S(i).BoundingBox); % [x y w h]
    R(i).bbox = bb;
    R(i).area = double(S(i).Area);
    R(i).centroid = double(S(i).Centroid);
end
end

function [y,x,h,w] = pad_and_clamp(bb, H, W, pad)
x = max(1, floor(bb(1)-pad));
y = max(1, floor(bb(2)-pad));
x2 = min(W, ceil(bb(1)+bb(3)+pad));
y2 = min(H, ceil(bb(2)+bb(4)+pad));
w = max(0, x2 - x);
h = max(0, y2 - y);
end

function J = region_json(R, typ)
J = struct();
J.type = char(typ);
J.bbox_px = R.bbox;
J.area_px = R.area;
J.centroid_px = R.centroid;
end
