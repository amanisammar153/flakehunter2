function run_detection_on_dataset(varargin)
% RUN_DETECTION_ON_DATASET  Batch-run FlakeHunter detection on a folder.
%
% Key fixes in this rewrite:
%   • Default ParamsFile now resolves to repo's:
%       Parameters/GMM_Parameters/<first .json found>
%     (previous default pointed to a non-existent path in this repo)
%   • Uses detector.loadParams so P.ConfThresh is always defined.
%   • Graceful fallbacks: if preprocess/postprocess are absent,
%     the script still produces a mask and simple region CSV.
%
% USAGE
%   run_detection_on_dataset()                           % uses defaults
%   run_detection_on_dataset('DatasetDir','data/imgs')   % choose images
%   run_detection_on_dataset('ParamsFile','Parameters/GMM_Parameters/graphene_90nm.json')
%   run_detection_on_dataset('OutputDir','out','ConfThresh',0.92)
%
% Name-Value options
%   'DatasetDir'   : folder with images (png/jpg/tif/...). Default: Examples/Images if exists, else pwd.
%   'OutputDir'    : where to write results. Default: 'out_detection'.
%   'ParamsFile'   : GMM JSON. Default: auto-detected under Parameters/GMM_Parameters.
%   'ConfThresh'   : [0,1] overrides detection threshold (default from loadParams: 0.60).
%   'StdThresh'    : >=0 Mahalanobis sigma (default from loadParams: 5.0).
%   'UsedChannels' : override used channels (e.g., 'RGB','RG','B'); default empty (use GMM's).
%   'SaveOverlay'  : true|false. Default true (rotated overlay if available; else AABB).
%   'SaveConfMap'  : true|false. Default true (saves as 16-bit PNG).
%   'Verbose'      : true|false. Default true.
%
% Outputs
%   Writes per-image: *_mask.png, *_conf.png, *_overlay.png (optional),
%   and a small *_regions.csv (if postprocess is absent, a minimal CSV).
%
% Notes
%   This script focuses on the detection stage, not training or UI.

% ---------------- args ----------------
ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('DatasetDir',   defaultDatasetDir(), @(s)ischar(s)||isstring(s));
ip.addParameter('OutputDir',    'out_detection', @(s)ischar(s)||isstring(s));
ip.addParameter('ParamsFile',   '', @(s)ischar(s)||isstring(s));
ip.addParameter('ConfThresh',   [], @(x) isempty(x) || (isscalar(x)&&isnumeric(x)&&x>=0&&x<=1));
ip.addParameter('StdThresh',    [], @(x) isempty(x) || (isscalar(x)&&isnumeric(x)&&x>=0));
ip.addParameter('UsedChannels', [], @(s) isempty(s) || ischar(s) || isstring(s));
ip.addParameter('SaveOverlay',  true, @(b)islogical(b)||isscalar(b));
ip.addParameter('SaveConfMap',  true, @(b)islogical(b)||isscalar(b));
ip.addParameter('Verbose',      true, @(b)islogical(b)||isscalar(b));
ip.parse(varargin{:});
opt = ip.Results;

% ---------------- params ----------------
paramsFile = char(opt.ParamsFile);
if isempty(paramsFile)
    paramsFile = defaultGmmJson();
end

P = detector.loadParams( ...
        'ParamsFile',   paramsFile, ...
        'Verbose',      opt.Verbose);

% optional overrides
if ~isempty(opt.ConfThresh),   P.ConfThresh = opt.ConfThresh; end
if ~isempty(opt.StdThresh),    P.StdThresh  = opt.StdThresh;  end
if ~isempty(opt.UsedChannels), P.UsedChannels = char(opt.UsedChannels); P.usedStr = P.UsedChannels; end

if opt.Verbose
    fprintf('[runner] DatasetDir : %s\n', char(opt.DatasetDir));
    fprintf('[runner] OutputDir  : %s\n', char(opt.OutputDir));
    fprintf('[runner] ParamsFile : %s\n', paramsFile);
    fprintf('[runner] ConfThresh : %.4f | StdThresh: %.3f | Used: %s\n', P.ConfThresh, P.StdThresh, P.usedStr);
end

% ---------------- images ----------------
imFiles = listImageFiles(char(opt.DatasetDir));
if isempty(imFiles)
    error('runner:NoImages','No images found under "%s".', char(opt.DatasetDir));
end
ensureDir(char(opt.OutputDir));

% ---------------- pass availability checks ----------------
hasPreprocess   = (exist('detector.preprocess',   'file')==2);
hasPostprocess  = (exist('detector.postprocess',  'file')==2);
hasOverlayFn    = (exist('detector.overlayDetections','file')==2); % optional (we add later in plan)

if opt.Verbose
    fprintf('[runner] preprocess  : %s\n', tfstr(hasPreprocess));
    fprintf('[runner] postprocess : %s\n', tfstr(hasPostprocess));
    fprintf('[runner] overlay     : %s\n', tfstr(hasOverlayFn));
end

% ---------------- process loop ----------------
t0 = tic;
for i = 1:numel(imFiles)
    inPath = imFiles{i};
    [~,stem] = fileparts(inPath);

    if opt.Verbose
        fprintf('  [%3d/%3d] %s ... ', i, numel(imFiles), stem);
    end

    try
        I = imread(inPath);

        % 1) optional preprocessing
        if hasPreprocess
            Icorr = detector.preprocess(I, P);  % assume your preprocess accepts (I,P)
        else
            Icorr = I;
        end

        % 2) inference (adaptive wrapper handles minor auto-tuning)
        OUT = detector.adaptiveInfer(Icorr, P, ...
            'UsedChannels', P.usedStr, ...
            'StdThresh', P.StdThresh, ...
            'ConfThresh', P.ConfThresh);

        % basic artifacts
        confMap = OUT.confMap;
        if isfield(OUT,'mask') && ~isempty(OUT.mask)
            mask = OUT.mask;
        else
            mask = confMap >= P.ConfThresh;
        end

        % 3) post-processing (regions); fallback to a minimal version if not available
        if hasPostprocess
            R = detector.postprocess(mask, confMap, P);  % your existing signature
        else
            R = minimalRegions(mask, confMap);
        end

        % 4) save outputs
        outBase = fullfile(char(opt.OutputDir), stem);
        % mask
        imwrite(uint8(mask)*255, [outBase '_mask.png']);
        % conf map (save as 16-bit to preserve dynamic range)
        if opt.SaveConfMap
            imwrite(im2uint16(mat2gray(confMap)), [outBase '_conf.png']);
        end
        % overlay
        if opt.SaveOverlay
            overlayPng = [outBase '_overlay.png'];
            if hasOverlayFn
                over = detector.overlayDetections(I, R); %#ok<NASGU>
                imwrite(over, overlayPng);
            else
                % simple AABB overlay
                imwrite(drawSimpleOverlay(I, R), overlayPng);
            end
        end
        % regions csv (id, area_px, conf_mean, bbox, centroid)
        writeRegionsCsv([outBase '_regions.csv'], R);

        if opt.Verbose
            fprintf('ok (%d flakes)\n', numel(R));
        end

    catch ME
        if opt.Verbose
            fprintf('ERROR: %s\n', ME.message);
        else
            warning('runner:ImageFailed','%s failed: %s', inPath, ME.message);
        end
    end
end

if opt.Verbose
    fprintf('[runner] done in %.2fs\n', toc(t0));
end

end % function

% ======================== helpers =========================
function p = defaultDatasetDir()
% Prefer Examples/Images if exists, else pwd
cdir = pwd;
cand = fullfile(repoRoot(), 'Examples','Images');
if exist(cand,'dir')==7
    p = cand;
else
    p = cdir;
end
end

function p = defaultGmmJson()
% Find a sensible default under Parameters/GMM_Parameters
root = repoRoot();
gdir = fullfile(root, 'Parameters','GMM_Parameters');
if exist(gdir,'dir')~=7
    error('runner:NoGmmDir','Cannot find Parameters/GMM_Parameters under repo root: %s', root);
end
lst = dir(fullfile(gdir,'*.json'));
if isempty(lst)
    error('runner:NoGmmJson','No .json files found under %s', gdir);
end
% Prefer a graphene/graphite file if present, else first
pick = 1;
for i=1:numel(lst)
    nm = lower(lst(i).name);
    if contains(nm,'graphene') || contains(nm,'graphite')
        pick = i; break;
    end
end
p = fullfile(gdir, lst(pick).name);
end

function root = repoRoot()
% Robustly locate repo root by walking up until we find "Parameters"
this = mfilename('fullpath');
here = fileparts(this);
root = here;
for k=1:6
    if exist(fullfile(root,'Parameters'),'dir')==7
        return;
    end
    nxt = fileparts(root);
    if strcmp(nxt, root), break; end
    root = nxt;
end
% Fallback: two levels up from this file
root = fileparts(fileparts(this));
end

function files = listImageFiles(folder)
ex = lower({'.png','.jpg','.jpeg','.tif','.tiff','.bmp'});
S = [];
for k = 1:numel(ex)
    S = [S; dir(fullfile(folder, ['**/*' ex{k}]))]; %#ok<AGROW>
end
files = arrayfun(@(d) fullfile(d.folder, d.name), S, 'UniformOutput', false);
end

function ensureDir(d)
if exist(d,'dir')~=7
    ok = mkdir(d);
    if ~ok, error('runner:MKDIR','Failed to create output dir: %s', d); end
end
end

function s = tfstr(b)
s = char("no");
if b, s = char("yes"); end
end

function R = minimalRegions(mask, confMap)
% Minimal region extraction if detector.postprocess is unavailable.
CC = bwconncomp(mask, 8);
props = regionprops(CC, confMap, ...
    'Area','BoundingBox','Centroid','PixelIdxList','MeanIntensity');
R = repmat(struct('Area',[],'BoundingBox',[],'Centroid',[], ...
                  'ConfMean',[],'PixelIdxList',[]), numel(props), 1);
for i=1:numel(props)
    R(i).Area        = props(i).Area;
    R(i).BoundingBox = props(i).BoundingBox;
    R(i).Centroid    = props(i).Centroid;
    R(i).ConfMean    = props(i).MeanIntensity;
    R(i).PixelIdxList= []; % keep light
end
end

function writeRegionsCsv(csvPath, R)
fid = fopen(csvPath,'w');
if fid<0, warning('runner:csv','Cannot write %s', csvPath); return; end
fprintf(fid,'id,area_px,conf_mean,bbox_x,bbox_y,bbox_w,bbox_h,centroid_x,centroid_y\n');
for i=1:numel(R)
    bb = R(i).BoundingBox; ct = R(i).Centroid;
    fprintf(fid,'%d,%d,%.6f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n', ...
        i, R(i).Area, R(i).ConfMean, bb(1),bb(2),bb(3),bb(4), ct(1), ct(2));
end
fclose(fid);
end

function over = drawSimpleOverlay(I, R)
% Simple axis-aligned rectangle overlay if overlayDetections is unavailable.
if size(I,3)==1, I = repmat(I,[1 1 3]); end
Iu = im2uint8(mat2gray(I));
over = Iu;
for i=1:numel(R)
    bb = R(i).BoundingBox; % [x y w h]
    over = insertShape(over,'Rectangle',bb,'LineWidth',2);
end
end
