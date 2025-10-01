function [O, coords] = markOnOverview(overviewImg, stats, varargin)
% DETECTOR.MARKONOVERVIEW  Mark flakes on an overview/wafer image.
%
%   [O, coords] = detector.markOnOverview(overviewImg, stats, ...
%           'CoordsSource','stage', ...
%           'StageXYmm', [], ...                 % Nx2 stage coords [Xmm Ymm] (optional)
%           'PixelToStage', struct(), ...        % params for detector.pixelToStage
%           'UseStatsCentroids', true, ...
%           ...
%           'OverviewOriginMM', [0 0], ...       % stage coords (mm) that map to:
%           'OverviewOriginPx', [0 0], ...       % overview pixel origin (x0,y0)
%           'OverviewThetaDeg', 0, ...           % rotation stage->overview (+CCW)
%           'OverviewMmPerPx', [], ...           % scalar or [mx my] (mm/px). REQUIRED unless affine is provided.
%           'OverviewAffineMmPerPx', [], ...     % 2x2 (mm/px) matrix (overrides OverviewMmPerPx)
%           ...
%           'MarkerSize', 9, ...
%           'MarkerType', 'plus', ...            % 'plus'|'box'|'dot'
%           'LineWidth', 2, ...
%           'Alpha', 0.35, ...
%           'Label', 'id', ...                   % ''|'id'|'idx'|'comp'
%           'FontSize', 11, ...
%           'Clip', true)
%
% Inputs
%   overviewImg : HxW (gray) or HxWx3 (RGB), any numeric type.
%   stats       : table from detector.postprocess (after filtering).
%
% Outputs
%   O      : RGB uint8 overlay image with markers drawn.
%   coords : struct with fields
%              .stageXY_mm     : Nx2 stage coords used
%              .overviewXY_px  : Nx2 pixel coords on overview
%              .inside         : logical Nx1 (inside image bounds)
%
% Mapping model
%   Given stage coordinates S_mm (relative to any stage origin),
%     d_mm = R(OverviewThetaDeg) * (S_mm - OverviewOriginMM);
%     If OverviewAffineMmPerPx A_mmPerPx (2x2) provided:
%        p_px = OverviewOriginPx + (A_mmPerPx \ d_mm)        % A^-1 * d_mm → px
%     Else if OverviewMmPerPx = [mx,my] or scalar m:
%        scale = diag([mx,my]) (or m*I); p_px = OverviewOriginPx + (scale \ d_mm)
%
% Notes
% - If you already have stage XY in `stats` or externally, pass via 'StageXYmm'.
% - Otherwise we compute stage XY from stats.CentroidX/Y using `PixelToStage`.
% - No external toolboxes required; all drawing done with basic array ops.

% -------------------- parse --------------------
ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('CoordsSource','stage', @(s) any(strcmpi(s,{'stage','pixels'})));
ip.addParameter('StageXYmm', [], @(x) isempty(x) || (isnumeric(x)&&size(x,2)==2));
ip.addParameter('PixelToStage', struct(), @(s) isstruct(s));
ip.addParameter('UseStatsCentroids', true, @(b) islogical(b)||isscalar(b));

% stage->overview mapping
ip.addParameter('OverviewOriginMM', [0 0], @(v) isnumeric(v)&&numel(v)==2);
ip.addParameter('OverviewOriginPx', [0 0], @(v) isnumeric(v)&&numel(v)==2);
ip.addParameter('OverviewThetaDeg', 0, @(x) isnumeric(x)&&isscalar(x));
ip.addParameter('OverviewMmPerPx', [], @(x) isempty(x) || (isnumeric(x)&&(isscalar(x)||numel(x)==2)));
ip.addParameter('OverviewAffineMmPerPx', [], @(x) isempty(x) || (isnumeric(x)&&numel(x)==4));

% style
ip.addParameter('MarkerSize', 9, @(x) isnumeric(x)&&isscalar(x)&&x>=1);
ip.addParameter('MarkerType', 'plus', @(s) any(strcmpi(s,{'plus','box','dot'})));
ip.addParameter('LineWidth', 2, @(x) isnumeric(x)&&isscalar(x)&&x>=1);
ip.addParameter('Alpha', 0.35, @(x) isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
ip.addParameter('Label', 'id', @(s) any(strcmpi(s,{'','id','idx','comp'})));
ip.addParameter('FontSize', 11, @(x) isnumeric(x)&&isscalar(x)&&x>=6);
ip.addParameter('Clip', true, @(b) islogical(b)||isscalar(b));
ip.parse(varargin{:});
opt = ip.Results;

% -------------------- normalize image --------------------
if ndims(overviewImg)==2
    base = repmat(im2uint8(normalize01(overviewImg)), [1 1 3]);
else
    base = im2uint8(normalize01(overviewImg));
end
[H,W,~] = size(base);

% -------------------- pull centroids --------------------
N = height(stats);
if N==0
    O = base; coords = struct('stageXY_mm',zeros(0,2),'overviewXY_px',zeros(0,2),'inside',false(0,1)); return;
end

% compute stage XY if needed
stageXY = [];
if strcmpi(opt.CoordsSource,'stage')
    if ~isempty(opt.StageXYmm)
        stageXY = double(opt.StageXYmm);
        if size(stageXY,1)~=N
            error('markOnOverview:StageXYSize','StageXYmm must be Nx2 to match stats.');
        end
    else
        % from pixel centroids via pixelToStage
        if ~opt.UseStatsCentroids || ~all(ismember({'CentroidX','CentroidY'}, stats.Properties.VariableNames))
            error('markOnOverview:Centroids','stats must include CentroidX/Y or provide StageXYmm.');
        end
        XYpx = [double(stats.CentroidX), double(stats.CentroidY)];
        % defaults if user didn't pass some fields
        ps = struct('UmPerPixel',1,'AffineUmPerPx',[],'Origin',[0 0],'FlipY',false,'ThetaDeg',0,'StageOffsetMM',[0 0]);
        % overwrite with provided fields if present
        fns = fieldnames(opt.PixelToStage);
        for i=1:numel(fns), ps.(fns{i}) = opt.PixelToStage.(fns{i}); end
        [stageXY, ~] = detector.pixelToStage(XYpx, ps);
    end
else
    % 'pixels' → user must provide a direct pixel->overview transform; here we
    % treat stats CentroidX/Y as already in the OVERVIEW pixel frame.
    if ~all(ismember({'CentroidX','CentroidY'}, stats.Properties.VariableNames))
        error('markOnOverview:Pixels','For CoordsSource="pixels", stats needs CentroidX/Y in overview frame.');
    end
    overviewXY = [double(stats.CentroidX) double(stats.CentroidY)];
    % we will skip stage mapping, just draw
    stageXY = nan(N,2);
end

% -------------------- stage -> overview pixels --------------------
if strcmpi(opt.CoordsSource,'stage')
    overviewXY = stage_to_overview_px(stageXY, ...
        opt.OverviewOriginMM, opt.OverviewOriginPx, ...
        opt.OverviewThetaDeg, opt.OverviewMmPerPx, opt.OverviewAffineMmPerPx);
end

% clip if requested
inside = true(N,1);
if opt.Clip
    inside = overviewXY(:,1)>=1 & overviewXY(:,1)<=W & overviewXY(:,2)>=1 & overviewXY(:,2)<=H;
end

% -------------------- draw markers --------------------
O = base;
ms = round(opt.MarkerSize);
lw = round(opt.LineWidth);
alpha = opt.Alpha;

% precompute label strings if needed
lab = strings(N,1);
switch lower(opt.Label)
    case 'id'
        if ismember('FlakeID', stats.Properties.VariableNames)
            lab = string(stats.FlakeID);
        else
            lab = string((1:N).'); %#ok<STRNU>
        end
    case 'idx'
        lab = string((1:N).');
    case 'comp'
        if ismember('Component', stats.Properties.VariableNames)
            lab = string(stats.Component);
        else
            lab = repmat("",N,1);
        end
    otherwise
        lab = repmat("",N,1);
end

for i = 1:N
    if ~inside(i), continue; end
    x = round(overviewXY(i,1)); y = round(overviewXY(i,2));
    switch lower(opt.MarkerType)
        case 'plus'
            O = draw_plus(O, x, y, ms, lw, alpha);
        case 'box'
            O = draw_box(O, x, y, ms, lw, alpha);
        otherwise % 'dot'
            O = draw_dot(O, x, y, ms, alpha);
    end
    if strlength(lab(i))>0
        O = draw_label(O, x+ms+2, y, char(lab(i)), opt.FontSize, alpha);
    end
end

% -------------------- pack coords --------------------
coords = struct();
coords.stageXY_mm    = stageXY;
coords.overviewXY_px = overviewXY;
coords.inside        = inside;

end

% ============================ helpers ============================

function P = normalize01(I)
I = double(I);
if ~isfinite(max(I(:))) || ~isfinite(min(I(:)))
    P = zeros(size(I),'like',I); return;
end
mx = max(I(:)); mn = min(I(:));
if mx==mn
    P = zeros(size(I),'like',I);
else
    P = (I - mn) / (mx - mn);
end
end

function XY = stage_to_overview_px(stageXY, originMM, originPx, thetaDeg, mmPerPx, A_mmPerPx)
% stage XY (mm) -> overview pixels
S = double(stageXY) - double(originMM(:)).';
% rotate
c = cosd(thetaDeg); s = sind(thetaDeg);
R = [c -s; s c];
Sr = (R * S.').';   % N x 2, still in mm
% scale (mm->px)
if ~isempty(A_mmPerPx)
    A = reshape(double(A_mmPerPx(:)),[2 2]); % mm/px matrix
    % px = A^-1 * mm
    XY = (A \ Sr.').';
else
    if isempty(mmPerPx)
        error('markOnOverview:Scale','Provide OverviewMmPerPx or OverviewAffineMmPerPx.');
    end
    if isscalar(mmPerPx), A = diag([mmPerPx mmPerPx]);
    elseif numel(mmPerPx)==2, A = diag(double(mmPerPx(:)));
    else, error('markOnOverview:Scale','OverviewMmPerPx must be scalar or [mx my].');
    end
    XY = (A \ Sr.').';
end
% translate
XY = XY + double(originPx(:)).';
end

% --- drawing primitives (alpha blend to red) ---
function O = blend_at(O, mask, alpha, color)
if size(O,3)==1, O = repmat(O,[1 1 3]); end
R = O(:,:,1); G = O(:,:,2); B = O(:,:,3);
R(mask) = uint8((1-alpha)*double(R(mask)) + alpha*color(1));
G(mask) = uint8((1-alpha)*double(G(mask)) + alpha*color(2));
B(mask) = uint8((1-alpha)*double(B(mask)) + alpha*color(3));
O = cat(3,R,G,B);
end

function O = draw_plus(O, x, y, r, lw, alpha)
[H,W,~] = size(O);
x = max(1,min(W,x)); y = max(1,min(H,y));
mask = false(H,W);
xx = max(1,x-r):min(W,x+r);
yy = max(1,y-r):min(H,y+r);
mask(y, xx) = true;
mask(yy, x) = true;
% thicken
if lw>1
    for k=1:floor(lw/2)
        if y-k>=1, mask(y-k, xx)=true; end
        if y+k<=H, mask(y+k, xx)=true; end
        if x-k>=1, mask(yy, x-k)=true; end
        if x+k<=W, mask(yy, x+k)=true; end
    end
end
O = blend_at(O, mask, alpha, [255 0 0]);
end

function O = draw_box(O, x, y, r, lw, alpha)
[H,W,~] = size(O);
x1 = max(1, x-r); x2 = min(W, x+r);
y1 = max(1, y-r); y2 = min(H, y+r);
mask = false(H,W);
mask(y1:y2, x1:x1+lw-1) = true;
mask(y1:y2, x2-lw+1:x2) = true;
mask(y1:y1+lw-1, x1:x2) = true;
mask(y2-lw+1:y2, x1:x2) = true;
O = blend_at(O, mask, alpha, [255 0 0]);
end

function O = draw_dot(O, x, y, r, alpha)
[H,W,~] = size(O);
[X,Y] = meshgrid(1:W, 1:H);
mask = (X-x).^2 + (Y-y).^2 <= r^2;
O = blend_at(O, mask, alpha, [255 0 0]);
end

% very simple label drawer: draws a small red rectangle and puts text via image pixels
% (toolbox-free, crude). For better text, use insertText if available.
function O = draw_label(O, x, y, txt, fontSize, alpha)
% crude: draw a tiny box next to marker; encode text length as box length
[H,W,~] = size(O);
x = min(max(1,x), W); y = min(max(1,y), H);
w = max(6, min(W-x, 5 + 6*strlength(string(txt))));
h = max(6, min(H-y, fontSize + 4));
mask = false(H,W);
mask(y:min(H,y+h), x:min(W,x+w)) = true;
O = blend_at(O, mask, alpha*0.6, [255 255 255]);
% we won't rasterize glyphs to avoid toolbox deps
end
