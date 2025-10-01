function [MapRGB, coords] = markOnOverviewMap(stats, varargin)
% DETECTOR.MARKONOVERVIEWMAP  Draw detections on a blank stage/wafer map (mm frame).
%
%   [MapRGB, coords] = detector.markOnOverviewMap(stats, ...
%       'StageXYmm', [], ...                 % Nx2 [X_mm Y_mm]; else use stats.StageX_mm/Y
%       'PixelToStage', struct(), ...        % if StageXYmm empty and stats only has pixel centroids
%       'UseStatsCentroids', true, ...
%       ...
%       'MapSizePx', [1200 1600], ...        % [H W] of output raster
%       'StageExtentMM', [], ...             % [xmin xmax ymin ymax] (mm). REQUIRED unless AutoFromData.
%       'AutoFromData', true, ...            % if true, extent auto = data bbox + MarginMM
%       'MarginMM', [2 2], ...               % [mx my] margin around auto extent
%       'MmPerPx', [], ...                   % scalar mm/px. If empty, computed from extent & MapSize.
%       'YAxisUp', false, ...                % false = image coords (y down), true = Cartesian (y up)
%       ...
%       'BgColor', [240 240 240], ...
%       'GridMM', [5 5], ...                 % [dx dy] grid spacing in mm (empty => no grid)
%       'GridColor', [200 200 200], ...
%       'GridLineWidth', 1, ...
%       ...
%       'MarkerType','plus', ...             % 'plus'|'box'|'dot'
%       'MarkerSize', 8, ...
%       'LineWidth', 2, ...
%       'Alpha', 0.8, ...
%       'Label','id', ...                    % ''|'id'|'idx'|'comp'
%       'FontSize', 10, ...
%       'Clip', true)
%
% Inputs
%   stats : table from detector.postprocess (after final filtering). If StageXYmm
%           not supplied, we try fields stats.StageX_mm / stats.StageY_mm, else
%           stats.CentroidX/Y with PixelToStage mapping.
%
% Outputs
%   MapRGB : HxWx3 uint8 overview map with markers & grid
%   coords : struct with fields:
%              .stageXY_mm : Nx2 stage coords used (mm)
%              .mapXY_px   : Nx2 pixel coords on MapRGB
%              .inside     : Nx1 logical (within map bounds)
%              .extent_mm  : [xmin xmax ymin ymax] actually used
%              .mm_per_px  : scalar mm/px used
%
% Notes
% - This is the "no background image" sibling of detector.markOnOverview.
% - Y-axis orientation is controlled by 'YAxisUp' (default false like images).
% - To place detections you *must* provide stage coords one way or another.

ip = inputParser; ip.CaseSensitive=false;

% Inputs / stage coords
ip.addParameter('StageXYmm', [], @(x) isempty(x) || (isnumeric(x)&&size(x,2)==2));
ip.addParameter('PixelToStage', struct(), @(s) isstruct(s));
ip.addParameter('UseStatsCentroids', true, @(b) islogical(b)||isscalar(b));

% Map geometry
ip.addParameter('MapSizePx', [1200 1600], @(v) isnumeric(v)&&numel(v)==2);
ip.addParameter('StageExtentMM', [], @(v) isempty(v) || (isnumeric(v)&&numel(v)==4));
ip.addParameter('AutoFromData', true, @(b) islogical(b)||isscalar(b));
ip.addParameter('MarginMM', [2 2], @(v) isnumeric(v)&&numel(v)==2);
ip.addParameter('MmPerPx', [], @(x) isempty(x) || (isnumeric(x)&&isscalar(x)&&x>0));
ip.addParameter('YAxisUp', false, @(b) islogical(b)||isscalar(b));

% Visuals
ip.addParameter('BgColor', [240 240 240], @(v) isnumeric(v)&&numel(v)==3);
ip.addParameter('GridMM', [5 5], @(v) isempty(v) || (isnumeric(v)&&numel(v)==2));
ip.addParameter('GridColor', [200 200 200], @(v) isnumeric(v)&&numel(v)==3);
ip.addParameter('GridLineWidth', 1, @(x) isnumeric(x)&&isscalar(x)&&x>=1);

ip.addParameter('MarkerType','plus', @(s) any(strcmpi(s,{'plus','box','dot'})));
ip.addParameter('MarkerSize', 8, @(x) isnumeric(x)&&isscalar(x)&&x>=1);
ip.addParameter('LineWidth', 2, @(x) isnumeric(x)&&isscalar(x)&&x>=1);
ip.addParameter('Alpha', 0.8, @(x) isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
ip.addParameter('Label', 'id', @(s) any(strcmpi(s,{'','id','idx','comp'})));
ip.addParameter('FontSize', 10, @(x) isnumeric(x)&&isscalar(x)&&x>=6);
ip.addParameter('Clip', true, @(b) islogical(b)||isscalar(b));
ip.parse(varargin{:});
opt = ip.Results;

H = round(opt.MapSizePx(1)); W = round(opt.MapSizePx(2));
bg  = uint8(reshape(uint8(opt.BgColor),1,1,3));
MapRGB = repmat(bg,[H W 1]);

% ----------- stage coordinates -----------
N = height(stats);
if N==0
    coords = empty_coords(); return;
end

% Try getting stage XY
stageXY = [];
if ~isempty(opt.StageXYmm)
    stageXY = double(opt.StageXYmm);
    if size(stageXY,1)~=N
        error('markOnOverviewMap:StageXYSize','StageXYmm must be Nx2 to match stats.');
    end
elseif all(ismember({'StageX_mm','StageY_mm'}, stats.Properties.VariableNames))
    stageXY = [double(stats.StageX_mm) double(stats.StageY_mm)];
elseif all(ismember({'CentroidX','CentroidY'}, stats.Properties.VariableNames))
    % compute from pixel centroids using PixelToStage mapping
    ps = struct('UmPerPixel',1,'AffineUmPerPx',[],'Origin',[0 0],'FlipY',false,'ThetaDeg',0,'StageOffsetMM',[0 0]);
    fns = fieldnames(opt.PixelToStage);
    for i=1:numel(fns), ps.(fns{i}) = opt.PixelToStage.(fns{i}); end
    XYpx = [double(stats.CentroidX), double(stats.CentroidY)];
    [stageXY, ~] = detector.pixelToStage(XYpx, ps);
else
    error('markOnOverviewMap:NoStage','Provide StageXYmm or stats with StageX_mm/Y_mm or CentroidX/Y + PixelToStage.');
end

% ----------- extent & scale -----------
if ~isempty(opt.StageExtentMM)
    extent = double(opt.StageExtentMM);
else
    if ~opt.AutoFromData
        error('markOnOverviewMap:Extent','StageExtentMM required when AutoFromData=false.');
    end
    xmin = min(stageXY(:,1)); xmax = max(stageXY(:,1));
    ymin = min(stageXY(:,2)); ymax = max(stageXY(:,2));
    mx = abs(opt.MarginMM(1)); my = abs(opt.MarginMM(2));
    extent = [xmin-mx, xmax+mx, ymin-my, ymax+my];
end

% mm/px: either provided or determined from extent & canvas size
if isempty(opt.MmPerPx)
    spanX = extent(2) - extent(0+1);
    spanY = extent(4) - extent(2+1);
    % fit entire extent into map while preserving aspect ratio
    mmPerPxX = spanX / W;
    mmPerPxY = spanY / H;
    mmPerPx = max(mmPerPxX, mmPerPxY); % letterbox if necessary
else
    mmPerPx = double(opt.MmPerPx);
end

% ----------- stage -> map pixel coords -----------
% reference: map pixel (1,1) = top-left. When YAxisUp=true, invert Y so positive Y is up.
xmin = extent(1); xmax = extent(2);
ymin = extent(3); ymax = extent(4);

% mapX = (X - xmin) / mmPerPx
mapX = (stageXY(:,1) - xmin) / mmPerPx;
if opt.YAxisUp
    % y up: y_px = (ymax - Y) / mmPerPx
    mapY = (ymax - stageXY(:,2)) / mmPerPx;
else
    % image style y down: y_px = (Y - ymin) / mmPerPx
    mapY = (stageXY(:,2) - ymin) / mmPerPx;
end

% clip mask
inside = mapX>=1 & mapX<=W & mapY>=1 & mapY<=H;

% ----------- optional grid -----------
if ~isempty(opt.GridMM)
    dx = abs(opt.GridMM(1)); dy = abs(opt.GridMM(2));
    if dx>0 || dy>0
        MapRGB = draw_grid(MapRGB, extent, mmPerPx, opt.YAxisUp, dx, dy, opt.GridColor, opt.GridLineWidth);
    end
end

% ----------- markers -----------
lab = strings(N,1);
switch lower(opt.Label)
    case 'id'
        lab = ismember('FlakeID',stats.Properties.VariableNames) .* string(stats.FlakeID);
        lab(lab=="0") = "";
    case 'idx'
        lab = string((1:N).');
    case 'comp'
        if ismember('Component',stats.Properties.VariableNames)
            lab = string(stats.Component);
        end
    otherwise
        lab(:) = "";
end

ms = round(opt.MarkerSize);
lw = round(opt.LineWidth);
alpha = opt.Alpha;

for i=1:N
    if ~inside(i), continue; end
    x = round(mapX(i)); y = round(mapY(i));
    switch lower(opt.MarkerType)
        case 'plus', MapRGB = draw_plus(MapRGB, x, y, ms, lw, alpha);
        case 'box',  MapRGB = draw_box(MapRGB, x, y, ms, lw, alpha);
        otherwise,   MapRGB = draw_dot(MapRGB, x, y, ms, alpha);
    end
    if strlength(lab(i))>0
        MapRGB = draw_label(MapRGB, x+ms+2, y, char(lab(i)), opt.FontSize, alpha);
    end
end

% ----------- outputs -----------
coords = struct();
coords.stageXY_mm = stageXY;
coords.mapXY_px   = [mapX mapY];
coords.inside     = inside;
coords.extent_mm  = extent;
coords.mm_per_px  = mmPerPx;

end

% ============================ helpers ============================

function C = empty_coords()
C = struct('stageXY_mm',zeros(0,2),'mapXY_px',zeros(0,2),'inside',false(0,1), ...
           'extent_mm',[],'mm_per_px',[]);
end

function I = draw_grid(I, extent, mmPerPx, yUp, dx, dy, color, lw)
[H,W,~] = size(I);
xmin = extent(1); xmax = extent(2);
ymin = extent(3); ymax = extent(4);
% vertical lines at X = k*dx
xk = ceil(xmin/dx)*dx : dx : floor(xmax/dx)*dx;
for x = xk
    px = round( (x - xmin) / mmPerPx );
    I = draw_line(I, [px 1], [px H], color, lw);
end
% horizontal lines at Y = k*dy
yk = ceil(ymin/dy)*dy : dy : floor(ymax/dy)*dy;
for y = yk
    if yUp
        py = round( (ymax - y) / mmPerPx );
    else
        py = round( (y - ymin) / mmPerPx );
    end
    I = draw_line(I, [1 py], [W py], color, lw);
end
end

function O = draw_line(O, p1, p2, color, lw)
% simple Bresenham-ish raster line with thickness lw
[H,W,~] = size(O);
x1=p1(1); y1=p1(2); x2=p2(1); y2=p2(2);
% clamp
x1=max(1,min(W,x1)); x2=max(1,min(W,x2));
y1=max(1,min(H,y1)); y2=max(1,min(H,y2));
% parametric sampling
n = max(abs(x2-x1), abs(y2-y1)) + 1;
xs = round(linspace(x1,x2,n));
ys = round(linspace(y1,y2,n));
mask=false(H,W);
for k=1:n
    x=xs(k); y=ys(k);
    x1b=max(1,x-floor(lw/2)); x2b=min(W,x+floor(lw/2));
    y1b=max(1,y-floor(lw/2)); y2b=min(H,y+floor(lw/2));
    mask(y1b:y2b,x1b:x2b)=true;
end
O = blend_at(O, mask, 0.45, color);
end

function O = blend_at(O, mask, alpha, color)
if size(O,3)==1, O = repmat(O,[1 1 3]); end
color = uint8(color);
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

function O = draw_label(O, x, y, txt, fontSize, alpha)
[H,W,~] = size(O);
x = min(max(1,x), W); y = min(max(1,y), H);
w = max(6, min(W-x, 5 + 6*strlength(string(txt))));
h = max(6, min(H-y, fontSize + 4));
mask = false(H,W);
mask(y:min(H,y+h), x:min(W,x+w)) = true;
O = blend_at(O, mask, alpha*0.6, [255 255 255]);
end
