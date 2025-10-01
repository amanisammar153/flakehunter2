function Iout = overlayDetections(I, R, varargin)
% DETECTOR.OVERLAYDETECTIONS  Draw detections (rotated boxes + labels) on image.
%
% Iout = detector.overlayDetections(I, R, 'Name',Value, ...)
%
% Inputs
%   I : HxWx(1|3) image, any numeric class.
%   R : struct array of regions (from postprocess). Fields used if present:
%         • RotBox / RotRect (struct or Nx2 polygon)  [optional]
%         • Orientation, MajorAxisLength, MinorAxisLength, Centroid
%         • BoundingBox (fallback if no rotation info)
%         • ConfMean / Confidence / Score  (for coloring/labels, optional)
%         • Area (optional, for color-by-area)
%
% Name-Value Options (all optional; sane defaults)
%   'UseRotated'     : true   % if false → draw axis-aligned BoundingBox
%   'LineWidth'      : 2
%   'Alpha'          : 0.35   % fill opacity (0..1). Set 0 for no fill
%   'DrawEdges'      : true
%   'DrawCentroids'  : false
%   'ShowLabels'     : true
%   'LabelField'     : ''     % e.g., 'id','ConfMean','Area'. '' → auto
%   'TextFormat'     : ''     % sprintf-style, e.g., 'id=%d  p=%.3f'
%   'ColorMode'      : 'fixed'  % 'fixed'|'byConfidence'|'byArea'
%   'FixedColor'     : [0 255 0] % uint8 RGB when ColorMode='fixed'
%   'Colormap'       : []      % [] → parula(256). Accepts Nx3 double [0..1]
%   'ConfidenceField': 'ConfMean'
%   'IdStart'        : 1
%
% Output
%   Iout : RGB uint8 image with overlays.
%
% Notes
% - Rotated box is derived from available fields. If detector.internal.rotRectFromRegion
%   exists, it is used; else we compute PCA from region stats or fall back to AABB.
% - No toolbox required: insertShape/insertText are used when available; otherwise
%   a pure-MATLAB polygon fill/edge fallback is used.

% -------------------- parse --------------------
ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('UseRotated',true,@(x)islogical(x)||isscalar(x));
ip.addParameter('LineWidth',2,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
ip.addParameter('Alpha',0.35,@(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
ip.addParameter('DrawEdges',true,@(x)islogical(x)||isscalar(x));
ip.addParameter('DrawCentroids',false,@(x)islogical(x)||isscalar(x));
ip.addParameter('ShowLabels',true,@(x)islogical(x)||isscalar(x));
ip.addParameter('LabelField','',@(s)ischar(s)||isstring(s));
ip.addParameter('TextFormat','',@(s)ischar(s)||isstring(s));
ip.addParameter('ColorMode','fixed',@(s)any(strcmpi(s,{'fixed','byconfidence','byarea'})));
ip.addParameter('FixedColor',[0 255 0],@(v)isnumeric(v)&&numel(v)==3);
ip.addParameter('Colormap',[],@(m) isempty(m) || (isnumeric(m)&&size(m,2)==3));
ip.addParameter('ConfidenceField','ConfMean',@(s)ischar(s)||isstring(s));
ip.addParameter('IdStart',1,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.parse(varargin{:});
opt = ip.Results;

% -------------------- prep image --------------------
if size(I,3)==1, I = repmat(I,[1 1 3]); end
I8 = im2uint8(mat2gray(I));   % visualize nicely independent of input class
[H,W,~] = size(I8);

% Detect availability of insertShape/insertText
hasInsertShape = (exist('insertShape','file')==2);
hasInsertText  = (exist('insertText','file')==2);

% Build colormap
if isempty(opt.Colormap)
    cmap = parula(256);  % double [0..1]
else
    cmap = double(opt.Colormap);
    if max(cmap(:)) > 1, cmap = cmap/255; end
    cmap = min(max(cmap,0),1);
end

% -------------------- assemble per-region graphics --------------------
Iout = I8;
fillAlpha = opt.Alpha;
lw = round(opt.LineWidth);

for i = 1:numel(R)
    % ---------- choose color ----------
    col = pickColor(R(i), opt, cmap);         % uint8 [r g b]

    % ---------- rotated rect or AABB ----------
    if opt.UseRotated
        poly = getRotPoly(R(i), [H W]);       % Nx2 [x y] vertices (clockwise)
        if isempty(poly)
            % fallback to AABB
            bb = getBBox(R(i), [H W]);
            poly = aabbToPoly(bb);
        end
    else
        bb = getBBox(R(i), [H W]);
        poly = aabbToPoly(bb);
    end

    % ---------- draw fill ----------
    if fillAlpha > 0
        mask = poly2mask(poly(:,1), poly(:,2), H, W);
        Iout = blendMask(Iout, mask, col, fillAlpha);
    end

    % ---------- draw edges ----------
    if opt.DrawEdges
        if hasInsertShape
            Iout = insertShape(Iout,'Polygon', poly(:).', ...
                               'Color', col, 'LineWidth', lw);
        else
            Iout = drawPolygonEdges(Iout, poly, col, lw);
        end
    end

    % ---------- centroid ----------
    if opt.DrawCentroids
        c = getCentroid(R(i));
        if ~isempty(c) && all(isfinite(c))
            if hasInsertShape
                Iout = insertShape(Iout,'FilledCircle', [c(1) c(2) max(1,ceil(2*lw))], ...
                                   'Color', col);
            else
                rr = max(1,ceil(2*lw));
                [yy,xx] = ndgrid(1:H,1:W);
                cmask = (xx-c(1)).^2 + (yy-c(2)).^2 <= rr^2;
                Iout = blendMask(Iout, cmask, col, 1.0);
            end
        end
    end

    % ---------- label ----------
    if opt.ShowLabels
        [txt, anchor] = buildLabel(R(i), i, opt);
        if ~isempty(txt)
            if hasInsertText
                Iout = insertText(Iout, anchor, txt, ...
                                  'BoxOpacity', 0.6, 'TextColor', 'white', ...
                                  'FontSize', max(10, 11+lw), 'AnchorPoint','LeftBottom');
            else
                % No text without insertText; ignore gracefully.
            end
        end
    end
end
end

% ========================== helpers ==========================
function poly = aabbToPoly(bb)
% bb: [x y w h] -> 4x2 polygon (clockwise)
x=bb(1); y=bb(2); w=bb(3); h=bb(4);
poly = [x y; x+w y; x+w y+h; x y+h];
end

function bb = getBBox(r, imsz)
if isfield(r,'BoundingBox') && ~isempty(r.BoundingBox)
    bb = double(r.BoundingBox);
else
    % fallback: whole image (should rarely happen)
    bb = [1 1 imsz(2)-1 imsz(1)-1];
end
% clip within image
bb(1) = max(1, min(bb(1), imsz(2)-1));
bb(2) = max(1, min(bb(2), imsz(1)-1));
bb(3) = max(1, min(bb(3), imsz(2)-bb(1)));
bb(4) = max(1, min(bb(4), imsz(1)-bb(2)));
end

function poly = getRotPoly(r, imsz)
% Try dedicated helper if available
if exist('detector.internal.rotRectFromRegion','file')==2
    RR = detector.internal.rotRectFromRegion(r, imsz);
    poly = RR.Polygon;
    return;
end
% Else, try to build from regionprops fields
poly = [];
hasOrient = isfield(r,'Orientation') && isfield(r,'MajorAxisLength') && ...
            isfield(r,'MinorAxisLength') && isfield(r,'Centroid');
if hasOrient
    ang = -double(r.Orientation);  % regionprops: degrees CCW from x-axis to major axis; negate for image y-down coords
    c   = double(r.Centroid(:)).';
    a   = max(1e-3, double(r.MajorAxisLength));
    b   = max(1e-3, double(r.MinorAxisLength));
    % Use rectangle with sides = [a b] (approximate min-area rectangle)
    poly = orientedBox(c, [a b], ang, imsz);
elseif isfield(r,'RotRect') && ~isempty(r.RotRect) && isstruct(r.RotRect)
    c = double(r.RotRect.Center(:)).';
    sz= double(r.RotRect.Size(:)).';
    ang = double(r.RotRect.Angle);
    poly = orientedBox(c, sz, ang, imsz);
elseif isfield(r,'RotBox') && ~isempty(r.RotBox)
    P = double(r.RotBox);
    if size(P,2)==2 && size(P,1)>=4
        poly = P(1:4,:); % assume 4 corners provided
    end
end
end

function poly = orientedBox(center, sz, angDeg, imsz)
% center [x y], sz [w h], angDeg CCW. Image coords are y-down.
% Build 4 corners, then rotate and translate.
w = sz(1); h = sz(2);
hx = w/2; hy = h/2;
rect = [-hx -hy; hx -hy; hx hy; -hx hy];
theta = -deg2rad(angDeg);     % negate because image y increases downward
R = [cos(theta) -sin(theta); sin(theta) cos(theta)];
poly = (rect * R) + center;
% clip within image bounds softly
poly(:,1) = min(max(poly(:,1),1), imsz(2));
poly(:,2) = min(max(poly(:,2),1), imsz(1));
end

function c = getCentroid(r)
if isfield(r,'Centroid') && ~isempty(r.Centroid)
    c = double(r.Centroid(:)).';
else
    c = [];
end
end

function col = pickColor(r, opt, cmap)
mode = lower(string(opt.ColorMode));
switch mode
    case "fixed"
        c = double(opt.FixedColor);
        if max(c) <= 1, c = c*255; end
        col = uint8(min(max(round(c),0),255));
    case "byconfidence"
        v = getFirstField(r, {char(opt.ConfidenceField),'Confidence','Conf','Score','Prob','ConfMean'}, 0.5);
        idx = max(1, min(size(cmap,1), 1+floor(v* (size(cmap,1)-1))));
        col = uint8(round(cmap(idx,:)*255));
    case "byarea"
        a = getFirstField(r, {'Area','area_px','area'}, 0);
        % simple log scale mapping
        v = 0.5 + 0.5 * tanh( (log1p(double(a)) - 6)/3 ); % maps widely varying areas
        idx = max(1, min(size(cmap,1), 1+floor(v* (size(cmap,1)-1))));
        col = uint8(round(cmap(idx,:)*255));
    otherwise
        col = uint8([0 255 0]);
end
end

function v = getFirstField(S, names, def)
v = def;
for i=1:numel(names)
    f = names{i};
    if isfield(S,f) && ~isempty(S.(f)) && isfinite(S.(f))
        v = double(S.(f)); return;
    end
end
end

function [txt, anchor] = buildLabel(r, idx, opt)
% Compose label text and anchor point (lower-left of polygon bbox)
if ~isempty(opt.TextFormat)
    % User controls the whole string. Provide common tokens.
    tokens = struct();
    tokens.id   = opt.IdStart + idx - 1;
    tokens.p    = getFirstField(r,{char(opt.ConfidenceField),'ConfMean','Confidence','Score'}, NaN);
    tokens.area = getFirstField(r,{'Area','area_px','area'}, NaN);
    tokens.w    = NaN; tokens.h = NaN;
    if isfield(r,'BoundingBox') && ~isempty(r.BoundingBox)
        tokens.w = r.BoundingBox(3); tokens.h = r.BoundingBox(4);
    end
    txt = sprintf(opt.TextFormat, tokens.id, tokens.p, tokens.area, tokens.w, tokens.h);
else
    % Auto: choose a single field or id
    if strlength(opt.LabelField) > 0
        val = getFirstField(r,{char(opt.LabelField)},[]);
        if isempty(val), txt = ''; else, txt = sprintf('%s=%.3g', char(opt.LabelField), val); end
    else
        p = getFirstField(r,{char(opt.ConfidenceField),'ConfMean','Confidence','Score'},[]);
        if ~isempty(p), txt = sprintf('#%d  p=%.3f', opt.IdStart+idx-1, p);
        else,           txt = sprintf('#%d',        opt.IdStart+idx-1);
        end
    end
end
% anchor at polygon's minimum x/y corner
anchor = [];
if isfield(r,'BoundingBox') && ~isempty(r.BoundingBox)
    bb = double(r.BoundingBox);
    anchor = [bb(1) bb(2)+bb(4)];
else
    c = getCentroid(r);
    if ~isempty(c)
        anchor = [max(1,c(1)-10) min(inf,c(2)+10)];
    end
end
end

function Img = blendMask(Img, mask, col, alpha)
% Alpha-blend a solid color onto Img where mask==1
if ~isa(Img,'uint8'), Img = im2uint8(mat2gray(Img)); end
col = double(col(:).'); % 1x3
alpha = double(alpha);
for ch = 1:3
    plane = double(Img(:,:,ch));
    plane(mask) = (1-alpha)*plane(mask) + alpha*col(ch);
    Img(:,:,ch) = uint8(round(plane));
end
end

function J = drawPolygonEdges(J, poly, col, lw)
% Draw polygon edges without insertShape (simple rasterization)
col = uint8(col);
v = [poly; poly(1,:)]; % close
for k=1:size(v,1)-1
    J = drawLine(J, v(k,:), v(k+1,:), col, lw);
end
end

function J = drawLine(J, p1, p2, col, lw)
% Xiaolin Wu-esque thick line rasterization
x1=p1(1); y1=p1(2); x2=p2(1); y2=p2(2);
n = max(2, ceil(hypot(x2-x1, y2-y1)));
xs = linspace(x1,x2,n); ys = linspace(y1,y2,n);
r = max(1, round(lw/2));
[H,W,~]=size(J);
for t=1:n
    cx = round(xs(t)); cy = round(ys(t));
    x0 = max(1, cx-r); x1b = min(W, cx+r);
    y0 = max(1, cy-r); y1b = min(H, cy+r);
    J(y0:y1b, x0:x1b, 1) = col(1);
    J(y0:y1b, x0:x1b, 2) = col(2);
    J(y0:y1b, x0:x1b, 3) = col(3);
end
end
