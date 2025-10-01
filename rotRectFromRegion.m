function Rrect = rotRectFromRegion(r, imsz)
% DETECTOR.INTERNAL.ROTRECTFROMREGION  Build a canonical rotated rectangle.
%
% Rrect = detector.internal.rotRectFromRegion(r)
% Rrect = detector.internal.rotRectFromRegion(r, imsz)
%
% Input
%   r     : region struct (one element) produced by regionprops / postprocess.
%           Accepted / inspected fields (in priority order):
%             - RotRect or RotBox (struct or 4x2 polygon)  (preferred if present)
%             - RotBox polygon (Nx2) with 4 corners
%             - Orientation, MajorAxisLength, MinorAxisLength, Centroid (regionprops)
%             - PixelList or PixelIdxList (falls back to PCA-fit)
%             - BoundingBox (fallback to axis-aligned)
%   imsz  : optional [H W] or [H W C] to clip polygon to image bounds.
%
% Output (struct)
%   Rrect.Center   : [x y] (double)
%   Rrect.Size     : [w h] (double) width ~ major axis length, height ~ minor axis length
%   Rrect.Angle    : degrees CCW (convention used by overlayDetections)
%   Rrect.Polygon  : 4x2 [x y] polygon (clockwise) clipped to image bounds
%
% Notes
%   - Center/Size/Angle are chosen so that the polygon corresponds to a rectangle
%     centered at Center, with side lengths Size, rotated by Angle degrees (CCW).
%   - If only PixelList is available, we perform a PCA to estimate orientation and
%     extents. This is not mathematically guaranteed to be the *minimum-area*
%     rectangle (that would require rotating-calipers on convex hull), but it is
%     robust and matches typical regionprops-based orientation usage.
%
% Example:
%   R = regionprops(mask,'Centroid','Orientation','MajorAxisLength','MinorAxisLength');
%   Rrect = detector.internal.rotRectFromRegion(R(1), size(mask));
%
% See also: detector.overlayDetections

% (c) FlakeHunter — helper for overlay & export

if nargin < 2, imsz = []; end

% default output (empty polygon)
Rrect = struct('Center',[NaN NaN],'Size',[NaN NaN],'Angle',NaN,'Polygon',NaN(4,2));

% If caller passed array for imsz, normalize
if ~isempty(imsz)
    if numel(imsz) == 3, imsz = imsz(1:2); end
    imH = imsz(1); imW = imsz(2);
else
    imH = []; imW = [];
end

% 1) If RotRect / RotBox present and structured
if isfield(r,'RotRect') && ~isempty(r.RotRect)
    RR = r.RotRect;
    if isstruct(RR) && all(isfield(RR,{'Center','Size','Angle'}))
        center = double(RR.Center(:).');
        sz     = double(RR.Size(:).');
        ang    = double(RR.Angle);
        poly   = orientedBox(center, sz, ang, [imH imW]);
        Rrect.Center = center;
        Rrect.Size   = sz;
        Rrect.Angle  = ang;
        Rrect.Polygon= poly;
        return;
    end
end

% 2) If RotBox / RotBox polygon supplied (4x2 or Nx2)
if isfield(r,'RotBox') && ~isempty(r.RotBox)
    P = double(r.RotBox);
    if size(P,2) == 2 && size(P,1) >= 4
        % take first 4 corners (expecting 4)
        poly = P(1:4,:);
        % compute center/size/angle from polygon
        [center, sz, ang] = rectFromPoly(poly);
        poly = orientedBox(center, sz, ang, [imH imW]);
        Rrect.Center = center;
        Rrect.Size   = sz;
        Rrect.Angle  = ang;
        Rrect.Polygon= poly;
        return;
    end
end

% 3) If regionprops-style orientation + major/minor available
if all(isfield(r,{'Orientation','MajorAxisLength','MinorAxisLength','Centroid'}))
    ang_deg = -double(r.Orientation); % regionprops gives degrees CCW of major axis, but overlay expects CCW
    % regionprops Major/Minor are lengths of the fitted ellipse; use them as rect size approximations
    w = max(1,double(r.MajorAxisLength));
    h = max(1,double(r.MinorAxisLength));
    center = double(r.Centroid(:).');
    poly = orientedBox(center, [w h], ang_deg, [imH imW]);
    Rrect.Center = center;
    Rrect.Size   = [w h];
    Rrect.Angle  = ang_deg;
    Rrect.Polygon= poly;
    return;
end

% 4) If PixelList is available, estimate with PCA (robust fallback)
if isfield(r,'PixelList') && ~isempty(r.PixelList)
    pts = double(r.PixelList);
    [center, sz, ang, poly] = rectFromPointsPCA(pts, [imH imW]);
    Rrect.Center = center;
    Rrect.Size   = sz;
    Rrect.Angle  = ang;
    Rrect.Polygon= poly;
    return;
end

% 5) If PixelIdxList exists but not PixelList, reconstruct PixelList from idx
if isfield(r,'PixelIdxList') && ~isempty(r.PixelIdxList)
    if ~isempty(imH) && ~isempty(imW)
        [yy,xx] = ind2sub([imH, imW], double(r.PixelIdxList(:)));
        pts = [xx yy];
        [center, sz, ang, poly] = rectFromPointsPCA(pts, [imH imW]);
        Rrect.Center = center;
        Rrect.Size   = sz;
        Rrect.Angle  = ang;
        Rrect.Polygon= poly;
        return;
    end
end

% 6) Last resort → axis-aligned BoundingBox (no rotation)
if isfield(r,'BoundingBox') && ~isempty(r.BoundingBox)
    bb = double(r.BoundingBox); % [x y w h]
    center = [bb(1)+bb(3)/2, bb(2)+bb(4)/2];
    sz     = [bb(3), bb(4)];
    ang    = 0;
    poly   = orientedBox(center, sz, ang, [imH imW]);
    Rrect.Center = center;
    Rrect.Size   = sz;
    Rrect.Angle  = ang;
    Rrect.Polygon= poly;
    return;
end

% nothing matched - return NaN-filled Rrect
return;


%% ---- helper subfunctions ----

function poly = orientedBox(center, sz, angDeg, imsz)
% center [x y], sz [w h], angDeg CCW
w = max(1, double(sz(1))); h = max(1, double(sz(2)));
hx = w/2; hy = h/2;
rect = [-hx -hy; hx -hy; hx hy; -hx hy];  % CCW rectangle around origin
theta = deg2rad(angDeg);
% rotation matrix for CCW in image coords with y down -> flip angle sign
R = [cos(theta) -sin(theta); sin(theta) cos(theta)];
poly = (rect * R') + center;  % each row is [x y]
% ensure 4x2
if size(poly,1) ~= 4, poly = poly(1:4,:); end
% clip to image if provided
if ~isempty(imsz) && all(~isnan(imsz))
    H = imsz(1); W = imsz(2);
    poly(:,1) = min(max(poly(:,1),1), W);
    poly(:,2) = min(max(poly(:,2),1), H);
end
end

function [center, sz, ang] = rectFromPoly(poly)
% poly: Nx2 (at least 4 points). Compute center, size, angle via PCA of corners.
c = mean(poly,1);
pts = poly - c;
[U,S,~] = svd(pts,'econ');
% principal directions
dir1 = U(:,1)';
dir2 = U(:,2)';
% project to get extents
proj1 = pts * dir1';
proj2 = pts * dir2';
w = max(proj1) - min(proj1);
h = max(proj2) - min(proj2);
ang = atan2d(dir1(2), dir1(1)); % degrees CCW
center = c;
sz = [abs(w) abs(h)];
end

function [center, sz, ang, poly] = rectFromPointsPCA(pts, imsz)
% pts: Nx2 array [x y] of pixel centers
if size(pts,1) < 4
    % too small - fallback to bounding box
    minx = min(pts(:,1)); maxx = max(pts(:,1));
    miny = min(pts(:,2)); maxy = max(pts(:,2));
    center = [(minx+maxx)/2, (miny+maxy)/2];
    sz = [max(1,maxx-minx), max(1,maxy-miny)];
    ang = 0;
    poly = orientedBox(center, sz, ang, imsz);
    return;
end

% PCA: subtract centroid
c = mean(pts,1);
X = pts - c;
% covariance
C = (X' * X) / (size(X,1)-1);
[U,S,~] = svd(C);
% principal axis is U(:,1)
dir1 = U(:,1)'; % unit vector
dir2 = U(:,2)';
% project points onto principal axes to get extents
proj1 = X * dir1';
proj2 = X * dir2';
w = max(proj1) - min(proj1);
h = max(proj2) - min(proj2);
% set angle (degrees CCW)
ang = atan2d(dir1(2), dir1(1));
center = c;
sz = [max(1,w), max(1,h)];
poly = orientedBox(center, sz, ang, imsz);
end
end
