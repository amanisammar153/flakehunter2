function [XYmm, P] = pixelToStage(XYpx, varargin)
% DETECTOR.PIXELTOSTAGE  Map pixel coordinates -> stage coordinates (mm).
%
%   [XYmm, P] = detector.pixelToStage(XYpx, ...
%                 'UmPerPixel', 1, ...
%                 'AffineUmPerPx', [], ...
%                 'Origin', [0 0], ...
%                 'FlipY', false, ...
%                 'ThetaDeg', 0, ...
%                 'StageOffsetMM', [0 0])
%
% Inputs
%   XYpx : N x 2 array of pixel coordinates [x y] (x = column, y = row).
%
% Name–Value options
%   UmPerPixel     : scalar µm/px (isotropic scale). Default 1.
%   AffineUmPerPx  : [] | [ux uy] | [a b c d]
%                    - [ux uy] applies anisotropic scale:  [ux 0; 0 uy] (µm/px)
%                    - [a b c d] is a full 2x2 matrix A (µm/px) mapping px->µm:
%                          [x_um; y_um] = A * [x_px; y_px]
%                    If provided, overrides UmPerPixel.
%   Origin         : [x0 y0] pixel coordinate used as mapping origin
%                    (we subtract this before scale/rotation). Default [0 0].
%   FlipY          : logical. If true, invert Y axis (y := -y) after origin shift.
%                    Useful when image Y increases downwards but stage Y increases upwards.
%   ThetaDeg       : rotation (degrees, +CCW) applied after scale & flip,
%                    around the (shifted) origin. Default 0.
%   StageOffsetMM  : [dx dy] mm to add at the end (stage origin offset). Default [0 0].
%
% Outputs
%   XYmm : N x 2 double, stage coordinates [X_mm Y_mm]
%   P    : struct of parameters actually used (for traceability)
%
% Notes
% - Typical pipeline:
%     1) Shift to desired origin in pixels (e.g., image corner or a calibration mark).
%     2) Flip Y if stage Y axis is opposite to image Y axis.
%     3) Scale pixels -> micrometers (isotropic or affine).
%     4) Rotate by ThetaDeg to align image axes with stage axes.
%     5) Convert µm -> mm and add StageOffsetMM.
% - If both UmPerPixel and AffineUmPerPx are provided, AffineUmPerPx takes precedence.

% -------------------- parse --------------------
ip = inputParser; ip.CaseSensitive=false;
ip.addParameter('UmPerPixel', 1, @(x) isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>0);
ip.addParameter('AffineUmPerPx', [], @(v) isempty(v) || (isnumeric(v)&&(numel(v)==2||numel(v)==4)));
ip.addParameter('Origin', [0 0], @(v) isnumeric(v) && numel(v)==2);
ip.addParameter('FlipY', false, @(b) islogical(b)||isscalar(b));
ip.addParameter('ThetaDeg', 0, @(x) isnumeric(x)&&isscalar(x)&&isfinite(x));
ip.addParameter('StageOffsetMM', [0 0], @(v) isnumeric(v) && numel(v)==2 && all(isfinite(v)));
ip.parse(varargin{:});
opt = ip.Results;

% -------------------- validate & normalize inputs --------------------
XYpx = double(XYpx);
if isempty(XYpx)
    XYmm = zeros(0,2);
    P = local_params(opt);
    return;
end
if size(XYpx,2)~=2
    error('pixelToStage:BadSize','XYpx must be N x 2 [x y] array.');
end

% Parameters
x0y0 = double(opt.Origin(:)).';
flipY = logical(opt.FlipY);
theta = double(opt.ThetaDeg);
offsetMM = double(opt.StageOffsetMM(:)).';

% Build scale/affine matrix (µm per pixel)
if ~isempty(opt.AffineUmPerPx)
    A = double(opt.AffineUmPerPx(:));
    if numel(A)==2
        ux = A(1); uy = A(2);
        Aum = [ux 0; 0 uy];
    else
        Aum = reshape(A, [2 2]);  % [a b; c d]
    end
else
    u = double(opt.UmPerPixel);
    Aum = [u 0; 0 u];
end

% Rotation matrix (CCW)
c = cosd(theta); s = sind(theta);
R = [c -s; s c];

% -------------------- transform --------------------
% 1) shift to origin
XY = XYpx - x0y0;        % px

% 2) flip Y if requested (about the chosen origin)
if flipY
    XY(:,2) = -XY(:,2);
end

% 3) scale px -> µm (affine permitted)
XYum = (Aum * XY.').';   % N x 2

% 4) rotate in µm space
XYumR = (R * XYum.').';  % N x 2

% 5) µm -> mm and add offset
XYmm = XYumR / 1000;     % N x 2
XYmm = XYmm + offsetMM;

% -------------------- pack parameters used --------------------
P = local_params(opt);
P.AffineUmPerPx2x2 = Aum;
P.Rotation2x2      = R;

end

% ============================ helpers ============================

function P = local_params(opt)
P = struct();
P.UmPerPixel    = opt.UmPerPixel;
P.AffineUmPerPx = opt.AffineUmPerPx;
P.Origin        = double(opt.Origin(:)).';
P.FlipY         = logical(opt.FlipY);
P.ThetaDeg      = double(opt.ThetaDeg);
P.StageOffsetMM = double(opt.StageOffsetMM(:)).';
end
