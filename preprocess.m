function Iout = preprocess(Iin, P, varargin)
% DETECTOR.PREPROCESS  Light image preprocessing for detection.
%
% Pipeline (all steps optional, controlled by P or Name-Value args):
%   1) Convert to float [0,1] for internal math (input class preserved at end)
%   2) Flatfield correction: 'none' | 'divide' | 'subtract'
%   3) Post-flatfield clamp  <-- NEW (for Python parity)
%   4) Percentile clip + rescale (optional)
%   5) Gray-world white balance (optional)
%
% Defaults are conservative; if a field isn't present in P, it's skipped.
%
% USAGE
%   Icorr = detector.preprocess(I, P)
%   Icorr = detector.preprocess(I, P, 'PostFlatfieldClamp', [0 230/255])
%
% Recognized fields in P (all optional)
%   .FlatfieldMode        : 'none'|'divide'|'subtract' (default 'none')
%   .Flatfield            : scalar | 1xC | HxWxC flatfield map
%   .FlatfieldEps         : numeric, default 1e-6 (for divide)
%   .ResizeFlatfield      : logical, default true (resize FF to image size)
%   .PostFlatfieldClamp   : [] (off) OR [low high] (0..1 or 0..255)  <-- NEW
%   .ClipPercentiles      : [] (off) OR [low high] in percent (e.g., [1 99])
%   .ClipByChannel        : logical, default false (clip jointly by default)
%   .GrayWorldWB          : logical, default false
%   .ReturnClass          : 'like' (default) | 'single' | 'double' | 'uint8' | 'uint16'
%
% Name-Value overrides are also accepted with the same names above.
%
% Notes
% - If PostFlatfieldClamp values > 1, they're interpreted as 8-bit (0..255).
% - Gray-world WB is applied after clipping; final image is re-clipped to [0,1].
%
% See also: detector.inferGMM

% ---------------- parse & defaults ----------------
D = struct( ...
    'FlatfieldMode',      'none', ...
    'Flatfield',          [], ...
    'FlatfieldEps',       1e-6, ...
    'ResizeFlatfield',    true, ...
    'PostFlatfieldClamp', [], ...
    'ClipPercentiles',    [], ...
    'ClipByChannel',      false, ...
    'GrayWorldWB',        false, ...
    'ReturnClass',        'like' );

P = merge_structs(D, P);              % shallow merge
if ~isempty(varargin)
    P = merge_structs(P, struct(varargin{:}));
end

% ---------------- prep ----------------
inClass = class(Iin);
I = to_unit_float(Iin);               % single in [0,1]
I = ensure_3ch(I);                    % replicate if grayscale

% ---------------- 1) flatfield ----------------
mode = lower(string(P.FlatfieldMode));
switch mode
    case "none"
        % pass
    case {"divide","subtract"}
        FF = P.Flatfield;
        if isempty(FF)
            warning('preprocess:NoFlatfield','FlatfieldMode="%s" but P.Flatfield is empty. Skipping.', mode);
        else
            FF = to_unit_float(FF);
            FF = adapt_flatfield_size(FF, size(I), P.ResizeFlatfield);
            % normalize flatfield so median ~ 1 (stable)
            s = median(FF(:),'omitnan');
            if ~isfinite(s) || s <= 0, s = 1; end
            FF = FF ./ s;

            switch mode
                case "divide"
                    I = I ./ max(FF, P.FlatfieldEps);
                case "subtract"
                    I = I - FF;
            end
        end
    otherwise
        error('preprocess:BadFlatfieldMode','Unknown FlatfieldMode: %s', mode);
end

% ---------------- 2) post-flatfield clamp (NEW) ----------------
if ~isempty(P.PostFlatfieldClamp)
    clamp = double(P.PostFlatfieldClamp(:)).';
    if numel(clamp) ~= 2
        error('preprocess:ClampShape','PostFlatfieldClamp must be [low high].');
    end
    % If values > 1, assume 8-bit units and convert
    if any(clamp > 1.0001)
        clamp = clamp / 255.0;
    end
    clamp = max(0,min(1,clamp));
    if clamp(2) < clamp(1)
        clamp = fliplr(clamp);
    end
    I = min(max(I, clamp(1)), clamp(2));
end

% ---------------- 3) percentile clip + rescale ----------------
if ~isempty(P.ClipPercentiles)
    pr = double(P.ClipPercentiles(:)).';
    if numel(pr) ~= 2 || any(~isfinite(pr)) || pr(1)<0 || pr(2)>100 || pr(1)>=pr(2)
        error('preprocess:BadPercentiles','ClipPercentiles must be [low high] with 0<=low<high<=100.');
    end

    if P.ClipByChannel
        for c = 1:size(I,3)
            v = I(:,:,c);
            lo = prctile(v(:), pr(1));
            hi = prctile(v(:), pr(2));
            if hi <= lo, continue; end
            v = (v - lo) / (hi - lo);
            I(:,:,c) = min(max(v,0),1);
        end
    else
        v = I(:);
        lo = prctile(v, pr(1));
        hi = prctile(v, pr(2));
        if hi > lo
            I = (I - lo) / (hi - lo);
            I = min(max(I,0),1);
        end
    end
end

% ---------------- 4) gray-world white balance ----------------
if isfield(P,'GrayWorldWB') && P.GrayWorldWB
    m = squeeze(mean(mean(I,1,'omitnan'),2,'omitnan'));   % 3x1
    if ~all(m>0)
        m(m<=0) = mean(m(m>0),'omitnan');
    end
    target = mean(m,'omitnan');
    gains = target ./ m(:);
    gains(~isfinite(gains)) = 1;
    for c = 1:3
        I(:,:,c) = I(:,:,c) * gains(c);
    end
    I = min(max(I,0),1);  % re-clip
end

% ---------------- finalize & return ----------------
Iout = cast_from_unit(I, P.ReturnClass, inClass);

end % function

% ====================== helpers ======================
function S = merge_structs(A,B)
S = A;
if ~isstruct(B), return; end
fn = fieldnames(B);
for i=1:numel(fn)
    S.(fn{i}) = B.(fn{i});
end
end

function I = to_unit_float(I)
% Convert to single [0,1] safely
if isa(I,'uint8')
    I = single(I)/255;
elseif isa(I,'uint16')
    I = single(I)/65535;
elseif isfloat(I)
    I = single(I);
    % assume already 0..1; clip hard just in case
    I = min(max(I,0),1);
else
    I = im2single(I); % handles logical etc.
end
end

function I = ensure_3ch(I)
if ndims(I)==2 || size(I,3)==1
    I = repmat(I,1,1,3);
end
end

function FF = adapt_flatfield_size(FF, szI, doResize)
[H,W,~] = size(I_dummy(szI)); %#ok<NASGU>
if isscalar(FF)
    FF = repmat(single(FF), szI(1), szI(2), 3);
elseif isvector(FF) && numel(FF)==3
    FF = reshape(single(FF),1,1,3);
    FF = repmat(FF, szI(1), szI(2), 3);
else
    % FF is an image
    if doResize
        if size(FF,1)~=szI(1) || size(FF,2)~=szI(2)
            FF = imresize(FF, [szI(1) szI(2)], 'bilinear');
        end
    else
        if size(FF,1)~=szI(1) || size(FF,2)~=szI(2)
            error('preprocess:FFsize','Flatfield size %dx%dx%d does not match image %dx%dx%d.', ...
                size(FF,1),size(FF,2),size(FF,3), szI(1),szI(2),szI(3));
        end
    end
    if size(FF,3)==1
        FF = repmat(FF,1,1,3);
    end
end
FF = to_unit_float(FF);
end

function I = cast_from_unit(I, ret, inClass)
switch lower(char(ret))
    case 'like'
        switch inClass
            case 'uint8',  I = im2uint8(I);
            case 'uint16', I = im2uint16(I);
            case {'single','double'}
                I = cast(I, inClass);
            otherwise, I = im2single(I);
        end
    case 'single'
        I = single(I);
    case 'double'
        I = double(I);
    case 'uint8'
        I = im2uint8(I);
    case 'uint16'
        I = im2uint16(I);
    otherwise
        warning('preprocess:ReturnClass','Unknown ReturnClass=%s, using ''like''.', string(ret));
        I = cast_from_unit(I, 'like', inClass);
end
end

function X = I_dummy(szI)
% helper to let adapt_flatfield_size access szI via size()
X = zeros(szI(1),szI(2),szI(3),'single');
end
