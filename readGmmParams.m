function G = readGmmParams(jsonFile, varargin)
% DETECTOR.READGMMPARAMS  Load GMM params from a JSON (Python-compatible).
%
% Supports common Python schemas:
%   - means:           KxC or list-of-lists
%   - covariance / covariance_matrix: KxCxC or list-of-lists
%   - invSigma (rare, but supported)
%   - channels / channel_order / usedStr: e.g. ["B","G","R"] or "RGB"
%   - color_radius / radius: C or KxC or CxK
%   - bit_depth / value_range (optional hints for scaling)
%
% Returns struct G with fields:
%   .mu        : C x K (single), in [0,1] domain
%   .invSigma  : C x C x K (single), calibrated to [0,1] domain
%   .radius    : C x K (single), optional, in [0,1] domain
%   .usedStr   : char, subset/permutation of 'RGB' (e.g., 'BGR','RG','R')
%   .meta      : struct with source info (scaleApplied, path, etc.)
%   .C, .K     : convenience sizes
%
% Name-Value (optional)
%   'AssumeBitDepth'    : 'auto' (default) | 8 | 16 | 'unit'
%   'RegularizeEps'     : 1e-8  (added to diag when inverting covariances)
%   'PreferCovariance'  : true  (if invSigma is present too, recompute inv from cov)
%   'UsedChannelsHint'  : [] | 'RGB'|'BGR'|'RG'... (only used if JSON lacks channels)
%   'Verbose'           : true|false
%
% See also: detector.validateGmmParams, detector.inferGMM

% ---------------------- parse args ----------------------
ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('AssumeBitDepth','auto', @(x)ischar(x)||isstring(x)||isscalar(x));
ip.addParameter('RegularizeEps',1e-8, @(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.addParameter('PreferCovariance',true,@(b)islogical(b)||isscalar(b));
ip.addParameter('UsedChannelsHint',[], @(s) isempty(s) || ischar(s) || isstring(s));
ip.addParameter('Verbose',true,@(b)islogical(b)||isscalar(b));
ip.parse(varargin{:});
opt = ip.Results;

jsonFile = char(jsonFile);
if exist(jsonFile,'file')~=2
    error('readGmmParams:NotFound','JSON file not found: %s', jsonFile);
end

% ---------------------- load JSON ----------------------
txt = fileread(jsonFile);
J = jsondecode(txt);
if ~isstruct(J)
    error('readGmmParams:BadJSON','Expected a JSON object at top level.');
end

% ---------------------- extract channels ----------------------
usedStr = [];
if isfield(J,'channels')
    usedStr = normalize_channels(J.channels);
elseif isfield(J,'channel_order')
    usedStr = normalize_channels(J.channel_order);
elseif isfield(J,'usedStr')
    usedStr = normalize_channels(J.usedStr);
elseif ~isempty(opt.UsedChannelsHint)
    usedStr = normalize_channels(opt.UsedChannelsHint);
else
    usedStr = 'RGB'; % safe default; will be validated later
end

% ---------------------- means (mu) ----------------------
mu = [];
candMu = fieldFirst(J, {'mu','mean','means'});
if ~isempty(candMu)
    mu = toNumericArray(candMu);
else
    error('readGmmParams:NoMeans','No "mu"/"mean(s)" field found in JSON.');
end
% mu may come as KxC; we need CxK
if size(mu,1) < size(mu,2) && size(mu,1) <= 4
    % likely KxC; transpose to CxK
    mu = mu.';
end
[C_guess, K_guess] = size(mu);

% ---------------------- covariances / invSigma ----------------------
covMat = [];
invS   = [];
candCov = fieldFirst(J, {'covariance','covariances','covariance_matrix','sigma','sigmas','cov'});
if ~isempty(candCov)
    covMat = toCovStack(candCov, C_guess);
end
if isfield(J,'invSigma')
    invS = toCovStack(J.invSigma, C_guess);
end

% If both provided, prefer cov unless user says otherwise
haveCov = ~isempty(covMat);
haveInv = ~isempty(invS);
if haveCov && haveInv && opt.PreferCovariance
    haveInv = false;  % ignore provided inv; recompute from cov
end

% ---------------------- radius (optional) ----------------------
rad = [];
candRad = fieldFirst(J, {'color_radius','radius','radii'});
if ~isempty(candRad)
    rad = toNumericArray(candRad);
    % allow C, KxC or CxK
    if isvector(rad)
        if numel(rad) ~= C_guess
            warning('readGmmParams:RadiusLen','radius length %d does not match channels %d; ignoring.', numel(rad), C_guess);
            rad = [];
        else
            rad = reshape(rad, C_guess, 1); % C x 1, will expand later
        end
    elseif size(rad,1)==K_guess && size(rad,2)==C_guess
        rad = permute(rad,[2 1]); % -> C x K
    elseif size(rad,1)==C_guess && size(rad,2)==K_guess
        % already C x K
    else
        warning('readGmmParams:RadiusShape','Unrecognized radius shape %s; ignoring.', mat2str(size(rad)));
        rad = [];
    end
end

% ---------------------- scale detection ----------------------
% Target domain is [0,1]. Figure out original numeric scale.
scale = detectScale(mu, J, opt.AssumeBitDepth);
if scale ~= 1
    % scale means/radii to unit
    mu  = single(mu) / scale;
    if ~isempty(rad)
        if size(rad,2)==1, rad = repmat(rad, 1, size(mu,2)); end % expand Cx1 -> CxK
        rad = single(rad) / scale;
    end
end

% ---------------------- build invSigma ----------------------
if haveCov
    % cov given in original domain; we scaled mu to [0,1], so cov_y = cov_x / scale^2
    if scale ~= 1
        covMat = covMat / (scale^2);
    end
    invS = zeros(size(covMat),'single');
    for k = 1:size(covMat,3)
        S = double(symmetrize(covMat(:,:,k)));
        S = S + eye(size(S))*opt.RegularizeEps;
        invS(:,:,k) = single(pinv(S)); % robust to near-singular
    end
elseif haveInv
    % inv given in original domain; for y=x/scale, inv_y = scale^2 * inv_x
    if scale ~= 1
        invS = invS * (scale^2);
    end
    % symmetrize
    for k = 1:size(invS,3)
        invS(:,:,k) = single(symmetrize(invS(:,:,k)));
    end
else
    error('readGmmParams:NoCov','Neither covariance nor invSigma provided in JSON.');
end

% ---------------------- finalize G ----------------------
G = struct();
G.mu       = single(mu);
G.invSigma = single(invS);
if ~isempty(rad)
    if size(rad,2)==1, rad = repmat(rad, 1, size(mu,2)); end
    G.radius = single(rad);
end
G.usedStr  = usedStr;
G.C        = size(G.mu,1);
G.K        = size(G.mu,2);
G.meta     = struct('source',jsonFile, 'scaleApplied', scale, ...
                    'hadCov', haveCov, 'hadInv', haveInv);

% ---------------------- validate & return ----------------------
[G, rep] = detector.validateGmmParams(G, 'UsedChannels', usedStr, 'AllowReorder', true, 'ErrorOnMismatch', true);
if opt.Verbose
    fprintf('[readGmmParams] %s | C=%d K=%d | used="%s" | scale=%.0f%s\n', ...
        basename(jsonFile), G.C, G.K, G.usedStr, scale, tern(rep.reorderApplied,' (reordered)',''));
end

end % function

% ======================= helpers =======================
function s = basename(p)
[~,s,ext] = fileparts(p);
s = [s ext];
end

function out = fieldFirst(S, names)
out = [];
for i=1:numel(names)
    f = names{i};
    if isfield(S, f) && ~isempty(S.(f))
        out = S.(f); return;
    end
end
end

function mu = toNumericArray(x)
% Convert cell/list or numeric to numeric 2D array
if isnumeric(x)
    mu = double(x);
elseif iscell(x)
    try
        mu = cell2mat(cellfun(@(r) reshape(double(r),1,[]), x, 'UniformOutput', false));
    catch
        mu = cell2mat(cellfun(@(r) double(r), x, 'UniformOutput', false));
    end
else
    error('readGmmParams:NotNumeric','Expected numeric or cell array.');
end
mu = squeeze(mu);
end

function Cs = toCovStack(x, Cexp)
% Convert to CxCxK numeric stack
if isnumeric(x)
    A = double(x);
    if ndims(A)==3 && size(A,1)==size(A,2)
        Cs = A; 
    elseif ismatrix(A) && size(A,1)==size(A,2)
        Cs = reshape(A, size(A,1), size(A,2), 1);
    else
        error('readGmmParams:CovShape','Numeric covariance must be CxCxK.');
    end
elseif iscell(x)
    % expect cell{K} of CxC
    K = numel(x);
    Cs = zeros(Cexp, Cexp, K, 'double');
    for k = 1:K
        Ck = double(x{k});
        if ~ismatrix(Ck) || size(Ck,1)~=size(Ck,2)
            error('readGmmParams:CovCell','Each covariance must be CxC (got %s).', mat2str(size(Ck)));
        end
        Cs(:,:,k) = Ck;
    end
else
    error('readGmmParams:CovType','Unsupported covariance container.');
end
% quick C match if provided
if nargin>=2 && ~isempty(Cexp) && size(Cs,1)~=Cexp
    % Allow transpose if it's KxCxC accidentally
    if size(Cs,1)~=size(Cs,2)
        error('readGmmParams:CovDims','Covariance not square on leading dims.');
    end
end
end

function S = symmetrize(S)
S = (S + S.')/2;
end

function u = normalize_channels(ch)
% Accepts "RGB" or {'B','G','R'} or ["r","g","b"]
if ischar(ch) || isstring(ch)
    s = upper(char(ch));
    % Allow commas or spaces
    s = regexprep(s, '[,\s]', '');
    % Validate
    if ~all(ismember(cellstr(num2cell(s)), {'R','G','B'}))
        error('readGmmParams:BadChannels','channels="%s" must be subset of RGB.', s);
    end
    u = s;
elseif iscell(ch) || isa(ch,'string')
    arr = cellstr(upper(string(ch)));
    valid = {'R','G','B'};
    if ~all(ismember(arr, valid)), error('readGmmParams:BadChannels','Invalid channel names in list.'); end
    u = strjoin(arr,'');
else
    error('readGmmParams:BadChannels','Unsupported channel format.');
end
end

function sc = detectScale(mu, J, assume)
% Decide if numbers are unit (0..1), 8-bit (0..255), or 16-bit (0..65535).
if isnumeric(assume)
    if assume==8, sc = 255;
    elseif assume==16, sc = 65535;
    else, sc = 1;
    end
    return;
end
assume = lower(string(assume));
if assume=="unit", sc = 1; return; end

% Hints from JSON
if isfield(J,'bit_depth')
    if J.bit_depth==8, sc = 255; return; end
    if J.bit_depth==16, sc = 65535; return; end
end
if isfield(J,'value_range')
    vr = J.value_range;
    if isnumeric(vr) && numel(vr)>=2
        top = double(vr(2));
        if abs(top-255)<1e-3, sc=255; return; end
        if abs(top-65535)<1e-1, sc=65535; return; end
    end
end

% Heuristic on means magnitude
mx = max(abs(mu(:)));
if mx > 2000, sc = 65535;
elseif mx > 1.5, sc = 255;
else, sc = 1;
end
end

function t = tern(cond,a,b)
if cond, t = a; else, t = b; end
end
