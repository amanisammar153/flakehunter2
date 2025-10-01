function [G, report] = validateGmmParams(G, varargin)
% DETECTOR.VALIDATEGMMPARAMS  Sanity-check (and optionally reorder) GMM params.
%
% Checks:
%   • Required fields present: mu (C x K), invSigma (C x C x K), usedStr.
%   • Dimensions are consistent; optional radius is C x K if present.
%   • usedStr is a subset/permutation of 'RGB' (uppercased).
%   • invSigma(:,:,k) is symmetric positive definite (SPD) within tolerance.
%   • (Optional) requested UsedChannels is honored by reordering mu/invSigma/radius.
%
% USAGE
%   G = detector.validateGmmParams(G);
%   [G, R] = detector.validateGmmParams(G, 'UsedChannels','RGB', 'AllowReorder',true);
%   ... also validates against an image or an explicit channel count:
%   detector.validateGmmParams(G, 'Image', I)       % infers C from image
%   detector.validateGmmParams(G, 'ImageChannels',3)
%
% Name-Value options
%   'UsedChannels'   : [] (no change) | char/str subset of 'RGB' (e.g., 'RG','B','RGB').
%                      If provided and is a permutation of G.usedStr, parameters are
%                      reordered to match it when AllowReorder==true.
%   'AllowReorder'   : true. If false, mismatch with UsedChannels triggers a warning/error.
%   'ErrorOnMismatch': true. If false, emits warnings instead of errors for non-fatal issues.
%   'Image'          : [] | HxWxC array; used only to validate C.
%   'ImageChannels'  : [] | scalar C; alternative to passing 'Image'.
%   'TolSym'         : 1e-5. Tolerance for symmetry check on invSigma.
%
% Returns
%   G       : validated (and possibly reordered) GMM struct with fields:
%             .mu (C x K), .invSigma (C x C x K), .radius (opt C x K), .usedStr (char)
%             plus .C (channels), .K (components) for convenience.
%   report  : struct with fields: .reorderApplied, .warnings (cellstr), .issues (cellstr)
%
% Notes
% - Reordering is purely a **row/row+col permutation** to align with new UsedChannels.
% - If UsedChannels differs in LETTER SET (e.g., G='RG', ask='RGB'), we error/warn.
% - This function does not rescale or modify numeric values beyond symmetrization.
%
% See also: detector.readGmmParams, detector.inferGMM

% -------------------- parse --------------------
ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('UsedChannels',   [], @(s) isempty(s) || ischar(s) || isstring(s));
ip.addParameter('AllowReorder',   true, @(b)islogical(b)||isscalar(b));
ip.addParameter('ErrorOnMismatch',true, @(b)islogical(b)||isscalar(b));
ip.addParameter('Image',          [], @(x) isempty(x) || ndims(x)>=2);
ip.addParameter('ImageChannels',  [], @(x) isempty(x) || (isscalar(x)&&isnumeric(x)&&x>=1));
ip.addParameter('TolSym',         1e-5, @(x)isnumeric(x)&&isscalar(x)&&x>=0);
ip.parse(varargin{:});
opt = ip.Results;

warns = {};
issues = {};
reorderApplied = false;

% -------------------- required fields --------------------
req = {'mu','invSigma','usedStr'};
for k = 1:numel(req)
    if ~isfield(G, req{k})
        error('validateGmmParams:MissingField','G is missing field "%s".', req{k});
    end
end

% Canonicalize types & shapes
G.usedStr = upper(char(G.usedStr));
mu  = single(G.mu);
iS  = single(G.invSigma);
hasRadius = isfield(G,'radius') && ~isempty(G.radius);
if hasRadius, rad = single(G.radius); else, rad = []; end

% Basic dims
[C, K] = size(mu);
if ndims(iS)~=3 || size(iS,1)~=C || size(iS,2)~=C || size(iS,3)~=K
    error('validateGmmParams:DimMismatch', ...
        'invSigma must be CxCxK matching mu (C=%d,K=%d). Got %dx%dx%d.', ...
        C, K, size(iS,1), size(iS,2), size(iS,3));
end
if hasRadius && ~isequal(size(rad), [C K])
    error('validateGmmParams:RadiusSize', 'radius must be CxK; got %dx%d.', size(rad,1), size(rad,2));
end
if numel(G.usedStr) ~= C
    error('validateGmmParams:ChannelCount', ...
        'usedStr length (%d, "%s") must match mu rows C=%d.', numel(G.usedStr), G.usedStr, C);
end

% usedStr validity (subset of RGB with unique letters)
if ~all(ismember(cellstr(num2cell(G.usedStr)), {'R','G','B'}))
    error('validateGmmParams:BadLetters','usedStr must be subset of ''RGB''. Got "%s".', G.usedStr);
end
if numel(unique(G.usedStr)) ~= numel(G.usedStr)
    error('validateGmmParams:DuplicateLetters','usedStr has duplicate letters: "%s".', G.usedStr);
end

% -------------------- optional image channel check --------------------
Cimg = [];
if ~isempty(opt.ImageChannels)
    Cimg = double(opt.ImageChannels);
elseif ~isempty(opt.Image)
    Cimg = size(opt.Image,3);
end
if ~isempty(Cimg) && Cimg < max( map_used_channels(G.usedStr) )
    msg = sprintf('Image has %d channels; usedStr="%s" requires access up to index %d (RGB space).', ...
        Cimg, G.usedStr, max(map_used_channels(G.usedStr)));
    if opt.ErrorOnMismatch, error('validateGmmParams:ImageChannels', msg);
    else, warns{end+1}=msg; end
end

% -------------------- SPD & symmetry checks --------------------
for k = 1:K
    S = double(iS(:,:,k));
    % symmetrize softly if small asymmetry
    asym = norm(S - S.', 'fro') / max(1,norm(S,'fro'));
    if asym > opt.TolSym
        msg = sprintf('invSigma(:,:,%.0f) asymmetry %.2e > tol %.2e. Symmetrizing.', k, asym, opt.TolSym);
        warns{end+1} = msg;
    end
    S = (S + S.')/2;
    % Attempt Cholesky (SPD)
    [~,p] = chol(S);
    if p>0
        issues{end+1} = sprintf('invSigma(:,:,%.0f) is not SPD (chol failed).', k);
    end
    iS(:,:,k) = single(S);
end

% If any SPD failures, escalate depending on policy
if ~isempty(issues)
    if opt.ErrorOnMismatch
        error('validateGmmParams:NotSPD','%d invSigma slices not SPD. First: %s', numel(issues), issues{1});
    else
        for i=1:numel(issues), warning('validateGmmParams:NotSPD', issues{i}); end
    end
end

% -------------------- optional reordering --------------------
if ~isempty(opt.UsedChannels)
    ask = upper(char(opt.UsedChannels));
    if ~all(ismember(cellstr(num2cell(ask)), {'R','G','B'}))
        error('validateGmmParams:BadAsk','Requested UsedChannels must be subset of ''RGB''. Got "%s".', ask);
    end

    % Same multiset of letters?
    sameSet = isequal(sort(ask), sort(G.usedStr));

    if sameSet && ~strcmp(ask, G.usedStr)
        if opt.AllowReorder
            % compute permutation to go from current order -> asked order
            perm = channel_perm(G.usedStr, ask);  % indices into current rows
            mu  = mu(perm, :);
            iS  = iS(perm, perm, :);
            if hasRadius, rad = rad(perm, :); end
            G.usedStr = ask;
            reorderApplied = true;
        else
            msg = sprintf('UsedChannels differs (G="%s", ask="%s"), but AllowReorder=false.', G.usedStr, ask);
            if opt.ErrorOnMismatch, error('validateGmmParams:NoReorder', msg);
            else, warns{end+1} = msg; end
        end
    elseif ~sameSet
        % different letters (e.g., RG vs RGB). Not reorderable.
        msg = sprintf('Requested UsedChannels "%s" uses a different letter set than G.usedStr "%s".', ask, G.usedStr);
        if opt.ErrorOnMismatch, error('validateGmmParams:SetMismatch', msg);
        else, warns{end+1} = msg; end
    end
end

% -------------------- pack & return --------------------
G.mu       = mu;
G.invSigma = iS;
if hasRadius, G.radius = rad; end
G.C = size(G.mu,1);
G.K = size(G.mu,2);

% report
report = struct('reorderApplied',reorderApplied, 'warnings',{warns}, 'issues',{issues});
if ~isempty(warns)
    for i=1:numel(warns), warning('validateGmmParams:Warn', warns{i}); end %#ok<*WNTAG>
end
end

% ====================== helpers ======================
function idx = map_used_channels(usedStr)
% Map letters in usedStr to 1..3 indices in RGB space.
m = struct('R',1,'G',2,'B',3);
u = upper(char(usedStr));
idx = arrayfun(@(ch) m.(ch), u);
end

function perm = channel_perm(fromStr, toStr)
% Permutation that reorders rows/cols of a matrix from "fromStr" to "toStr".
% Example: from 'BGR' to 'RGB' -> perm = [2 3 1] (rows new order taken from old)
perm = zeros(1, numel(toStr));
for i = 1:numel(toStr)
    ch = toStr(i);
    j = find(fromStr == ch, 1, 'first');
    if isempty(j)
        error('channel_perm:Missing','Channel "%s" not found in source "%s".', ch, fromStr);
    end
    perm(i) = j;
end
end
