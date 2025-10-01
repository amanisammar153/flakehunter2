function p = falsePositivePredict(X, model)
% DETECTOR.FALSEPOSITIVEPREDICT  Predict p(false positive) for each flake.
%
%   p = detector.falsePositivePredict(X, model)
%
% Inputs
%   X      : N x F double feature matrix from detector.flakeFeatures
%            (feature order must match detector.flakeFeatures' canonical order)
%            If X is empty or N==0 -> returns zeros(0,1).
%   model  : [] | filename (.json/.mat) | struct | function_handle
%            - []            -> returns NaNs (caller keeps flakes)
%            - filename      -> auto-load JSON/MAT with fields below
%            - struct        -> with fields described under "Model schema"
%            - function      -> called as p = model(X, names) and must return N x 1
%
% Output
%   p : N x 1 double in [0,1] (NaN if no model)
%
% Model schema (flexible):
%   % Minimal logistic:
%   .coef         : 1xF or Fx1 double (weights)
%   .intercept    : scalar double
%   % Optional names & scaling:
%   .feat_names   : 1xF cellstr  (names expected by the model)
%   .scaler.mean  : 1xF double   (z-score mean)
%   .scaler.std   : 1xF double   (z-score std; will be clamped >= eps)
%   % Optional metadata:
%   .prob_is_fp   : logical (true if logistic outputs P(false-positive);
%                              false if it outputs P(true-positive) so we'll flip)
%   .nan_fill     : 'mean'|'zero'  (how to impute NaNs before scaling; default 'mean' if scaler exists else 'zero')
%
% Notes
% - Canonical feature order is defined by detector.flakeFeatures (17 features).
% - If the model includes .feat_names, we align weights to the canonical names.
% - If the model lacks scaler, we skip standardization.
% - If model is a function handle, we also pass canonical names for convenience.

% -------------------- quick exits & input checks --------------------
if isempty(X)
    p = zeros(0,1); return;
end
if isvector(X)
    X = X(:).'; % make 1xF
end
X = double(X);
N = size(X,1);

% canonical feature names (must match detector.flakeFeatures)
canonNames = canonical_feature_names();  % 1 x F cellstr
F = numel(canonNames);

% -------------------- load/normalize model --------------------
if isempty(model)
    p = nan(N,1); return;
end
if ischar(model) || isstring(model)
    model = load_model_from_file(char(model));
elseif isa(model,'function_handle')
    try
        p = model(X, canonNames); % caller-defined function
        p = clamp01(p);
        return;
    catch ME
        warning('falsePositivePredict:func','Model function failed: %s', ME.message);
        p = nan(N,1); return;
    end
elseif ~isstruct(model)
    warning('falsePositivePredict:type','Unsupported model type. Returning NaN.');
    p = nan(N,1); return;
end

% extract pieces
coef      = get_field_any(model, {'coef','coef_','weights','beta'}, []);
intercept = get_field_any(model, {'intercept','intercept_','bias'}, 0);
featNames = get_field_any(model, {'feat_names','feature_names','features'}, []);
scaler    = struct();
if isfield(model,'scaler'), scaler = model.scaler; end
if isempty(scaler) && isfield(model,'StandardizeParams'), scaler = model.StandardizeParams; end
prob_is_fp = get_field_any(model, {'prob_is_fp','outputs_fp_prob'}, true);
nan_fill   = get_field_any(model, {'nan_fill'}, '');

% validate coef
if isempty(coef)
    warning('falsePositivePredict:model','Model has no coefficients. Returning NaN.');
    p = nan(N,1); return;
end
coef = double(coef(:)).';  % 1 x Fm
Fm = numel(coef);

% align features by name if possible
Xmodel = X;   % N x F
if ~isempty(featNames)
    % Build mapping from model feat names -> canonical
    featNames = cellfun(@char, featNames, 'UniformOutput', false);
    [ok, idxCanon] = ismember(lower(featNames), lower(canonNames));
    if ~all(ok)
        missing = featNames(~ok);
        warning('falsePositivePredict:names','Some model features not recognized: %s', strjoin(missing,', '));
    end
    % Build X in model order (N x Fm)
    Xmodel = nan(N, Fm);
    for j = 1:Fm
        if idxCanon(j) > 0 && idxCanon(j) <= F
            Xmodel(:,j) = X(:, idxCanon(j));
        else
            Xmodel(:,j) = nan; % unknown feature -> NaN
        end
    end
else
    % No names provided: assume same order and size
    if Fm ~= F
        warning('falsePositivePredict:dim','Model feature count (%d) != input (%d). Truncating/padding with NaN.', Fm, F);
        % truncate or pad
        Xmodel = nan(N, Fm);
        K = min(F, Fm);
        Xmodel(:,1:K) = X(:,1:K);
    end
end

% -------------------- impute NaNs --------------------
if isempty(nan_fill)
    if ~isempty(scaler) && isfield(scaler,'mean')
        nan_fill = 'mean';
    else
        nan_fill = 'zero';
    end
end

switch lower(nan_fill)
    case 'mean'
        mu = get_field_any(scaler, {'mean','mu'}, []);
        if isempty(mu) || numel(mu) ~= size(Xmodel,2)
            mu = nanmean(Xmodel, 1);
            mu(~isfinite(mu)) = 0;
        end
        idxNan = isnan(Xmodel);
        if any(idxNan(:)), Xmodel(idxNan) = repmat(mu, N, 1)(idxNan); end %#ok<NASGU>
        % Note: line above uses advanced indexing; expand to be safe:
        if any(idxNan(:))
            MU = repmat(mu, N, 1);
            Xmodel(idxNan) = MU(idxNan);
        end
    case 'zero'
        Xmodel(~isfinite(Xmodel)) = 0;
    otherwise
        Xmodel(~isfinite(Xmodel)) = 0;
end

% -------------------- standardize (optional) --------------------
if ~isempty(scaler) && isfield(scaler,'std') && isfield(scaler,'mean')
    mu = double(scaler.mean(:)).';
    sg = double(scaler.std(:)).';
    if numel(mu) ~= size(Xmodel,2) || numel(sg) ~= size(Xmodel,2)
        % fallback: compute from current batch (not ideal, but safe)
        mu = mean(Xmodel, 1);
        sg = std(Xmodel, 0, 1);
    end
    epsv = 1e-9;
    sg = max(sg, epsv);
    Xstd = (Xmodel - mu) ./ sg;
else
    Xstd = Xmodel;
end

% -------------------- logistic probability --------------------
z = Xstd * coef(:) + double(intercept);
p_model = sigmoid(z);

% ensure it's probability of FALSE positive
if ~prob_is_fp
    p_model = 1 - p_model;
end

p = clamp01(p_model);

end

% ============================= helpers =============================

function names = canonical_feature_names()
% Must match detector.flakeFeatures ordering
names = { ...
 'area_px_log', ...
 'area_um2', ...
 'solidity', ...
 'eccentricity', ...
 'aspect_ratio', ...
 'bbox_fill', ...
 'rotrect_fill', ...
 'mean_confidence', ...
 'max_confidence', ...
 'score', ...
 'conf_per_px', ...
 'conf_region_quantile', ...
 'bbox_mean_conf', ...
 'angle_cos', ...
 'angle_sin', ...
 'centroid_x_norm', ...
 'centroid_y_norm' ...
};
end

function s = load_model_from_file(p)
[~,~,e] = fileparts(p);
switch lower(e)
    case '.json'
        s = jsondecode(fileread(p));
    case '.mat'
        tmp = load(p);
        ks = fieldnames(tmp);
        s = tmp.(ks{1});
    otherwise
        error('falsePositivePredict:ext','Unsupported model file: %s', e);
end
end

function v = get_field_any(S, names, defaultVal)
v = [];
for i = 1:numel(names)
    n = names{i};
    if isfield(S, n)
        v = S.(n);
        return;
    end
end
if isempty(v), v = defaultVal; end
end

function y = sigmoid(x)
y = 1 ./ (1 + exp(-x));
end

function p = clamp01(p)
p = double(p);
p(~isfinite(p)) = NaN;
p = max(0, min(1, p));
end
