function [idx, objList] = magnificationToIndex(mag, varargin)
% DETECTOR.MAGNIFICATIONTOINDEX  Map objective magnification -> index (1-based).
%
%   [idx, objList] = detector.magnificationToIndex(mag)
%   [idx, objList] = detector.magnificationToIndex(mag, 'ObjectiveMagList',[5 10 20 50 100])
%
% Inputs
%   mag : numeric or char/str (supports '20x', 'x20', 'mag50'); scalar or vector
%
% Name–Value options
%   'ObjectiveMagList' : numeric vector of available objectives (ascending).
%                        Default = [5 10 20 50 100].
%   'CustomMap'        : containers.Map where keys = magnification (numeric) and
%                        values = indices (numeric, 1-based). Overrides list logic.
%   'MatchMode'        : 'nearest' | 'exact'. Default 'nearest'.
%   'Tolerance'        : allowed absolute tolerance for 'exact' mode (default 1e-6).
%
% Outputs
%   idx     : index/indices into the objective list (1-based). NaN if no match.
%   objList : the objective magnification list used for indexing (for reference).
%
% Notes
% - If 'CustomMap' is supplied and contains the key, its mapped index is returned.
% - In 'nearest' mode, the closest objective (by absolute difference) is chosen.
% - In 'exact' mode, a value within 'Tolerance' of a list entry is matched; otherwise NaN.
% - This function is vectorized: you can pass mag = [10 20 200] etc.

ip = inputParser; ip.CaseSensitive = false;
ip.addParameter('ObjectiveMagList', [5 10 20 50 100], @(x) isnumeric(x) && isvector(x) && all(x>0));
ip.addParameter('CustomMap', [], @(x) isempty(x) || isa(x,'containers.Map'));
ip.addParameter('MatchMode', 'nearest', @(s) any(strcmpi(s,{'nearest','exact'})));
ip.addParameter('Tolerance', 1e-6, @(x) isnumeric(x) && isscalar(x) && x>=0);
ip.parse(varargin{:});
opt = ip.Results;

objList = sort(unique(double(opt.ObjectiveMagList(:).')), 'ascend');
modeNearest = strcmpi(opt.MatchMode,'nearest');
tol = double(opt.Tolerance);

% Normalize input (vectorized)
if ischar(mag) || isstring(mag), mag = {mag}; end
if iscell(mag)
    mags = cellfun(@(s) parse_mag_string(s), mag);
else
    mags = double(mag(:));
end

idx = nan(size(mags));

% 1) Try CustomMap if provided
if ~isempty(opt.CustomMap)
    for i = 1:numel(mags)
        m = mags(i);
        if isnan(m), continue; end
        if isKey(opt.CustomMap, m)
            idx(i) = double(opt.CustomMap(m));
        end
    end
end

% 2) For any remaining, use list-based logic
remaining = isnan(idx);
if any(remaining)
    mm = mags(remaining);
    if modeNearest
        % nearest match
        for k = 1:numel(mm)
            [~, j] = min(abs(objList - mm(k)));
            idx( find(remaining,1,'first') - 1 + k ) = j; %#ok<FNDSB>
        end
    else
        % exact-with-tolerance
        for k = 1:numel(mm)
            dif = abs(objList - mm(k));
            j = find(dif <= tol, 1, 'first');
            if ~isempty(j)
                idx( find(remaining,1,'first') - 1 + k ) = j; %#ok<FNDSB>
            else
                % leave as NaN
            end
        end
    end
end

% Reshape to match input
if iscell(mag)
    idx = reshape(idx, size(mag));
else
    idx = reshape(idx, size(mag));
end

end

% ============================ helpers ============================

function m = parse_mag_string(s)
% Parse '20x', 'x20', 'mag50', '  10 ' -> 20, 20, 50, 10
m = NaN;
try
    t = lower(strtrim(char(s)));
    % '20x' or 'x20'
    tok = regexp(t, '(^|\D)([0-9]+(?:\.[0-9]+)?)\s*x(\D|$)', 'tokens', 'once');
    if ~isempty(tok)
        m = str2double(tok{2});
        if isfinite(m), return; end
    end
    tok = regexp(t, '(^|\D)x\s*([0-9]+(?:\.[0-9]+)?)(\D|$)', 'tokens', 'once');
    if ~isempty(tok)
        m = str2double(tok{2});
        if isfinite(m), return; end
    end
    % 'mag50'
    tok = regexp(t, 'mag\s*([0-9]+(?:\.[0-9]+)?)', 'tokens', 'once');
    if ~isempty(tok)
        m = str2double(tok{1});
        if isfinite(m), return; end
    end
    % plain number string
    v = str2double(t);
    if isfinite(v), m = v; end
catch
    m = NaN;
end
end
