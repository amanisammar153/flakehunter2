function model = loadFpModel(modelPath)
%DETECTOR.LOADFPMODEL  Load false-positive prediction model.
%   MODEL = DETECTOR.LOADFPMODEL(PATH) loads a false-positive classifier
%   from a .mat or .json file. If the file is missing or invalid,
%   returns [] and prints a warning (pipeline continues without FP model).
%
%   Inputs:
%       modelPath : char/string, path to .mat or .json model file
%
%   Outputs:
%       model     : struct or object usable by detector.falsePositivePredict
%                   or [] if not available
%
%   Example:
%       M = detector.loadFpModel('Models/flake_fp_model.mat');

    % Default: empty model
    model = [];

    % If no path given, just return empty
    if nargin < 1 || isempty(modelPath)
        warning('loadFpModel:NoPath', ...
            'No FP model path provided. Proceeding without FP model.');
        return;
    end

    % Check file existence
    if ~isfile(modelPath)
        warning('loadFpModel:FileNotFound', ...
            'FP model file not found: %s. Proceeding without FP model.', modelPath);
        return;
    end

    % Try to load based on extension
    [~,~,ext] = fileparts(modelPath);
    try
        switch lower(ext)
            case '.mat'
                S = load(modelPath);
                if isfield(S,'model')
                    model = S.model;
                else
                    model = S;
                end

            case '.json'
                txt = fileread(modelPath);
                model = jsondecode(txt);

            otherwise
                warning('loadFpModel:UnsupportedExt', ...
                    'Unsupported FP model format: %s. Expected .mat or .json. Ignoring.', ext);
                return;
        end
    catch ME
        warning('loadFpModel:LoadError', ...
            'Failed to load FP model (%s): %s. Proceeding without.', modelPath, ME.message);
        model = [];
    end

    % Final sanity check
    if isempty(model)
        warning('loadFpModel:EmptyModel', ...
            'FP model at %s is empty or invalid. Proceeding without FP model.', modelPath);
    end
end
