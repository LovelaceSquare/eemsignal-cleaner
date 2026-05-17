classdef DataValidator
    % DataValidator. Input validation for the EEM Signal Cleaner.
    %   Validates EEM data dimensions, algorithm choices, component counts,
    %   iteration limits, tolerances, and other UI-supplied parameters.
    %
    % Authors: Adrian Gomez-Sanchez
    % Date Created: 2026-03-08
    % License: MIT
    % Reviewed by Lovelace's Square team: Yes
    % AI assistance: This code and documentation were prepared with support from
    % OpenAI Codex and reviewed by the author.
    % Version: v 4.1

    methods
        function [valid, msg] = validateEEMData(~, data)
            % validateEEMData  Check that data is numeric and 2D or 3D.
            valid = false;
            msg = '';

            if isempty(data)
                msg = 'Data is empty.';
                return;
            end

            if ~isnumeric(data)
                msg = 'Data must be numeric.';
                return;
            end

            if issparse(data)
                msg = 'Data must be a full numeric array, not sparse.';
                return;
            end

            if ~isreal(data)
                msg = 'Data must be real-valued.';
                return;
            end

            if any(isinf(data(:)))
                msg = 'Data must not contain Inf values.';
                return;
            end

            if ~any(isfinite(data(:)))
                msg = 'Data must contain at least one finite value.';
                return;
            end

            nd = ndims(data);
            sz = size(data);

            if nd == 2
                if sz(1) < 2 || sz(2) < 2
                    msg = 'EEM matrix must be at least 2x2.';
                    return;
                end
                valid = true;
            elseif nd == 3
                if sz(1) < 1
                    msg = '3D data must have at least 1 sample.';
                    return;
                end
                if sz(2) < 2 || sz(3) < 2
                    msg = 'EEM slices must be at least 2x2.';
                    return;
                end
                valid = true;
            else
                msg = sprintf('Data must be 2D or 3D, got %dD.', nd);
            end
        end

        function [valid, msg] = validateSVDComponents(~, numComponents)
            % validateSVDComponents  Check that SVD component count is valid.
            valid = false;
            msg = '';

            if ~isnumeric(numComponents) || ~isscalar(numComponents)
                msg = 'Components must be a numeric scalar.';
                return;
            end

            if numComponents < 1 || floor(numComponents) ~= numComponents
                msg = 'Components must be a positive integer.';
                return;
            end

            valid = true;
        end

        function [valid, msg] = validateMaxComponents(obj, numComponents, maxComponents)
            % validateMaxComponents  Check component count against rank limit.
            [valid, msg] = obj.validateSVDComponents(numComponents);
            if ~valid
                return;
            end

            if numComponents > maxComponents
                valid = false;
                msg = sprintf('Components must be <= %d for the current data shape.', maxComponents);
            end
        end

        function [valid, msg] = validatePositiveInteger(~, value, label)
            % validatePositiveInteger  Check that a parameter is an integer >= 1.
            if nargin < 3 || isempty(label)
                label = 'Value';
            end
            valid = false;
            msg = '';

            if ~isnumeric(value) || ~isscalar(value) || ~isfinite(value)
                msg = sprintf('%s must be a finite numeric scalar.', label);
                return;
            end

            if value < 1 || floor(value) ~= value
                msg = sprintf('%s must be a positive integer.', label);
                return;
            end

            valid = true;
        end

        function [valid, msg] = validatePositiveScalar(~, value, label)
            % validatePositiveScalar  Check that a parameter is finite and > 0.
            if nargin < 3 || isempty(label)
                label = 'Value';
            end
            valid = false;
            msg = '';

            if ~isnumeric(value) || ~isscalar(value) || ~isfinite(value)
                msg = sprintf('%s must be a finite numeric scalar.', label);
                return;
            end

            if value <= 0
                msg = sprintf('%s must be greater than zero.', label);
                return;
            end

            valid = true;
        end

        function [valid, msg] = validateChoice(~, value, allowed, label)
            % validateChoice  Check that a text parameter is in an allowed set.
            if nargin < 4 || isempty(label)
                label = 'Value';
            end
            valid = false;
            msg = '';

            if isstring(value)
                value = char(value);
            end
            if ~ischar(value)
                msg = sprintf('%s must be text.', label);
                return;
            end

            if ~ismember(value, allowed)
                msg = sprintf('%s must be one of: %s.', label, strjoin(allowed, ', '));
                return;
            end

            valid = true;
        end

    end
end
