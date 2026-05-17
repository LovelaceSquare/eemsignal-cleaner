classdef EEMCleaner < matlab.apps.AppBase
    % EEMCLEANER  EEM Cleaner: interactive scattering removal and imputation.
    %
    %   GUI for removing Rayleigh/Raman scattering from Excitation-Emission
    %   Matrix (EEM) fluorescence data. Supports 2D [emission x excitation]
    %   and 3D [samples x emission x excitation] arrays.
    %
    %   Interactive drawing tools (freehand brush, straight lines, insert
    %   zeros) let the user paint scattering regions directly on the EEM
    %   heatmap. Masked pixels are then filled using one of:
    %
    %     - Replace with NaN
    %     - Interpolation (default pchip, Bahram et al., 2006)
    %     - SVD imputation (iterative truncated SVD, unfolded for 3D)
    %     - PARAFAC-ALS (trilinear, non-negative FNNLS, NaN-aware)
    %     - O-ALS (orthogonalized ALS, NaN-aware)
    %     - MCR-ALS (bilinear, non-negative FNNLS, NaN-aware)
    %
    %   Additional features:
    %     - Insert zeros tool to stabilize PARAFAC (Thygesen et al., 2004)
    %     - Auto-detect Rayleigh/Raman scattering from wavelength axes
    %     - Sample-by-sample inspection for 3D EEM cubes
    %     - Multi-criteria component estimation (scree, Malinowski, broken stick)
    %     - Mask import/export with stroke metadata for full reconstruction
    %
    %   Architecture: MATLAB AppBase + uihtml (HTML/JS frontend, MATLAB backend)
    %
    %   Usage:
    %       app = EEMCleaner();
    %       app = EEMCleaner(data);
    %
    %   Inputs:
    %       data - 2D [emission x excitation] or 3D [samples x emission x
    %              excitation] numeric array
    %
    %   Public API:
    %       app.setInputData(data)    - Load data programmatically
    %       app.getData()             - Retrieve cleaned data
    %
    %   References:
    %     - Bro, R. (1997). PARAFAC. Tutorial and applications.
    %       Chemom. Intell. Lab. Syst. 38(2), 149-171. doi:10.1016/S0169-7439(97)00032-4
    %     - Bro, R. & De Jong, S. (1997). A fast non-negativity-constrained
    %       least squares algorithm. J. Chemom. 11(5), 393-401.
    %       doi:10.1002/(SICI)1099-128X(199709/10)11:5<393::AID-CEM483>3.0.CO;2-L
    %     - Stedmon, C.A. & Bro, R. (2008). Characterizing dissolved organic
    %       matter fluorescence with parallel factor analysis: a tutorial.
    %       Limnol. Oceanogr. Methods 6, 572-579. doi:10.4319/lom.2008.6.572
    %     - Tomasi, G. & Bro, R. (2005). PARAFAC and missing values.
    %       Chemom. Intell. Lab. Syst. 75(2), 163-180. doi:10.1016/j.chemolab.2004.07.003
    %     - de Juan, A. & Tauler, R. (2006). Multivariate Curve Resolution
    %       (MCR) from 2000: progress in concepts and applications.
    %       Crit. Rev. Anal. Chem. 36(3-4), 163-176. doi:10.1080/10408340600970005
    %     - Bahram, M. et al. (2006). Handling of Rayleigh and Raman scatter
    %       for PARAFAC modeling of fluorescence data using interpolation.
    %       J. Chemom. 20(3-4), 99-105. doi:10.1002/cem.978
    %     - Thygesen, L.G. et al. (2004). Stabilizing the PARAFAC decomposition
    %       of fluorescence spectra by insertion of zeros outside the data area.
    %       Chemom. Intell. Lab. Syst. 71(2), 97-106. doi:10.1016/j.chemolab.2003.12.012
    %     - Rinnan, A. & Andersen, C.M. (2005). Handling of first-order Rayleigh
    %       scatter in PARAFAC modelling of fluorescence excitation-emission data.
    %       Chemom. Intell. Lab. Syst. 76(1), 91-99. doi:10.1016/j.chemolab.2004.09.009
    %     - Murphy, K.R. et al. (2013). Fluorescence spectroscopy and
    %       multi-way techniques. PARAFAC. Anal. Methods 5(23), 6557-6566. doi:10.1039/C3AY41160E
    %     - Gomez-Sanchez, A. et al. (2024). Solving the missing value problem
    %       in PCA by Orthogonalized-Alternating Least Squares (O-ALS).
    %       Chemom. Intell. Lab. Syst. 250, 105153. doi:10.1016/j.chemolab.2024.105153
    %     - Malinowski, E.R. (1977). Determination of the number of factors
    %       and the experimental error in a data matrix. Anal. Chem. 49(4), 612-617.
    %       doi:10.1021/ac50012a027
    %
    %   See also: EEMCleanerCore, DataValidator
    %
    % Authors: Adrian Gomez-Sanchez
    % Date Created: 2026-03-08
    % License: MIT
    % Reviewed by Lovelace's Square team: Yes
    % AI assistance: This code and documentation were prepared with support from
    % OpenAI Codex and reviewed by the author.
    % Version: v 4.1

    % -----------------------------------------------------------------
    %  Properties
    % -----------------------------------------------------------------
    properties (Access = public)
        UIFigure            matlab.ui.Figure
        HTMLComponent       matlab.ui.control.HTML
    end

    properties (Access = public)
        OriginalData        double  = []
        CorrectedData       double  = []
        IsCube              logical = false
        NumSamples          double  = 0
        NumEm               double  = 0
        NumEx               double  = 0
        CurrentSample       double  = 1
        ShowMean            logical = false
        DataLoaded          logical = false
        EmissionAxis        double  = []   % Emission wavelengths (nm), length nEm
        ExcitationAxis      double  = []   % Excitation wavelengths (nm), length nEx
        LastMask            logical = logical([])  % Last applied mask (nEm x nEx)
    end

    properties (Access = private)
        Cleaner                        % EEMCleanerCore instance
        Validator                      % DataValidator instance
        TimestampCounter    double = 0
    end

    % -----------------------------------------------------------------
    %  Component initialisation  (AppBase pattern)
    % -----------------------------------------------------------------
    methods (Access = private)

        function createComponents(app)
            screenSize = get(0, 'ScreenSize');
            figWidth  = min(1200, round(screenSize(3) * 0.8));
            figHeight = min(800,  round(screenSize(4) * 0.85));

            app.UIFigure = uifigure('Visible', 'off');
            app.UIFigure.Name            = 'EEM Cleaner';
            app.UIFigure.Position        = [100 100 figWidth figHeight];
            app.UIFigure.Color           = [0.15 0.15 0.15];
            app.UIFigure.AutoResizeChildren = 'off';
            app.UIFigure.CloseRequestFcn = createCallbackFcn(app, @closeRequest, true);
            app.UIFigure.SizeChangedFcn  = createCallbackFcn(app, @figureResized, true);

            htmlPath = fullfile(fileparts(mfilename('fullpath')), ...
                'ui', 'eem_signal_cleaner_ui.html');

            app.HTMLComponent = uihtml(app.UIFigure, ...
                'HTMLSource',      htmlPath, ...
                'Position',        [1 1 figWidth figHeight], ...
                'DataChangedFcn',  createCallbackFcn(app, @HTMLDataChanged, true));

            app.UIFigure.Visible = 'on';
            app.UIFigure.WindowState = 'maximized';
        end

        function initializeBusinessLogic(app)
            modulePath = fileparts(mfilename('fullpath'));
            addpath(fullfile(modulePath, 'business_logic'));
            app.Cleaner   = EEMCleanerCore();
            app.Validator = DataValidator();
        end
    end

    % -----------------------------------------------------------------
    %  Constructor / startup
    % -----------------------------------------------------------------
    methods (Access = public)

        function app = EEMCleaner(inputData)
            app.createComponents();
            app.initializeBusinessLogic();
            registerApp(app, app.UIFigure);
            runStartupFcn(app, @startupFcn);

            if nargin >= 1 && ~isempty(inputData)
                app.setInputData(double(inputData));
            end

            if nargout == 0
                clear app
            end
        end

        function delete(app)
            if ~isempty(app.UIFigure) && isvalid(app.UIFigure)
                delete(app.UIFigure);
            end
        end
    end

    methods (Access = private)

        function startupFcn(app)
            movegui(app.UIFigure, 'center');
            pause(0.3);
            app.updateHTMLStatus('info', 'Ready. Load EEM data to begin.');
        end

        function figureResized(app, ~)
            if isempty(app.HTMLComponent) || ~isvalid(app.HTMLComponent)
                return;
            end
            pos = app.UIFigure.Position;
            app.HTMLComponent.Position = [1 1 pos(3) pos(4)];
        end
    end

    % -----------------------------------------------------------------
    %  HTML DataChanged handler
    % -----------------------------------------------------------------
    methods (Access = private)

        function HTMLDataChanged(app, ~)
            data = app.HTMLComponent.Data;
            if isempty(data) || ~isstruct(data)
                return;
            end
            if isfield(data, 'source') && strcmp(data.source, 'matlab')
                return;
            end
            if ~isfield(data, 'action')
                return;
            end

            switch data.action
                case 'load_data'
                    app.sendVarListToHTML();

                case 'load_variable'
                    app.loadSelectedVariable(data.varName);

                case 'apply_drawn_mask'
                    app.applyDrawnMask(data);

                case 'import_mask'
                    app.importMask();

                case 'load_mask_variable'
                    app.loadSelectedMask(data.varName);

                case 'load_axes'
                    app.sendAxesVarList();

                case 'set_axes'
                    app.loadAxesVariables(data);

                case 'set_sample'
                    app.setCurrentSample(data.sampleIndex);

                case 'set_mean'
                    app.setMeanView();

                case 'detect_axes'
                    app.detectScatteringFromAxes(data);

                case 'estimate_components'
                    app.estimateComponents(data);

                case 'export'
                    app.exportData();

                case 'do_export'
                    maskName = '';
                    maskFlat = [];
                    maskInfo = '';
                    if isfield(data, 'maskName')
                        maskName = char(data.maskName);
                    end
                    if isfield(data, 'mask')
                        maskFlat = double(data.mask);
                    end
                    if isfield(data, 'maskInfo')
                        maskInfo = char(data.maskInfo);
                    end
                    app.exportData(data.varName, maskName, maskFlat, maskInfo);

            end
        end
    end

    % -----------------------------------------------------------------
    %  sendUIUpdate — central outbound communication
    % -----------------------------------------------------------------
    methods (Access = private)

        function sendUIUpdate(app, payload)
            payload.source    = 'matlab';
            app.TimestampCounter = app.TimestampCounter + 1;
            payload.timestamp = app.TimestampCounter;
            app.HTMLComponent.Data = payload;
        end

        function updateHTMLStatus(app, level, message, summary)
            payload.action  = 'status';
            payload.level   = level;
            payload.message = message;
            if nargin >= 4
                payload.summary = summary;
            end
            app.sendUIUpdate(payload);
        end
    end

    % -----------------------------------------------------------------
    %  Mask import
    % -----------------------------------------------------------------
    methods (Access = private)

        function importMask(app)
            if ~app.DataLoaded
                app.updateHTMLStatus('error', 'Load data first.');
                return;
            end
            % Show logical masks matching EEM dimensions
            vars = evalin('base', 'whos');
            varList = {};
            for k = 1:numel(vars)
                v = vars(k);
                if strcmp(v.class, 'logical') && ...
                        numel(v.size) == 2 && v.size(1) == app.NumEm && v.size(2) == app.NumEx
                    sizeStr = strjoin(arrayfun(@num2str, v.size, 'UniformOutput', false), 'x');
                    varList{end+1} = struct('name', v.name, 'size', sizeStr); %#ok<AGROW>
                end
            end
            if isempty(varList)
                app.updateHTMLStatus('error', ...
                    sprintf('No logical %dx%d masks found in workspace.', app.NumEm, app.NumEx));
                return;
            end
            payload.action = 'showMaskVarList';
            payload.variables = varList;
            app.sendUIUpdate(payload);
        end

        function loadSelectedMask(app, varName)
            if ~isvarname(varName)
                app.updateHTMLStatus('error', 'Invalid variable name.');
                return;
            end
            raw = evalin('base', varName);
            if ~(islogical(raw) || (isnumeric(raw) && all(raw(:) == 0 | raw(:) == 1)))
                app.updateHTMLStatus('error', 'Mask must be logical or numeric 0/1.');
                return;
            end
            mask = logical(raw);
            if ~isequal(size(mask), [app.NumEm, app.NumEx])
                app.updateHTMLStatus('error', sprintf('Mask must be %dx%d.', app.NumEm, app.NumEx));
                return;
            end

            % Send mask + optional stroke info to JS
            % Do NOT send a separate status after (overwrites the payload)
            payload.action = 'importedMask';
            payload.mask = mask(:)';

            % Auto-find companion _info variable with stroke JSON
            infoVar = [varName '_info'];
            if evalin('base', sprintf('exist(''%s'',''var'')', infoVar))
                payload.maskInfo = char(evalin('base', infoVar));
            end

            app.sendUIUpdate(payload);
        end
    end

    % -----------------------------------------------------------------
    %  Mask operations
    % -----------------------------------------------------------------
    methods (Access = private)

        function sendVarListToHTML(app)
            vars = evalin('base', 'whos');
            varList = {};

            for k = 1:numel(vars)
                v = vars(k);
                if ismember(v.class, ...
                        {'double','single','uint8','uint16','uint32','uint64','int8','int16','int32','int64'}) && ...
                        numel(v.size) >= 2 && all(v.size(1:min(end, 2)) >= 2)
                    sizeStr = strjoin(arrayfun(@num2str, v.size, 'UniformOutput', false), 'x');
                    varList{end+1} = struct( ...
                        'name', v.name, ...
                        'size', sizeStr); %#ok<AGROW>
                end
            end

            if isempty(varList)
                app.updateHTMLStatus('error', 'No compatible 2-D/3-D numeric arrays found in workspace.');
                return;
            end

            payload.action = 'showVarList';
            payload.variables = varList;
            app.sendUIUpdate(payload);
        end

        function loadSelectedVariable(app, varName)
            if ~isvarname(varName)
                app.updateHTMLStatus('error', 'Invalid variable name.');
                return;
            end
            if ~evalin('base', sprintf('exist(''%s'',''var'')', varName))
                app.updateHTMLStatus('error', sprintf('Variable "%s" not found.', varName));
                return;
            end

            raw = evalin('base', varName);
            [valid, msg] = app.Validator.validateEEMData(raw);
            if ~valid
                app.updateHTMLStatus('error', msg);
                return;
            end

            app.setInputData(double(raw));
        end

    end

    % -----------------------------------------------------------------
    %  Apply / Export
    % -----------------------------------------------------------------
    methods (Access = private)

        function applyDrawnMask(app, data)
            if ~app.DataLoaded
                app.updateHTMLStatus('error', 'No data loaded.');
                return;
            end

            method = char(data.method);
            if isfield(data, 'params')
                params = data.params;
            else
                params = struct();
            end
            if ~isstruct(params)
                params = struct();
            end
            [valid, msg] = app.Validator.validateChoice(method, ...
                {'replace_nan','interp','svd_unfold','parafac','oals','mcr_als'}, ...
                'Method');
            if ~valid
                app.updateHTMLStatus('error', msg);
                return;
            end
            if strcmp(method, 'parafac') && ~app.IsCube
                app.updateHTMLStatus('error', 'PARAFAC-ALS requires 3D EEM data.');
                return;
            end

            maskFlat = double(data.mask);
            mask = logical(reshape(maskFlat, [app.NumEm, app.NumEx]));
            app.LastMask = mask;

            % Parse zeros mask and apply to data before imputation
            inputData = app.OriginalData;
            if isfield(data, 'zeros') && ~isempty(data.zeros)
                zerosFlat = double(data.zeros);
                zerosMask = logical(reshape(zerosFlat, [app.NumEm, app.NumEx]));
                if app.IsCube
                    for s = 1:app.NumSamples
                        slice = squeeze(inputData(s, :, :));
                        slice(zerosMask) = 0;
                        inputData(s, :, :) = slice;
                    end
                else
                    inputData(zerosMask) = 0;
                end
                % Zeros are known values: remove them from NaN mask
                mask = mask & ~zerosMask;
            end

            numComp = 3;
            maxIter = 500;
            convTol = 1e-10;
            showConvPlot = false;
            interpNeighbors = 8;
            interpDegree = 'pchip';
            interpDirection = 'emission';
            if isfield(params, 'svdComponents')
                numComp = round(double(params.svdComponents));
            end
            if isfield(params, 'maxIter')
                maxIter = round(double(params.maxIter));
            end
            if isfield(params, 'convTol')
                convTol = double(params.convTol);
            end
            if isfield(params, 'showConvPlot')
                showConvPlot = logical(params.showConvPlot);
            end
            nRuns = 5;
            if isfield(params, 'nRuns')
                nRuns = round(double(params.nRuns));
            end
            if isfield(params, 'interpNeighbors')
                interpNeighbors = round(double(params.interpNeighbors));
            end
            if isfield(params, 'interpDegree')
                deg = char(params.interpDegree);
                if strcmp(method, 'interp')
                    [valid, msg] = app.Validator.validateChoice(deg, ...
                        {'1','2','3','spline'}, 'Interpolation degree');
                    if ~valid
                        app.updateHTMLStatus('error', msg);
                        return;
                    end
                end
                if strcmp(deg, 'spline')
                    interpDegree = 'spline';
                else
                    degNum = str2double(deg);
                    if degNum == 1, interpDegree = 'linear';
                    elseif degNum == 2, interpDegree = 2;
                    else, interpDegree = 'pchip';
                    end
                end
            end
            if isfield(params, 'interpDirection')
                interpDirection = char(params.interpDirection);
            end

            if ismember(method, {'svd_unfold', 'parafac', 'oals', 'mcr_als'})
                if app.IsCube && strcmp(method, 'parafac')
                    maxComp = min([app.NumSamples, app.NumEm, app.NumEx]);
                elseif app.IsCube
                    maxComp = min(app.NumEm, app.NumSamples * app.NumEx);
                else
                    maxComp = min(app.NumEm, app.NumEx);
                end
                [valid, msg] = app.Validator.validateMaxComponents(numComp, maxComp);
                if ~valid
                    app.updateHTMLStatus('error', msg);
                    return;
                end
                [valid, msg] = app.Validator.validatePositiveInteger(maxIter, 'Max iterations');
                if ~valid
                    app.updateHTMLStatus('error', msg);
                    return;
                end
                [valid, msg] = app.Validator.validatePositiveScalar(convTol, 'Tolerance');
                if ~valid
                    app.updateHTMLStatus('error', msg);
                    return;
                end
            end

            if strcmp(method, 'oals')
                [valid, msg] = app.Validator.validatePositiveInteger(nRuns, 'Runs');
                if ~valid
                    app.updateHTMLStatus('error', msg);
                    return;
                end
            end

            if strcmp(method, 'interp')
                [valid, msg] = app.Validator.validatePositiveInteger(interpNeighbors, 'Interpolation neighbors');
                if ~valid
                    app.updateHTMLStatus('error', msg);
                    return;
                end
                if interpNeighbors < 2
                    app.updateHTMLStatus('error', 'Interpolation neighbors must be at least 2.');
                    return;
                end
                [valid, msg] = app.Validator.validateChoice(interpDirection, ...
                    {'emission','excitation','both'}, 'Interpolation direction');
                if ~valid
                    app.updateHTMLStatus('error', msg);
                    return;
                end
            end

            app.updateHTMLStatus('info', sprintf('Applying %s...', method));
            drawnow limitrate;

            try
                if ismember(method, {'svd_unfold', 'parafac', 'oals', 'mcr_als'})
                    if app.IsCube
                        switch method
                            case 'svd_unfold'
                                [app.CorrectedData, convHist] = app.Cleaner.svdUnfoldImpute( ...
                                    inputData, mask, numComp, maxIter, convTol);
                            case 'parafac'
                                [app.CorrectedData, convHist] = app.Cleaner.parafacImpute( ...
                                    inputData, mask, numComp, maxIter, convTol);
                            case 'oals'
                                [app.CorrectedData, convHist] = app.Cleaner.oalsImpute( ...
                                    inputData, mask, numComp, maxIter, convTol, nRuns);
                            case 'mcr_als'
                                [app.CorrectedData, convHist] = app.Cleaner.mcrAlsImpute( ...
                                    inputData, mask, numComp, maxIter, convTol);
                        end
                    else
                        switch method
                            case 'oals'
                                [app.CorrectedData, convHist] = app.Cleaner.oalsImpute( ...
                                    inputData, mask, numComp, maxIter, convTol, nRuns);
                            case 'mcr_als'
                                [app.CorrectedData, convHist] = app.Cleaner.mcrAlsImpute( ...
                                    inputData, mask, numComp, maxIter, convTol);
                            otherwise
                                data2D = inputData;
                                data2D(mask) = NaN;
                                [app.CorrectedData, convHist] = app.Cleaner.svdImpute( ...
                                    data2D, numComp, maxIter, convTol);
                        end
                    end
                    if showConvPlot && ~isempty(convHist)
                        figure('Name', sprintf('%s Convergence', method), ...
                            'NumberTitle', 'off', 'Color', 'w');
                        semilogy(convHist, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 4);
                        xlabel('Iteration'); ylabel('Lack of fit (%)');
                        title(sprintf('%s — %d components, %d iterations', ...
                            method, numComp, numel(convHist)));
                        grid on;
                    end
                elseif strcmp(method, 'interp')
                    % Interpolation (per-slice)
                    if app.IsCube
                        result = inputData;
                        for s = 1:app.NumSamples
                            slice = squeeze(result(s, :, :));
                            result(s, :, :) = app.Cleaner.interpImpute(slice, mask, interpNeighbors, interpDegree, interpDirection);
                        end
                        app.CorrectedData = result;
                    else
                        app.CorrectedData = app.Cleaner.interpImpute(inputData, mask, interpNeighbors, interpDegree, interpDirection);
                    end
                elseif app.IsCube
                    % Per-slice methods for 3D data (replace_nan)
                    result = inputData;
                    for s = 1:app.NumSamples
                        slice = squeeze(result(s, :, :));
                        slice(mask) = NaN;
                        result(s, :, :) = slice;
                    end
                    app.CorrectedData = result;
                else
                    % 2D replace_nan
                    data2D = inputData;
                    data2D(mask) = NaN;
                    app.CorrectedData = data2D;
                end

                nMasked = sum(mask(:));
                app.sendEEMToHTML(app.CorrectedData);
                pause(0.2);
                app.updateHTMLStatus('success', ...
                    sprintf('%s applied to %d pixels.', method, nMasked), ...
                    sprintf('%dx%d EEM | %d masked pixels', ...
                    app.NumEm, app.NumEx, nMasked));
            catch ME
                app.updateHTMLStatus('error', sprintf('Error: %s', ME.message));
            end
        end

        function setCurrentSample(app, sampleIndex)
            if ~app.DataLoaded
                app.updateHTMLStatus('error', 'No data loaded.');
                return;
            end

            if ~app.IsCube
                app.CurrentSample = 1;
                app.ShowMean = false;
                app.sendEEMToHTML(app.CorrectedData);
                return;
            end

            idx = round(double(sampleIndex));
            if isempty(idx) || ~isscalar(idx) || ~isfinite(idx)
                idx = 1;
            end
            idx = max(1, min(app.NumSamples, idx));
            app.CurrentSample = idx;
            app.ShowMean = false;
            app.sendEEMToHTML(app.CorrectedData);
        end

        function setMeanView(app)
            if ~app.DataLoaded
                app.updateHTMLStatus('error', 'No data loaded.');
                return;
            end

            app.ShowMean = app.IsCube;
            app.sendEEMToHTML(app.CorrectedData);
        end

        function exportData(app, varName, maskName, maskFlat, maskInfo)
            if ~app.DataLoaded
                app.updateHTMLStatus('error', 'No data to export.');
                return;
            end

            if nargin < 2 || isempty(varName)
                payload.action = 'showExportDialog';
                app.sendUIUpdate(payload);
                return;
            end

            if ~isvarname(varName)
                app.updateHTMLStatus('error', 'Invalid data variable name.');
                return;
            end

            assignin('base', varName, app.CorrectedData);
            msg = sprintf('''%s''', varName);

            % Save logical mask + stroke info as two separate variables
            if nargin >= 4 && ~isempty(maskName) && isvarname(maskName) && ~isempty(maskFlat)
                logicalMask = logical(reshape(maskFlat, [app.NumEm, app.NumEx]));
                assignin('base', maskName, logicalMask);
                msg = sprintf('''%s'' + ''%s''', varName, maskName);

                if nargin >= 5 && ~isempty(maskInfo)
                    assignin('base', [maskName '_info'], maskInfo);
                end
            end

            app.updateHTMLStatus('success', sprintf('Exported: %s', msg));
        end
    end

    % -----------------------------------------------------------------
    %  Data transfer helpers (MATLAB -> HTML)
    % -----------------------------------------------------------------
    methods (Access = private)

        function sendEEMToHTML(app, data, resetOriginal)
            if nargin < 3
                resetOriginal = false;
            end

            if app.IsCube && app.ShowMean
                displayOriginal = squeeze(mean(app.OriginalData, 1, 'omitnan'));
                displayEEM = squeeze(mean(data, 1, 'omitnan'));
            elseif app.IsCube
                app.CurrentSample = max(1, min(app.NumSamples, app.CurrentSample));
                displayOriginal = squeeze(app.OriginalData(app.CurrentSample, :, :));
                displayEEM = squeeze(data(app.CurrentSample, :, :));
            else
                app.CurrentSample = 1;
                app.ShowMean = false;
                displayOriginal = app.OriginalData;
                displayEEM = data;
            end

            flatOriginal = displayOriginal(:)';
            originalNanMask = isnan(flatOriginal);
            flatOriginal(originalNanMask) = 0;

            flatData = displayEEM(:)';
            nanMask  = isnan(flatData);
            flatData(nanMask) = 0;

            payload.action    = 'eemData';
            payload.originalData = flatOriginal;
            payload.originalNanMask = originalNanMask;
            payload.data      = flatData;
            payload.nanMask   = nanMask;
            payload.numEm     = app.NumEm;
            payload.numEx     = app.NumEx;
            payload.isCube    = app.IsCube;
            payload.numSamples = app.NumSamples;
            payload.currentSample = app.CurrentSample;
            payload.showMean = app.ShowMean;
            payload.resetOriginal = resetOriginal;
            app.sendUIUpdate(payload);
        end

    end

    % -----------------------------------------------------------------
    %  Public API
    % -----------------------------------------------------------------
    methods (Access = public)

        function setInputData(app, rawData)
            % setInputData  Load EEM data programmatically.
            [valid, msg] = app.Validator.validateEEMData(rawData);
            if ~valid
                app.updateHTMLStatus('error', msg);
                return;
            end

            app.OriginalData  = double(rawData);
            app.CorrectedData = app.OriginalData;
            dims = size(rawData);

            if ndims(rawData) == 3
                app.IsCube     = true;
                app.NumSamples = dims(1);
                app.NumEm      = dims(2);
                app.NumEx      = dims(3);
            else
                app.IsCube     = false;
                app.NumSamples = 1;
                app.NumEm      = dims(1);
                app.NumEx      = dims(2);
            end

            app.DataLoaded  = true;
            app.CurrentSample = 1;
            app.ShowMean = app.IsCube;
            app.LastMask = logical([]);
            app.EmissionAxis = [];
            app.ExcitationAxis = [];

            app.sendEEMToHTML(app.CorrectedData, true);
            pause(0.2);  % Let JS poll the eemData payload before sending status
            if app.IsCube
                desc = sprintf('%d samples, %dx%d', app.NumSamples, app.NumEm, app.NumEx);
            else
                desc = sprintf('2D, %dx%d', app.NumEm, app.NumEx);
            end
            app.updateHTMLStatus('success', ...
                sprintf('Data loaded: %s', desc), desc);
        end

        function out = getData(app)
            % getData  Return the current corrected data.
            out = app.CorrectedData;
        end
    end

    % -----------------------------------------------------------------
    %  Component estimation
    % -----------------------------------------------------------------
    methods (Access = private)

        function estimateComponents(app, data)
            if ~app.DataLoaded
                app.updateHTMLStatus('error', 'No data loaded.');
                return;
            end

            maskFlat = double(data.mask);
            mask = logical(reshape(maskFlat, [app.NumEm, app.NumEx]));

            try
                nComp = app.Cleaner.estimateNumComponents(app.OriginalData, mask, app.IsCube);

                payload.action = 'estimatedComponents';
                payload.nComponents = nComp;
                payload.detail = sprintf('Multi-criteria consensus: %d components', nComp);
                app.sendUIUpdate(payload);
            catch ME
                app.updateHTMLStatus('error', sprintf('Estimation failed: %s', ME.message));
            end
        end
    end

    % -----------------------------------------------------------------
    %  Scattering detection
    % -----------------------------------------------------------------
    methods (Access = private)

        function sendAxesVarList(app)
            if ~app.DataLoaded
                app.updateHTMLStatus('error', 'Load data first.');
                return;
            end
            vars = evalin('base', 'whos');
            varList = {};
            if isempty(app.EmissionAxis)
                expectedLength = app.NumEm;
            else
                expectedLength = app.NumEx;
            end
            for k = 1:numel(vars)
                v = vars(k);
                if ismember(v.class, {'double','single'}) && ...
                        numel(v.size) == 2 && (v.size(1) == 1 || v.size(2) == 1) && ...
                        max(v.size) == expectedLength
                    varList{end+1} = struct('name', v.name, ...
                        'size', max(v.size)); %#ok<AGROW>
                end
            end
            payload.action = 'showAxesVarList';
            payload.variables = varList;
            payload.hasEm = ~isempty(app.EmissionAxis);
            payload.hasEx = ~isempty(app.ExcitationAxis);
            app.sendUIUpdate(payload);
        end

        function loadAxesVariables(app, data)
            try
                if isfield(data, 'emVar') && ~isempty(data.emVar)
                    em = evalin('base', char(data.emVar));
                    [axisValues, msg] = app.normalizeAxisVector(em, app.NumEm, 'Emission axis');
                    if ~isempty(msg)
                        app.updateHTMLStatus('error', msg);
                        return;
                    end
                    app.EmissionAxis = axisValues;
                end
                if isfield(data, 'exVar') && ~isempty(data.exVar)
                    ex = evalin('base', char(data.exVar));
                    [axisValues, msg] = app.normalizeAxisVector(ex, app.NumEx, 'Excitation axis');
                    if ~isempty(msg)
                        app.updateHTMLStatus('error', msg);
                        return;
                    end
                    app.ExcitationAxis = axisValues;
                end
                msg = sprintf('Axes loaded: Em %d pts, Ex %d pts', ...
                    numel(app.EmissionAxis), numel(app.ExcitationAxis));
                app.updateHTMLStatus('success', msg);
            catch ME
                app.updateHTMLStatus('error', sprintf('Error: %s', ME.message));
            end
        end

        function detectScatteringFromAxes(app, data)
            if isempty(app.EmissionAxis) || isempty(app.ExcitationAxis)
                app.updateHTMLStatus('error', 'Load emission and excitation axes first.');
                return;
            end
            ramanShift = 3400;
            if isfield(data, 'ramanShift')
                ramanShift = double(data.ramanShift);
            end

            lines = app.Cleaner.detectScatteringAxes( ...
                app.EmissionAxis, app.ExcitationAxis, ramanShift);

            payload.action = 'proposedLines';
            for i = 1:numel(lines)
                payload.lines(i).name = lines(i).name;
                payload.lines(i).rows = lines(i).points(:, 1)';
                payload.lines(i).cols = lines(i).points(:, 2)';
            end
            if isempty(lines)
                payload.lines = [];
            end
            app.sendUIUpdate(payload);
        end

        function [axisValues, msg] = normalizeAxisVector(~, values, expectedLength, label)
            axisValues = [];
            msg = '';

            if ~isnumeric(values) || ~isreal(values) || issparse(values) || ~isvector(values)
                msg = sprintf('%s must be a real, full numeric vector.', label);
                return;
            end

            axisValues = double(values(:))';
            if numel(axisValues) ~= expectedLength
                msg = sprintf('%s must contain %d values.', label, expectedLength);
                return;
            end

            if any(~isfinite(axisValues))
                msg = sprintf('%s must contain only finite values.', label);
                return;
            end

            d = diff(axisValues);
            if any(d == 0) || ~(all(d > 0) || all(d < 0))
                msg = sprintf('%s must be strictly increasing or strictly decreasing.', label);
            end
        end
    end

    % -----------------------------------------------------------------
    %  Close request
    % -----------------------------------------------------------------
    methods (Access = private)

        function closeRequest(app, ~)
            delete(app);
        end
    end
end
