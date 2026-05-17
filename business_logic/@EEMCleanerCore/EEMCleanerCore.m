classdef EEMCleanerCore
    % EEMCleanerCore  Core EEM cleaning, imputation, and scattering detection.
    %
    %   Stateless class providing methods for:
    %
    %   Imputation:
    %     svdImpute              - Iterative truncated SVD (single 2D slice)
    %     svdUnfoldImpute        - Iterative truncated SVD on mode-2 unfolded 3D cube
    %     parafacImpute          - PARAFAC-ALS, non-negative, NaN-aware (3D only)
    %     oalsImpute             - Orthogonalized ALS, NaN-aware (2D/3D)
    %     mcrAlsImpute           - MCR-ALS, non-negative FNNLS, NaN-aware (2D/3D)
    %     interpImpute           - Piecewise cubic interpolation along emission (Bahram et al., 2006)
    %
    %   Component estimation:
    %     estimateNumComponents  - Multi-criteria consensus (scree, Malinowski, broken stick)
    %
    %   Scattering detection:
    %     detectScatteringAxes   - Analytical detection from emission/excitation axes
    %
    %   All imputation methods return [result, convergenceHistory].
    %
    %   References:
    %     - Bro, R. (1997). PARAFAC. Chemom. Intell. Lab. Syst. 38(2), 149-171.
    %       doi:10.1016/S0169-7439(97)00032-4
    %     - Bro, R. & De Jong, S. (1997). FNNLS. J. Chemom. 11(5), 393-401.
    %       doi:10.1002/(SICI)1099-128X(199709/10)11:5<393::AID-CEM483>3.0.CO;2-L
    %     - Tomasi, G. & Bro, R. (2005). PARAFAC and missing values.
    %       Chemom. Intell. Lab. Syst. 75(2), 163-180. doi:10.1016/j.chemolab.2004.07.003
    %     - Stedmon, C.A. & Bro, R. (2008). EEM fluorescence + PARAFAC tutorial.
    %       Limnol. Oceanogr. Methods 6, 572-579. doi:10.4319/lom.2008.6.572
    %     - de Juan, A. & Tauler, R. (2006). MCR: progress and applications.
    %       Crit. Rev. Anal. Chem. 36(3-4), 163-176. doi:10.1080/10408340600970005
    %     - Bahram, M. et al. (2006). Handling of Rayleigh and Raman scatter
    %       for PARAFAC modeling of fluorescence data using interpolation.
    %       J. Chemom. 20(3-4), 99-105. doi:10.1002/cem.978
    %     - Thygesen, L.G. et al. (2004). Stabilizing PARAFAC by insertion of
    %       zeros. Chemom. Intell. Lab. Syst. 71(2), 97-106.
    %       doi:10.1016/j.chemolab.2003.12.012
    %     - Rinnan, A. & Andersen, C.M. (2005). Handling of first-order Rayleigh
    %       scatter in PARAFAC modelling of fluorescence excitation-emission data.
    %       Chemom. Intell. Lab. Syst. 76(1), 91-99. doi:10.1016/j.chemolab.2004.09.009
    %     - Gomez-Sanchez, A. et al. (2024). O-ALS for missing values in PCA.
    %       Chemom. Intell. Lab. Syst. 250, 105153. doi:10.1016/j.chemolab.2024.105153
    %     - Malinowski, E.R. (1977). Determination of the number of factors
    %       and the experimental error in a data matrix. Anal. Chem. 49(4), 612-617.
    %       doi:10.1021/ac50012a027
    %
    % Authors: Adrian Gomez-Sanchez, Berta Torres-Cobos, Rodrigo Rocha de Oliveira
    % Date Created: 2026-03-08
    % License: MIT
    % Reviewed by Lovelace's Square team: Yes
    % AI assistance: This code and documentation were prepared with support from
    % OpenAI Codex and reviewed by the author.
    % Version: v 4.1

    methods
        function outEEM = interpImpute(~, inEEM, mask, nNeighbors, degree, direction)
            % interpImpute  Interpolation along emission, excitation, or both.
            %   For each column (or row), NaN gaps from the mask are filled
            %   using nNeighbors/2 known values on each side of the gap.
            %   (Bahram et al., 2006; Rinnan & Andersen, 2005).
            %
            %   inEEM:       (nEm x nEx) single EEM slice
            %   mask:        (nEm x nEx) logical
            %   nNeighbors:  total anchor points (default 8, i.e. 4 per side)
            %   degree:      'linear', 'pchip' (default), 'spline', or
            %                numeric (2 = quadratic polyfit, etc.)
            %   direction:   'emission' (default), 'excitation', or 'both'
            %                'both' interpolates in each direction and averages

            if nargin < 4 || isempty(nNeighbors), nNeighbors = 8; end
            if nargin < 5 || isempty(degree), degree = 'pchip'; end
            if nargin < 6 || isempty(direction), direction = 'emission'; end

            switch direction
                case 'emission'
                    outEEM = EEMCleanerCore.interpAlongDim(inEEM, mask, nNeighbors, degree, 1, true);
                case 'excitation'
                    outEEM = EEMCleanerCore.interpAlongDim(inEEM, mask, nNeighbors, degree, 2, true);
                case 'both'
                    % No extrap: edge gaps stay NaN so the other direction handles them
                    outEm = EEMCleanerCore.interpAlongDim(inEEM, mask, nNeighbors, degree, 1, false);
                    outEx = EEMCleanerCore.interpAlongDim(inEEM, mask, nNeighbors, degree, 2, false);
                    % Mean where both succeeded, single where only one did
                    outEEM = inEEM;
                    outEEM(mask) = NaN;
                    nanEm = isnan(outEm);
                    nanEx = isnan(outEx);
                    bothValid = mask & ~nanEm & ~nanEx;
                    onlyEm   = mask & ~nanEm & nanEx;
                    onlyEx   = mask & nanEm & ~nanEx;
                    outEEM(bothValid) = (outEm(bothValid) + outEx(bothValid)) / 2;
                    outEEM(onlyEm) = outEm(onlyEm);
                    outEEM(onlyEx) = outEx(onlyEx);
                    % Last resort: if both failed (corner case), extrap
                    stillNaN = mask & isnan(outEEM);
                    if any(stillNaN(:))
                        fallback = EEMCleanerCore.interpAlongDim(inEEM, mask, nNeighbors, degree, 1, true);
                        outEEM(stillNaN) = fallback(stillNaN);
                    end
                otherwise
                    outEEM = EEMCleanerCore.interpAlongDim(inEEM, mask, nNeighbors, degree, 1, true);
            end
        end

        function [outEEM, convHist] = svdImpute(~, inEEM, numComponents, maxIter, tol)
            % svdImpute  Iterative SVD imputation for a single 2D EEM.

            if nargin < 5 || isempty(tol), tol = 1e-10; end

            outEEM = inEEM;
            nanMask = isnan(outEEM);
            convHist = [];

            if ~any(nanMask(:)), return; end
            if all(nanMask(:)), return; end

            globalMean = mean(outEEM(~nanMask));
            for c = 1:size(outEEM, 2)
                idx = nanMask(:, c);
                if ~any(idx), continue; end
                cm = mean(outEEM(~idx, c));
                if isnan(cm), cm = globalMean; end
                outEEM(idx, c) = cm;
            end

            for iter = 1:maxIter
                [U, S, V] = svd(outEEM, 'econ');
                k = min(numComponents, min(size(S)));
                recon = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';

                prev = outEEM;
                outEEM(nanMask) = recon(nanMask);
                outEEM(~nanMask) = inEEM(~nanMask);

                relChange = norm(outEEM(nanMask) - prev(nanMask)) / ...
                    (norm(prev(nanMask)) + eps);
                % Lack of fit (%) on known entries
                recon_full = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
                e = recon_full(~nanMask) - inEEM(~nanMask);
                convHist(end+1) = norm(e) / (norm(inEEM(~nanMask)) + eps) * 100; %#ok<AGROW>
                if relChange < tol
                    break;
                end
            end
        end

        function [outCube, convHist] = svdUnfoldImpute(~, inCube, mask, numComponents, maxIter, tol)
            % svdUnfoldImpute  SVD imputation on the unfolded 3D cube.
            %   Unfolds along mode-2 (emission) to (nEm x nS*nEx).

            if nargin < 6 || isempty(tol), tol = 1e-10; end

            [nS, nEm, nEx] = size(inCube);
            convHist = [];

            cubeMasked = inCube;
            for s = 1:nS
                slice = squeeze(cubeMasked(s, :, :));
                slice(mask) = NaN;
                cubeMasked(s, :, :) = slice;
            end

            X = reshape(permute(cubeMasked, [2 1 3]), [nEm, nS * nEx]);
            nanMask = isnan(X);
            Xorig = X;

            if ~any(nanMask(:)), outCube = inCube; return; end
            if all(nanMask(:)), outCube = inCube; return; end

            globalMean = mean(X(~nanMask));
            for r = 1:size(X, 1)
                idx = nanMask(r, :);
                if ~any(idx), continue; end
                rm = mean(X(r, ~idx));
                if isnan(rm), rm = globalMean; end
                X(r, idx) = rm;
            end

            for iter = 1:maxIter
                [U, S, V] = svd(X, 'econ');
                k = min(numComponents, min(size(S)));
                recon = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';

                prev = X;
                X(nanMask) = recon(nanMask);
                X(~nanMask) = Xorig(~nanMask);

                relChange = norm(X(nanMask) - prev(nanMask)) / ...
                    (norm(prev(nanMask)) + eps);
                e = recon(~nanMask) - Xorig(~nanMask);
                convHist(end+1) = norm(e) / (norm(Xorig(~nanMask)) + eps) * 100; %#ok<AGROW>
                if relChange < tol
                    break;
                end
            end

            outCube = permute(reshape(X, [nEm, nS, nEx]), [2 1 3]);
        end

        function [outCube, convHist] = parafacImpute(~, inCube, mask, numComponents, maxIter, tol)
            % parafacImpute  PARAFAC-ALS imputation with non-negativity.
            %   NaN-aware FNNLS: each mode update uses only known entries,
            %   including when the input already contains NaNs. No fill-and-fit.
            %   All factor matrices (A, B, C) are constrained non-negative.

            if nargin < 6 || isempty(tol), tol = 1e-10; end
            if nargin < 5 || isempty(maxIter), maxIter = 250; end

            [nS, nEm, nEx] = size(inCube);
            F = round(double(numComponents));
            if isempty(F) || ~isscalar(F) || ~isfinite(F) || F < 1
                F = 1;
            end
            F = min(F, min([nS, nEm, nEx]));
            convHist = [];

            % Build 3D NaN tensor and mode unfoldings
            Xnan = inCube;
            for s = 1:nS
                slice = squeeze(Xnan(s, :, :));
                slice(mask) = NaN;
                Xnan(s, :, :) = slice;
            end
            missMask = isnan(Xnan);
            if ~any(missMask(:)), outCube = inCube; return; end
            if all(missMask(:)), outCube = inCube; return; end

            X1orig = reshape(Xnan, [nS, nEm * nEx]);
            X2orig = reshape(permute(Xnan, [2 1 3]), [nEm, nS * nEx]);
            X3orig = reshape(permute(Xnan, [3 1 2]), [nEx, nS * nEm]);

            % Precompute known-entry masks per mode from the actual NaN
            % pattern, so pre-existing NaNs are skipped as well as drawn mask
            % pixels. The unfoldings match the Khatri-Rao orders below.
            knownM1 = ~isnan(X1orig);
            knownM2 = ~isnan(X2orig);
            knownM3 = ~isnan(X3orig);

            % Initialize: fill missing with mean, SVD, abs()
            Xinit = Xnan;
            globalMean = mean(Xinit(~missMask));
            Xinit(missMask) = globalMean;

            X1init = reshape(Xinit, [nS, nEm * nEx]);
            [Ua, Sa, ~] = svd(X1init, 'econ');
            k = min(F, min(size(Sa)));
            A = abs(Ua(:, 1:k) * Sa(1:k, 1:k));

            X2init = reshape(permute(Xinit, [2 1 3]), [nEm, nS * nEx]);
            [Ub, ~, ~] = svd(X2init, 'econ');
            B = abs(Ub(:, 1:k));

            X3init = reshape(permute(Xinit, [3 1 2]), [nEx, nS * nEm]);
            [Uc, ~, ~] = svd(X3init, 'econ');
            C = abs(Uc(:, 1:k));

            prevCost = Inf;

            for iter = 1:maxIter
                % --- Update A: NaN-aware FNNLS on mode-1 ---
                KB = EEMCleanerCore.khatriRao(C, B);
                for i = 1:nS
                    ki = knownM1(i, :);
                    KBk = KB(ki, :);
                    di = X1orig(i, ki)';
                    A(i, :) = EEMCleanerCore.fnnls(KBk' * KBk, KBk' * di)';
                end

                % --- Update B: NaN-aware FNNLS on mode-2 ---
                KC = EEMCleanerCore.khatriRao(C, A);
                for j = 1:nEm
                    kj = knownM2(j, :);
                    KCk = KC(kj, :);
                    dj = X2orig(j, kj)';
                    B(j, :) = EEMCleanerCore.fnnls(KCk' * KCk, KCk' * dj)';
                end

                % --- Update C: NaN-aware FNNLS on mode-3 ---
                KA = EEMCleanerCore.khatriRao(B, A);
                for kk = 1:nEx
                    km = knownM3(kk, :);
                    KAk = KA(km, :);
                    dk = X3orig(kk, km)';
                    C(kk, :) = EEMCleanerCore.fnnls(KAk' * KAk, KAk' * dk)';
                end

                % LOF on known entries
                model = EEMCleanerCore.buildModel(A, B, C, nS, nEm, nEx);
                residual = Xnan;
                residual(missMask) = 0;
                residual(~missMask) = Xnan(~missMask) - model(~missMask);
                lof = norm(residual(:)) / (norm(Xnan(~missMask)) + eps) * 100;
                cost = norm(residual(:));
                relChange = abs(prevCost - cost) / (prevCost + eps);
                convHist(end+1) = lof; %#ok<AGROW>

                if relChange < tol
                    break;
                end
                prevCost = cost;
            end

            % Final: keep known, fill missing from model
            model = EEMCleanerCore.buildModel(A, B, C, nS, nEm, nEx);
            outCube = inCube;
            for s = 1:nS
                slice = squeeze(inCube(s, :, :));
                modelSlice = squeeze(model(s, :, :));
                slice(mask) = modelSlice(mask);
                outCube(s, :, :) = slice;
            end
        end

        function [outCube, convHist] = oalsImpute(~, inCube, mask, numComponents, maxIter, tol, nRuns)
            % oalsImpute  Orthogonalized ALS imputation for 2D or 3D EEM data.
            %   For 2D data, applies O-ALS directly to the EEM matrix.
            %   For 3D data, unfolds along mode-2 (emission), applies mask
            %   as NaN, runs O-ALS (Gomez-Sanchez et al., Chemom. Intell.
            %   Lab. Syst. 2024) with multiple random initializations, and
            %   keeps the best solution by LOF.
            %
            %   nRuns: number of random initialization runs (default 5).

            if nargin < 7 || isempty(nRuns), nRuns = 3; end
            if nargin < 6 || isempty(tol), tol = 1e-10; end
            if nargin < 5 || isempty(maxIter), maxIter = 20; end

            convHist = [];

            is3D = ndims(inCube) == 3;
            if is3D
                [nS, nEm, nEx] = size(inCube);
                cubeMasked = inCube;
                for s = 1:nS
                    slice = squeeze(cubeMasked(s, :, :));
                    slice(mask) = NaN;
                    cubeMasked(s, :, :) = slice;
                end
                D = reshape(permute(cubeMasked, [2 1 3]), [nEm, nS * nEx]);
            else
                D = inCube;
                D(mask) = NaN;
            end

            if ~any(isnan(D(:))), outCube = inCube; return; end
            if all(isnan(D(:))), outCube = inCube; return; end

            F = max(1, min(round(numComponents), min(size(D))));
            bestLOF = Inf;
            bestDr = D;
            bestConv = [];
            colMean = mean(D, 1, 'omitnan');
            globalMean = mean(D(:), 'omitnan');
            colMean(isnan(colMean)) = globalMean;

            for run = 1:nRuns
                % Initial loadings: first row = column mean, rest random
                P0 = zeros(F, size(D, 2));
                P0(1, :) = colMean;
                for r = 2:F
                    P0(r, :) = rand(1, size(D, 2));
                end

                [Dr, ~, ~, ~, lofc] = EEMCleanerCore.runOALS(D, maxIter, tol, P0);

                if lofc(end) < bestLOF
                    bestLOF = lofc(end);
                    bestDr = Dr;
                    bestConv = lofc;
                end
            end

            convHist = bestConv;

            % Restore known entries and fill only the masked region
            if is3D
                recCube = permute(reshape(bestDr, [nEm, nS, nEx]), [2 1 3]);
                outCube = inCube;
                for s = 1:nS
                    slice = squeeze(inCube(s, :, :));
                    recSlice = squeeze(recCube(s, :, :));
                    slice(mask) = recSlice(mask);
                    outCube(s, :, :) = slice;
                end
            else
                outCube = inCube;
                outCube(mask) = bestDr(mask);
            end
        end

        function [outCube, convHist] = mcrAlsImpute(~, inCube, mask, numComponents, maxIter, tol)
            % mcrAlsImpute  MCR-ALS imputation with non-negativity constraints.
            %   Bilinear decomposition D = C * S on the mode-2 unfolded cube
            %   (or directly on a 2D matrix). Both C (scores) and S (loadings)
            %   are constrained non-negative via FNNLS. NaN entries (masked
            %   pixels) are skipped in the LS updates.
            %
            %   Works for both 2D (nEm x nEx) and 3D (nS x nEm x nEx) data.

            if nargin < 6 || isempty(tol), tol = 1e-10; end
            if nargin < 5 || isempty(maxIter), maxIter = 200; end

            dims = size(inCube);
            is3D = ndims(inCube) == 3;

            if is3D
                [nS, nEm, nEx] = size(inCube);
                cubeMasked = inCube;
                for s = 1:nS
                    slice = squeeze(cubeMasked(s, :, :));
                    slice(mask) = NaN;
                    cubeMasked(s, :, :) = slice;
                end
                D = reshape(permute(cubeMasked, [2 1 3]), [nEm, nS * nEx]);
            else
                nEm = dims(1); nEx = dims(2);
                D = inCube;
                D(mask) = NaN;
            end

            if ~any(isnan(D(:))), outCube = inCube; convHist = []; return; end
            if all(isnan(D(:))), outCube = inCube; convHist = []; return; end

            [Dr, ~, ~, ~, convHist] = EEMCleanerCore.runMCRALS(D, numComponents, maxIter, tol);

            % Refold and restore known entries
            if is3D
                recCube = permute(reshape(Dr, [nEm, nS, nEx]), [2 1 3]);
                outCube = inCube;
                for s = 1:nS
                    slice = squeeze(inCube(s, :, :));
                    recSlice = squeeze(recCube(s, :, :));
                    slice(mask) = recSlice(mask);
                    outCube(s, :, :) = slice;
                end
            else
                outCube = inCube;
                outCube(mask) = Dr(mask);
            end
        end

        function nComp = estimateNumComponents(~, inData, mask, isCube)
            % estimateNumComponents  Multi-criteria consensus estimation.
            %   Runs four criteria on SVD eigenvalues of the masked data,
            %   takes the median, and rounds to nearest integer.
            %
            %   Criteria:
            %     1. Largest log-eigenvalue gap (scree elbow)
            %     2. Cumulative variance knee (2nd derivative)
            %     3. Malinowski IND minimum
            %     4. Broken stick model

            % Prepare 2D matrix with NaN where mask is
            if isCube
                [nS, nEm, nEx] = size(inData);
                cubeMasked = inData;
                for s = 1:nS
                    slice = squeeze(cubeMasked(s, :, :));
                    slice(mask) = NaN;
                    cubeMasked(s, :, :) = slice;
                end
                X = reshape(permute(cubeMasked, [2 1 3]), [nEm, nS * nEx]);
            else
                X = inData;
                X(mask) = NaN;
            end

            % Fill NaN with column means for SVD
            colMean = mean(X, 1, 'omitnan');
            for c = 1:size(X, 2)
                nanIdx = isnan(X(:, c));
                if any(nanIdx)
                    X(nanIdx, c) = colMean(c);
                end
            end
            X(isnan(X)) = 0;

            [~, S, ~] = svd(X, 'econ');
            allEigvals = diag(S).^2;
            [nRows, nCols] = size(X);
            p = min(nRows, nCols);          % full rank
            totalEig = sum(allEigvals);
            if totalEig <= eps
                nComp = 1;
                return;
            end
            effectiveRank = sum((allEigvals / totalEig) > 1e-10);
            if effectiveRank <= 1
                nComp = 1;
                return;
            end
            maxComp = min(p, 15);           % search window
            eigvals = allEigvals(1:maxComp);

            % --- Criterion 1: Largest log-eigenvalue gap ---
            % Log scale normalizes for the exponential decay of eigenvalues
            logEig = log10(eigvals + eps);
            logDiffs = logEig(1:end-1) - logEig(2:end);
            [~, nGap] = max(logDiffs);

            % --- Criterion 2: Cumulative variance knee (2nd derivative) ---
            cumvar = cumsum(eigvals) / totalEig * 100;
            if maxComp >= 3
                d2 = diff(diff(cumvar));
                [~, idx] = max(abs(d2));
                nCumVar = idx + 1;  % offset from double diff
            else
                nCumVar = 1;
            end

            % --- Criterion 3: Malinowski IND ---
            % RE(k) = sqrt(sum(all_eigvals(k+1:end)) / (nRows * p))
            % IND(k) = RE(k) / (p - k)^2
            IND = inf(maxComp, 1);
            for k = 1:maxComp
                residEig = sum(allEigvals(k+1:end));
                dof = p - k;
                if dof > 0
                    RE = sqrt(residEig / (nRows * p));
                    IND(k) = RE / (dof^2);
                end
            end
            [~, nIND] = min(IND);

            % --- Criterion 4: Broken stick (full rank p) ---
            bsVals = zeros(maxComp, 1);
            for k = 1:maxComp
                bsVals(k) = sum(1 ./ (k:p)) / p;
            end
            eigPct = eigvals / totalEig;
            nBS = find(eigPct < bsVals, 1, 'first') - 1;
            if isempty(nBS) || nBS < 1, nBS = maxComp; end

            % --- Consensus: median (robust to outliers), round ---
            estimates = [nGap, nCumVar, nIND, nBS];
            nComp = round(median(estimates));
            nComp = max(1, min(nComp, 10));
        end

        function lines = detectScatteringAxes(~, emission, excitation, ramanShiftCm)
            % detectScatteringAxes  Analytical scattering line detection.
            %   Given emission (nm) and excitation (nm) wavelength axes,
            %   computes the pixel coordinates of Rayleigh 1st/2nd order
            %   and Raman scattering bands using known physical equations.
            %
            %   lines = detectScatteringAxes(obj, emission, excitation, ramanShiftCm)
            %
            %   emission:     (1 x nEm) or (nEm x 1) wavelength axis in nm
            %   excitation:   (1 x nEx) or (nEx x 1) wavelength axis in nm
            %   ramanShiftCm: Raman shift in cm^-1 (default 3400 for water)
            %
            %   Returns struct array with fields:
            %     .name   - 'Rayleigh 1st', 'Rayleigh 2nd', 'Raman'
            %     .points - (N x 2) array of [row, col] (0-indexed for JS)

            if nargin < 4 || isempty(ramanShiftCm)
                ramanShiftCm = 3400;
            end

            emission = emission(:)';
            excitation = excitation(:)';
            nEx = numel(excitation);
            emMin = min(emission);
            emMax = max(emission);

            lines = struct('name', {}, 'points', {});

            % Rayleigh 1st order: em = ex
            pts = [];
            for j = 1:nEx
                target = excitation(j);
                if target >= emMin && target <= emMax
                    [~, i] = min(abs(emission - target));
                    pts = [pts; i-1, j-1]; %#ok<AGROW>  % 0-indexed
                end
            end
            if ~isempty(pts)
                lines(end+1).name = 'Rayleigh 1st';
                lines(end).points = pts;
            end

            % Rayleigh 2nd order: em = 2*ex
            pts = [];
            for j = 1:nEx
                target = 2 * excitation(j);
                if target >= emMin && target <= emMax
                    [~, i] = min(abs(emission - target));
                    pts = [pts; i-1, j-1]; %#ok<AGROW>
                end
            end
            if ~isempty(pts)
                lines(end+1).name = 'Rayleigh 2nd';
                lines(end).points = pts;
            end

            % Raman: em = 1/(1/ex - shift*1e-7)
            pts = [];
            for j = 1:nEx
                denom = 1/excitation(j) - ramanShiftCm * 1e-7;
                if denom <= 0
                    continue;
                end
                target = 1 / denom;
                if target >= emMin && target <= emMax && target > 0
                    [~, i] = min(abs(emission - target));
                    pts = [pts; i-1, j-1]; %#ok<AGROW>
                end
            end
            if ~isempty(pts)
                lines(end+1).name = 'Raman';
                lines(end).points = pts;
            end
        end

    end

    methods (Static, Access = private)
        function [Dr, T, P, r2, lofc] = runOALS(D, maxIter, tol, P)
            % runOALS  Single O-ALS run (Gomez-Sanchez et al., 2024).
            %   Iterative orthogonalized ALS for bilinear decomposition
            %   of a matrix with NaN missing values.

            [nR, nC] = size(D);
            F = size(P, 1);

            % Orthogonalize and normalize initial P (Gram-Schmidt)
            P = EEMCleanerCore.gramSchmidtRows(P);

            lofc = 99;
            r2 = [];
            conv = 99;
            it = 0;

            while abs(conv) > tol && it < maxIter
                it = it + 1;

                % Scores: row-wise LS, skipping NaN
                T = nan(nR, F);
                for i = 1:nR
                    valid = isfinite(D(i, :));
                    if any(valid)
                        T(i, :) = D(i, valid) / P(:, valid);
                    end
                end

                % Orthogonalize T (Gram-Schmidt on columns)
                q = T;
                for c = 2:F
                    for j = 1:(c - 1)
                        denom = q(:, j)' * q(:, j);
                        if denom > 0
                            q(:, c) = q(:, c) - (T(:, c)' * q(:, j)) / denom * q(:, j);
                        end
                    end
                end
                T = q;

                % Loadings: column-wise LS, skipping NaN
                P = nan(F, nC);
                for j = 1:nC
                    valid = isfinite(D(:, j));
                    if any(valid)
                        P(:, j) = T(valid, :) \ D(valid, j);
                    end
                end

                % Orthogonalize and normalize P
                P = EEMCleanerCore.gramSchmidtRows(P);

                % Rescale: absorb loading norms into scores
                for f = 1:F
                    lnorm = norm(P(f, :));
                    if lnorm > 0
                        T(:, f) = T(:, f) * lnorm;
                        P(f, :) = P(f, :) / lnorm;
                    end
                end

                % LOF and R2
                Dr = T * P;
                res = D - Dr;
                dFlat = D(:);
                rFlat = res(:);
                idx = ~isnan(rFlat);
                lofVal = 100 * sqrt((rFlat(idx)' * rFlat(idx)) / (dFlat(idx)' * dFlat(idx)));
                r2(it) = (1 - (lofVal / 100)^2) * 100; %#ok<AGROW>
                lofc(it) = lofVal; %#ok<AGROW>

                if it > 2
                    conv = (lofc(it - 1) - lofc(it)) / lofc(it);
                end
            end

            Dr = T * P;
        end

        function [Dr, C, S, r2, lofc] = runMCRALS(D, F, maxIter, tol)
            % runMCRALS  MCR-ALS with non-negativity on both C and S.
            %   D = C * S where C >= 0 and S >= 0. NaN entries are
            %   skipped in the LS updates (row/column-wise FNNLS).

            [nR, nC] = size(D);

            % SVD initialization, non-negative
            Dfill = D;
            colMean = mean(D, 1, 'omitnan');
            for j = 1:nC
                idx = isnan(Dfill(:, j));
                if any(idx), Dfill(idx, j) = colMean(j); end
            end
            Dfill(isnan(Dfill)) = 0;

            [U, Sv, V] = svd(Dfill, 'econ');
            k = min(F, min(size(Sv)));
            S = abs(V(:, 1:k))';   % F x nC
            C = abs(U(:, 1:k) * Sv(1:k, 1:k));  % nR x F

            lofc = [];
            r2 = [];
            prevCost = Inf;

            for iter = 1:maxIter
                % --- Update C: row-wise FNNLS ---
                for i = 1:nR
                    valid = isfinite(D(i, :));
                    if ~any(valid)
                        C(i, :) = 0;
                        continue;
                    end
                    Sv_valid = S(:, valid);   % F x nValid
                    dv = D(i, valid)';        % nValid x 1
                    ZtZ = Sv_valid * Sv_valid';
                    Zty = Sv_valid * dv;
                    C(i, :) = EEMCleanerCore.fnnls(ZtZ, Zty)';
                end

                % --- Update S: column-wise FNNLS ---
                for j = 1:nC
                    valid = isfinite(D(:, j));
                    if ~any(valid)
                        S(:, j) = 0;
                        continue;
                    end
                    Cv = C(valid, :);      % nValid x F
                    dv = D(valid, j);      % nValid x 1
                    ZtZ = Cv' * Cv;
                    Zty = Cv' * dv;
                    S(:, j) = EEMCleanerCore.fnnls(ZtZ, Zty);
                end

                % --- Normalize S rows, rescale C ---
                for f = 1:F
                    sn = norm(S(f, :));
                    if sn > 0
                        C(:, f) = C(:, f) * sn;
                        S(f, :) = S(f, :) / sn;
                    end
                end

                % --- LOF and convergence ---
                Dr = C * S;
                res = D - Dr;
                dFlat = D(:);
                rFlat = res(:);
                idx = ~isnan(rFlat);
                lofVal = 100 * sqrt((rFlat(idx)' * rFlat(idx)) / (dFlat(idx)' * dFlat(idx)));
                r2(iter) = (1 - (lofVal / 100)^2) * 100; %#ok<AGROW>
                lofc(iter) = lofVal; %#ok<AGROW>

                cost = norm(rFlat(idx));
                relChange = abs(prevCost - cost) / (prevCost + eps);
                if relChange < tol
                    break;
                end
                prevCost = cost;
            end

            Dr = C * S;
        end

        function outEEM = interpAlongDim(inEEM, mask, nNeighbors, degree, dim, allowExtrap)
            % interpAlongDim  Interpolate NaN gaps along one dimension.
            %   dim=1: along emission (columns), dim=2: along excitation (rows).
            %   allowExtrap: if false, edge gaps (one-sided anchors) stay NaN.

            if nargin < 6, allowExtrap = true; end

            halfN = floor(nNeighbors / 2);
            usePolyfit = isnumeric(degree);

            outEEM = inEEM;
            outEEM(mask) = NaN;

            if dim == 2
                % Transpose so we always work along columns
                outEEM = outEEM';
            end

            [nRows, nCols] = size(outEEM);

            for k = 1:nCols
                col = outEEM(:, k);
                nanIdx = isnan(col);
                if ~any(nanIdx) || all(nanIdx), continue; end

                knownIdx = find(~nanIdx);

                % Find contiguous NaN gaps
                gaps = diff([0; nanIdx; 0]);
                gapStarts = find(gaps == 1);
                gapEnds   = find(gaps == -1) - 1;

                for g = 1:numel(gapStarts)
                    gs = gapStarts(g);
                    ge = gapEnds(g);

                    before = knownIdx(knownIdx < gs);
                    if numel(before) > halfN
                        before = before(end-halfN+1:end);
                    end

                    after = knownIdx(knownIdx > ge);
                    if numel(after) > halfN
                        after = after(1:halfN);
                    end

                    anchors = [before; after];
                    if numel(anchors) < 2, continue; end

                    hasBothSides = ~isempty(before) && ~isempty(after);
                    gapPts = (gs:ge)';

                    if usePolyfit
                        p = min(degree, numel(anchors) - 1);
                        coeffs = polyfit(anchors, col(anchors), p);
                        outEEM(gapPts, k) = polyval(coeffs, gapPts);
                    elseif hasBothSides && numel(anchors) >= 4
                        outEEM(gapPts, k) = interp1(anchors, col(anchors), gapPts, degree);
                    elseif hasBothSides
                        outEEM(gapPts, k) = interp1(anchors, col(anchors), gapPts, 'linear');
                    elseif allowExtrap
                        % Edge: one-sided only, pad with zero on missing side
                        padBefore = isempty(before);
                        padAfter = isempty(after);
                        edgeAnchors = zeros(numel(anchors) + double(padBefore) + double(padAfter), 1);
                        pos = 1;
                        if padBefore
                            edgeAnchors(pos) = 1;
                            pos = pos + 1;
                            col(1) = 0;
                        end
                        edgeAnchors(pos:pos + numel(anchors) - 1) = anchors;
                        pos = pos + numel(anchors);
                        if padAfter
                            edgeAnchors(pos) = nRows;
                            col(nRows) = 0;
                        end
                        anchors = edgeAnchors;
                        if numel(anchors) >= 4
                            outEEM(gapPts, k) = interp1(anchors, col(anchors), gapPts, degree);
                        else
                            outEEM(gapPts, k) = interp1(anchors, col(anchors), gapPts, 'linear');
                        end
                    end
                    % If !allowExtrap and one-sided: stays NaN for the
                    % other direction to handle in 'both' mode
                end
            end

            if dim == 2
                outEEM = outEEM';
            end
        end

        function P = gramSchmidtRows(P)
            % gramSchmidtRows  Gram-Schmidt on rows of P, then normalize.
            a = P';
            q = P';
            for i = 2:size(P, 1)
                for j = 1:(i - 1)
                    denom = q(:, j)' * q(:, j);
                    if denom > 0
                        q(:, i) = q(:, i) - (a(:, i)' * q(:, j)) / denom * q(:, j);
                    end
                end
            end
            P = q';
            for i = 1:size(P, 1)
                rn = norm(P(i, :));
                if rn > 0
                    P(i, :) = P(i, :) / rn;
                end
            end
        end

        function M = buildModel(A, B, C, nS, nEm, nEx)
            % buildModel  Reconstruct 3D tensor from PARAFAC factors.
            %   M(s,j,k) = sum_f A(s,f) * B(j,f) * C(k,f)
            % Build via unfolded Khatri-Rao: X_(1) = A * (C kr B)'
            KB = EEMCleanerCore.khatriRao(C, B);  % (nEm*nEx) x F
            X1 = A * KB';                      % nS x (nEm*nEx)
            M = reshape(X1, [nS, nEm, nEx]);
        end

        function K = khatriRao(A, B)
            % khatriRao  Column-wise Khatri-Rao product.
            [I, F] = size(A);
            J = size(B, 1);
            K = zeros(I * J, F);
            for f = 1:F
                K(:, f) = kron(A(:, f), B(:, f));
            end
        end

        function x = fnnls(ZtZ, Zty)
            % fnnls  Fast Non-Negative Least Squares (Bro & De Jong, 1997).
            %   Solves  min ||b - A*x||^2  s.t. x >= 0
            %   given precomputed ZtZ = A'*A and Zty = A'*b.
            %
            %   Warm-starts from the unconstrained solution and uses
            %   Lawson-Hanson active-set updates. Typically converges
            %   in very few iterations for well-conditioned problems.

            n = size(ZtZ, 1);

            % Regularize if near-singular
            nrm = norm(ZtZ, 1);
            if nrm < eps || rcond(ZtZ) < eps
                ZtZ = ZtZ + 1e-10 * max(nrm, 1) * eye(n);
                nrm = norm(ZtZ, 1);
            end

            gradTol = eps * n * nrm;   % dual tolerance (gradient)
            maxIter = 30 * n;

            % Warm start: unconstrained solution, clamp negatives
            x = zeros(n, 1);
            s = ZtZ \ Zty;
            P = s > 0;
            x(P) = s(P);

            w = Zty - ZtZ * x;

            iter = 0;
            while any(~P & w > gradTol) && iter < maxIter
                iter = iter + 1;

                % Move variable with largest gradient into passive set
                wMasked = w;
                wMasked(P) = -Inf;
                [~, t] = max(wMasked);
                P(t) = true;

                % Solve unconstrained on passive set
                s = zeros(n, 1);
                pIdx = find(P);
                s(pIdx) = ZtZ(pIdx, pIdx) \ Zty(pIdx);

                % Inner loop: remove infeasible variables from passive set
                while any(s(P) <= 0) && iter < maxIter
                    iter = iter + 1;
                    infeas = P & (s <= 0);
                    alpha = min(x(infeas) ./ (x(infeas) - s(infeas)));
                    x = x + alpha * (s - x);
                    P(x < eps & P) = false;
                    x(~P) = 0;
                    s = zeros(n, 1);
                    pIdx = find(P);
                    if ~isempty(pIdx)
                        s(pIdx) = ZtZ(pIdx, pIdx) \ Zty(pIdx);
                    end
                end

                x = s;
                x(~P) = 0;
                w = Zty - ZtZ * x;
            end

            x = max(x, 0);
        end
    end
end
