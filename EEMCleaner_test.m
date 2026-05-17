%% EEMCleaner_test - Generate synthetic EEM data for EEM Cleaner.
% EEMCleaner_test creates a small synthetic dataset for testing scatter
% masking and reconstruction in EEM Cleaner.
%
% Authors: Adrian Gomez-Sanchez
% Date Created: 2026-03-08
% License: MIT
% Version: v 4.1
% Reviewed by Lovelace's Square team: Yes
% AI assistance: This code and documentation were prepared with support from
% OpenAI Codex and reviewed by the author.
%
% Detailed script description:
%   The script builds a trilinear fluorescence cube with three components,
%   adds first-order Rayleigh, second-order Rayleigh, Raman scattering, and
%   heteroscedastic noise. It then exports one 2D EEM and one 3D cube to
%   the MATLAB workspace.
%
% Model:
%   X(s,j,k) = sum_f C(s,f) * Em(j,f) * Ex(k,f)
%
% Workspace outputs:
%   EEM        (80 x 100 double): Single EEM sample.
%   EEM3D      (5 x 80 x 100 double): Samples x emission x excitation.
%   emission   (1 x 80 double): Emission wavelength axis in nm.
%   excitation (1 x 100 double): Excitation wavelength axis in nm.
%
% Example:
%   EEMCleaner_test
%   app = EEMCleaner(EEM3D)
%
% See also: EEMCleaner

nEmission   = 80;
nExcitation = 100;
nSamples    = 5;
nComponents = 3;

emission   = linspace(250, 600, nEmission);     % nm
excitation = linspace(220, 500, nExcitation);    % nm

% ---- Define pure spectra for each component ----
% Each component has a Gaussian emission profile and a Gaussian excitation
% profile. The outer product gives the rank-1 EEM landscape.

gauss = @(x, center, width) exp(-((x - center).^2) / (2 * width^2));

% Component 1: tryptophan-like (Ex ~280, Em ~400)
em1 = gauss(emission, 400, 45);
ex1 = gauss(excitation, 280, 30);

% Component 2: humic-like (Ex ~350, Em ~450)
em2 = gauss(emission, 450, 45);
ex2 = gauss(excitation, 350, 25);

% Component 3: protein-like (Ex ~250, Em ~550)
em3 = gauss(emission, 550, 40);
ex3 = gauss(excitation, 250, 25);

% Stack into loading matrices: Em (nEmission x nComponents), Ex (nExcitation x nComponents)
EmLoad = [em1(:), em2(:), em3(:)];
ExLoad = [ex1(:), ex2(:), ex3(:)];

% ---- Concentration scores (nSamples x nComponents) ----
% Deterministic, varying across samples
C = [800, 500, 1000;
     600, 700, 500;
     900, 500, 400;
     400, 600, 350;
     750, 700, 500];

% ---- Build trilinear cube ----
% X(i,j,k) = sum_f C(i,f) * EmLoad(j,f) * ExLoad(k,f)
EEM3D = zeros(nSamples, nEmission, nExcitation);
for s = 1:nSamples
    slice = zeros(nEmission, nExcitation);
    for f = 1:nComponents
        slice = slice + C(s, f) * (EmLoad(:, f) * ExLoad(:, f)');
    end
    EEM3D(s, :, :) = slice;
end

% ---- Add scattering artifacts ----
[Em, Ex] = meshgrid(emission, excitation);
Em = Em'; Ex = Ex';  % nEmission x nExcitation

% First-order Rayleigh scattering (Em = Ex)
rayleigh1 = 1000 * exp(-((Em - Ex).^2) / (2 * 8^2));

% Second-order Rayleigh scattering (Em = 2*Ex)
rayleigh2 = 400 * exp(-((Em - 2 * Ex).^2) / (2 * 12^2));

% Raman scattering (shifted from Rayleigh by ~3400 cm^-1)
ramanShift = 1 ./ (1 ./ Ex - 3400e-7);
raman = 200 * exp(-((Em - ramanShift).^2) / (2 * 10^2));

% Threshold: zero out scattering below 2% of its own peak
rayleigh1(rayleigh1 < 0.02 * max(rayleigh1(:))) = 0;
rayleigh2(rayleigh2 < 0.02 * max(rayleigh2(:))) = 0;
raman(raman < 0.02 * max(raman(:))) = 0;

scattering = rayleigh1 + rayleigh2 + raman;

% Add scattering and heteroscedastic noise to each sample.
rng(42);
for s = 1:nSamples
    slice = squeeze(EEM3D(s, :, :));
    noiseLevel = 0.01 * max(slice(:));  % ~1% of peak signal
    noise = noiseLevel * randn(nEmission, nExcitation);
    EEM3D(s, :, :) = max(0, slice + scattering + noise);
end

% ---- Single sample for 2D testing ----
EEM = squeeze(EEM3D(1, :, :));

clearvars -except EEM EEM3D emission excitation

fprintf('Created: EEM (%dx%d), EEM3D (%dx%dx%d)\n', ...
    size(EEM, 1), size(EEM, 2), ...
    size(EEM3D, 1), size(EEM3D, 2), size(EEM3D, 3));
fprintf('Trilinear model: 3 components + ~1%% noise.\n');
fprintf('Contains Rayleigh (1st+2nd order) and Raman scattering.\n');
fprintf('Axes: emission (%g-%g nm), excitation (%g-%g nm)\n', ...
    emission(1), emission(end), excitation(1), excitation(end));
fprintf('Run EEMCleaner to clean the scattering artifacts.\n');
