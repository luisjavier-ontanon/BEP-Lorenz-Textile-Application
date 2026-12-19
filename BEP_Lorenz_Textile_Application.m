% =========================================================================
% Geometric Mapping of the Lorenz Projection into a Bi-Elliptic Domain:
% Methodology and Textile Application
%
% Author:
%   Luis Javier Ontañón García Pimentel
%
% Description:
%   This script reproduces the Bi-Elliptic Projected Lorenz (BEP Lorenz)
%   representation described in the associated research article. It:
%     1. Integrates the classical Lorenz system and projects the trajectory
%        onto the (x,-z) plane.
%     2. Constructs a bounded target domain formed by two congruent,
%        oppositely inclined elliptical disks.
%     3. Fits independent PCA-based affine maps to the two source lobes,
%        applies both maps to the complete trajectory, and blends their
%        candidate images using logistic weights.
%     4. Checks containment in the union of the target ellipses and applies
%        a global contraction only if it is required.
%     5. Generates the 6,501-sample textile dataset and its EPS artwork.
%     6. Uses a separate 18,501-sample trajectory for the correlation-
%        dimension analysis and exports the corresponding diagnostics.
%
% Article:
%   "Geometric Mapping of the Lorenz Projection into a Bi-Elliptic Domain:
%    Methodology and Textile Application"
%
% Companion GeoGebra construction:
%   https://www.geogebra.org/m/kshfruyu
%
% Software:
%   MATLAB 2026
%
% Reproducibility notes:
%   - ode45 is an adaptive-step solver. The parameter dt specifies the
%     requested output sampling interval, not a fixed internal solver step.
%   - The textile and extended analysis datasets are simulated and mapped
%     independently. Their PCA normalizations are therefore fitted to their
%     respective retained samples.
%   - The correlation sum is evaluated using all admissible unordered pairs
%     after applying the Theiler window. This calculation can be time-
%     consuming for the extended dataset.
%   - The script creates a "results" folder beside this file.
%
% =========================================================================

clearvars;
close all;
clc;

%% 1. SIMULATION AND MAPPING PARAMETERS

% Classical Lorenz system
lorenz.sigma = 10;
lorenz.rho   = 28;
lorenz.beta  = 8/3;
lorenz.x0    = [1; 1; 1];

% Output sampling and transient removal
simulation.t0         = 0;
simulation.dt         = 0.01;
simulation.tTransient = 15;
simulation.tfTextile  = 80;    % 6,501 retained samples
simulation.tfAnalysis = 200;   % 18,501 retained samples

% ODE solver tolerances
simulation.RelTol = 1e-9;
simulation.AbsTol = 1e-12;

% Bi-elliptic target geometry
geometry.a      = 3.0;         % major semiaxis
geometry.b      = 1.75;        % minor semiaxis
geometry.phiDeg = 22;          % inclination angle in degrees
geometry.phi    = deg2rad(geometry.phiDeg);
geometry.uSym   = 0;           % target symmetry-axis coordinate
geometry.vTop  = 0;           % common upper point of the ellipses

% Polygonal approximation used for the independent polyshape check
geometry.nBoundary = 3000;

% Mapping parameters
mapping.eta             = 0.99;
mapping.blendWidth      = 1.2;
mapping.sourceLobeAxis  = 0;       % source-lobe division: x = 0
mapping.contractionStep = 0.9975;
mapping.maxContractionIterations = 300;
mapping.geometryTolerance = 1e-10;

% Correlation-dimension parameters
correlation.W       = 50;
correlation.nR      = 120;
correlation.nPilot  = 200000;
correlation.rngSeed = 2026;

% Scaling intervals used for the reported OLS estimates
correlation.rFitSrc = [0.25, 1.00];
correlation.rFitBEP = [0.05, 0.18];

% Recalculate the Theiler-window sensitivity table
runTheilerSensitivity = true;
correlation.WSensitivity = [25, 50, 100];

% Output directory
scriptDirectory = fileparts(mfilename('fullpath'));
if isempty(scriptDirectory)
    scriptDirectory = pwd;
end
outputDirectory = fullfile(scriptDirectory, 'results');
if ~exist(outputDirectory, 'dir')
    mkdir(outputDirectory);
end

%% 2. CONSTRUCT THE BI-ELLIPTIC TARGET DOMAIN

a   = geometry.a;
b   = geometry.b;
phi = geometry.phi;

% Geometric quantities defining the ellipse centers
geometry.D = sqrt(a^2*cos(phi)^2 + b^2*sin(phi)^2);
geometry.delta = ((a^2-b^2)*sin(phi)*cos(phi))/geometry.D;
geometry.vCenter = geometry.vTop - geometry.D;

geometry.cLeft = [geometry.uSym - geometry.delta, geometry.vCenter];
geometry.cRight = [geometry.uSym + geometry.delta, geometry.vCenter];

% Local orthonormal axes of the left and right ellipses
geometry.e1Left  = [ sin(phi);  cos(phi)];
geometry.e2Left  = [ cos(phi); -sin(phi)];
geometry.e1Right = [-sin(phi);  cos(phi)];
geometry.e2Right = [ cos(phi);  sin(phi)];

% Construct polygonal ellipse boundaries for polyshape verification
theta = linspace(0, 2*pi, geometry.nBoundary + 1);
theta(end) = [];

uLeft = geometry.cLeft(1) ...
    + a*sin(theta)*sin(phi) + b*cos(theta)*cos(phi);
vLeft = geometry.cLeft(2) ...
    + a*sin(theta)*cos(phi) - b*cos(theta)*sin(phi);

uRight = geometry.cRight(1) ...
    - a*sin(theta)*sin(phi) + b*cos(theta)*cos(phi);
vRight = geometry.cRight(2) ...
    + a*sin(theta)*cos(phi) + b*cos(theta)*sin(phi);

leftEllipse  = polyshape(uLeft, vLeft);
rightEllipse = polyshape(uRight, vRight);
targetRegion = union(leftEllipse, rightEllipse);

fprintf('\nBI-ELLIPTIC TARGET GEOMETRY\n');
fprintf('---------------------------------------------\n');
fprintf('Major semiaxis a       : %.4f\n', geometry.a);
fprintf('Minor semiaxis b       : %.4f\n', geometry.b);
fprintf('Inclination phi        : %.4f degrees\n', geometry.phiDeg);
fprintf('Left ellipse center    : (%.6f, %.6f)\n', ...
    geometry.cLeft(1), geometry.cLeft(2));
fprintf('Right ellipse center   : (%.6f, %.6f)\n', ...
    geometry.cRight(1), geometry.cRight(2));
fprintf('Common upper point     : (%.6f, %.6f)\n', ...
    geometry.uSym, geometry.vTop);

%% 3. GENERATE THE TEXTILE DATASET (6,501 SAMPLES)

[tTextileFull, XTextileFull] = simulateLorenzTrajectory( ...
    lorenz, simulation.t0, simulation.tfTextile, simulation);

keepTextile = tTextileFull >= simulation.tTransient;
tTextile = tTextileFull(keepTextile);
XTextile = XTextileFull(keepTextile, :);

% Source projection onto the (x,-z) plane
PTextile = [XTextile(:,1), -XTextile(:,3)];

% Fit and apply the BEP mapping independently to the textile dataset
[QTextile, textileMapInfo] = mapTrajectoryToBEP( ...
    PTextile, geometry, mapping, targetRegion);

fprintf('\nTEXTILE DATASET\n');
fprintf('---------------------------------------------\n');
fprintf('Retained samples       : %d\n', size(PTextile,1));
fprintf('Time interval          : [%.2f, %.2f]\n', ...
    tTextile(1), tTextile(end));
printContainmentDiagnostics(textileMapInfo);

assert(size(PTextile,1) == 6501, ...
    ['The textile dataset does not contain 6,501 samples. ', ...
     'Check tfTextile, dt, and tTransient.']);

%% 4. GENERATE THE EXTENDED ANALYSIS DATASET (18,501 SAMPLES)

[tAnalysisFull, XAnalysisFull] = simulateLorenzTrajectory( ...
    lorenz, simulation.t0, simulation.tfAnalysis, simulation);

keepAnalysis = tAnalysisFull >= simulation.tTransient;
tAnalysis = tAnalysisFull(keepAnalysis);
XAnalysis = XAnalysisFull(keepAnalysis, :);

% Source projection onto the (x,-z) plane
PAnalysis = [XAnalysis(:,1), -XAnalysis(:,3)];

% Fit and apply a separate BEP mapping to the extended analysis dataset
[QAnalysis, analysisMapInfo] = mapTrajectoryToBEP( ...
    PAnalysis, geometry, mapping, targetRegion);

fprintf('\nEXTENDED ANALYSIS DATASET\n');
fprintf('---------------------------------------------\n');
fprintf('Retained samples       : %d\n', size(PAnalysis,1));
fprintf('Time interval          : [%.2f, %.2f]\n', ...
    tAnalysis(1), tAnalysis(end));
printContainmentDiagnostics(analysisMapInfo);

assert(size(PAnalysis,1) == 18501, ...
    ['The extended analysis dataset does not contain 18,501 samples. ', ...
     'Check tfAnalysis, dt, and tTransient.']);

%% 5. EXPORT THE 6,501-SAMPLE TEXTILE ARTWORK

% The MATLAB scatter SizeData property is an area in points squared.
% This setting gives circular markers with an approximately 8 pt diameter.
markerDiameterPt = 8;
markerAreaPt2 = pi*(markerDiameterPt/2)^2;

% Normalized temporal index for the color progression
textileColorIndex = (tTextile - tTextile(1)) ...
    ./ (tTextile(end) - tTextile(1));
textileColorIndex = min(max(textileColorIndex, 0), 1);

% The original script used the same 15-color sequence twice. The repeated
% sequence is retained here to preserve that two-cycle color progression.
anchorColors255 = [
    255 255 255
    225 230 235
    165 175 185
    173 216 230
     70 220 235
     35 195 185
     65 175 255
     70 130 180
     15 110 235
     20  55 170
     65  40 150
      0  18  70
     65  70  80
     35  38  45
     12  12  18
];
anchorColors = [anchorColors255; anchorColors255]/255;

anchorPositions = linspace(0, 1, size(anchorColors,1)).';
colorMapPositions = linspace(0, 1, 512).';
bepColorMap = interp1(anchorPositions, anchorColors, ...
    colorMapPositions, 'linear');
bepColorMap = min(max(bepColorMap, 0), 1);

figGarment = figure( ...
    'Color', [0.10, 0.12, 0.17], ...
    'Name', 'BEP Lorenz textile dataset', ...
    'Units', 'pixels', ...
    'Position', [120, 60, 1100, 860]);

axGarment = axes(figGarment);
axGarment.Color = [0.07, 0.10, 0.18];
hold(axGarment, 'on');

hGarment = scatter(axGarment, ...
    QTextile(:,1), QTextile(:,2), ...
    markerAreaPt2, textileColorIndex);

hGarment.Marker = 'o';
hGarment.MarkerFaceColor = 'flat';
hGarment.MarkerEdgeColor = 'none';

colormap(axGarment, bepColorMap);
caxis(axGarment, [0, 1]);

axis(axGarment, 'equal');
axis(axGarment, 'off');

% Keep the full target-domain proportions in the exported artwork
xMargin = 0.04*(max([uLeft, uRight])-min([uLeft, uRight]));
yMargin = 0.04*(max([vLeft, vRight])-min([vLeft, vRight]));
xlim(axGarment, [min([uLeft, uRight])-xMargin, ...
                 max([uLeft, uRight])+xMargin]);
ylim(axGarment, [min([vLeft, vRight])-yMargin, ...
                 max([vLeft, vRight])+yMargin]);

drawnow;

exportgraphics(figGarment, ...
    fullfile(outputDirectory, 'BEP_garment_6501.eps'), ...
    'ContentType', 'vector');

exportgraphics(figGarment, ...
    fullfile(outputDirectory, 'BEP_garment_6501.png'), ...
    'Resolution', 600);

fprintf('\nTextile artwork exported:\n');
fprintf('  %s\n', fullfile(outputDirectory, 'BEP_garment_6501.eps'));
fprintf('  %s\n', fullfile(outputDirectory, 'BEP_garment_6501.png'));

%% 6. CORRELATION-DIMENSION ANALYSIS (18,501 SAMPLES)

% The source and BEP trajectories used here are the extended analysis
% datasets. The textile artwork above is generated independently from
% the 6,501-sample dataset.

Ysrc = PAnalysis;
Ybep = QAnalysis;
Ncorr = size(Ysrc,1);

assert(size(Ybep,1) == Ncorr, ...
    'The source and BEP datasets must have the same number of samples.');

W = correlation.W;

% Random pilot pairs are used only to select a common radius range.
% The correlation sums themselves are computed from all admissible pairs.
previousRngState = rng;
rng(correlation.rngSeed, 'twister');

iPilot = randi(Ncorr, correlation.nPilot, 1);
jPilot = randi(Ncorr, correlation.nPilot, 1);

invalidPairs = abs(iPilot-jPilot) <= W;
while any(invalidPairs)
    nInvalid = sum(invalidPairs);
    iPilot(invalidPairs) = randi(Ncorr, nInvalid, 1);
    jPilot(invalidPairs) = randi(Ncorr, nInvalid, 1);
    invalidPairs = abs(iPilot-jPilot) <= W;
end

dPilotSrc = hypot( ...
    Ysrc(iPilot,1)-Ysrc(jPilot,1), ...
    Ysrc(iPilot,2)-Ysrc(jPilot,2));

dPilotBEP = hypot( ...
    Ybep(iPilot,1)-Ybep(jPilot,1), ...
    Ybep(iPilot,2)-Ybep(jPilot,2));

dPilotAll = sort([dPilotSrc; dPilotBEP]);

idxLow = max(1, ceil(0.0005*numel(dPilotAll)));
idxHigh = min(numel(dPilotAll), ceil(0.95*numel(dPilotAll)));

rMin = dPilotAll(idxLow);
rMax = dPilotAll(idxHigh);

assert(rMin > 0 && rMax > rMin, ...
    'A valid radius range could not be determined.');

rGrid = logspace(log10(rMin), log10(rMax), correlation.nR);

% Restore the random-number generator state so the script does not
% unintentionally alter random-number operations performed by the user.
rng(previousRngState);

% Number of admissible unordered pairs for |i-j| > W
NadmExpected = (Ncorr-W-1)*(Ncorr-W)/2;

fprintf('\nCORRELATION-DIMENSION ANALYSIS\n');
fprintf('---------------------------------------------\n');
fprintf('Number of samples       : %d\n', Ncorr);
fprintf('Theiler window W        : %d samples\n', W);
fprintf('Temporal exclusion      : %.4f time units\n', W*simulation.dt);
fprintf('Admissible pairs        : %.0f\n', NadmExpected);
fprintf('Radius range            : [%.8f, %.8f]\n', rMin, rMax);

% Exact correlation sums using every admissible unordered pair
correlationTimer = tic;
[Csrc, Cbep, Nadm] = correlationSumTwoTheiler( ...
    Ysrc, Ybep, W, rGrid);
correlationElapsed = toc(correlationTimer);

assert(Nadm == NadmExpected, ...
    'The calculated number of pairs differs from the expected count.');

fprintf('Pair calculation time  : %.2f seconds\n', correlationElapsed);
fprintf('Source C(r_min)         : %.8e\n', Csrc(1));
fprintf('Source C(r_max)         : %.8e\n', Csrc(end));
fprintf('BEP C(r_min)            : %.8e\n', Cbep(1));
fprintf('BEP C(r_max)            : %.8e\n', Cbep(end));

%% 7. CORRELATION-SUM FIGURE (PANEL a)

blue   = [0.10, 0.35, 0.80];
orange = [0.90, 0.35, 0.10];

figCorr = figure( ...
    'Color', 'w', ...
    'Name', 'Correlation sums', ...
    'Position', [100, 100, 900, 650]);

axCorr = axes(figCorr);
hold(axCorr, 'on');
box(axCorr, 'on');
grid(axCorr, 'on');

set(axCorr, ...
    'XScale', 'log', ...
    'YScale', 'log', ...
    'Color', 'w', ...
    'XColor', 'k', ...
    'YColor', 'k', ...
    'FontSize', 13, ...
    'LineWidth', 1);

xlim(axCorr, [rMin, rMax]);
ylim(axCorr, [1e-6, 1]);

validSrc = Csrc > 0;
validBEP = Cbep > 0;

loglog(axCorr, rGrid(validSrc), Csrc(validSrc), ...
    'Color', blue, 'LineWidth', 2);

loglog(axCorr, rGrid(validBEP), Cbep(validBEP), ...
    'Color', orange, 'LineWidth', 2);

xlabel(axCorr, 'Radius r', 'FontSize', 15);
ylabel(axCorr, 'Correlation sum C(r)', 'FontSize', 15);
title(axCorr, '(a)', ...
    'FontSize', 16, 'FontWeight', 'bold', ...
    'Color', 'k', 'Interpreter', 'none');

legend(axCorr, ...
    {'Original Lorenz projection', 'BEP Lorenz representation'}, ...
    'Location', 'best');

%% 8. LOCAL-SLOPE FIGURE AND D2 ESTIMATION (PANEL b)

% Local logarithmic slopes: d(log C)/d(log r)
validSlopeSrc = Csrc > 0 & Csrc < 1;
validSlopeBEP = Cbep > 0 & Cbep < 1;

rSlopeSrc = rGrid(validSlopeSrc);
rSlopeBEP = rGrid(validSlopeBEP);

slopeSrc = gradient(log(Csrc(validSlopeSrc)), log(rSlopeSrc));
slopeBEP = gradient(log(Cbep(validSlopeBEP)), log(rSlopeBEP));

rFitSrc = correlation.rFitSrc;
rFitBEP = correlation.rFitBEP;

[D2src, R2src, SEsrc, nFitSrc, ...
    rUsedSrc, ~, ClineSrc] = ...
    fitCorrelationSlope(rGrid, Csrc, rFitSrc);

[D2bep, R2bep, SEbep, nFitBEP, ...
    rUsedBEP, ~, ClineBEP] = ...
    fitCorrelationSlope(rGrid, Cbep, rFitBEP);

% Overlay the OLS regression segments and mark the selected radius ranges
% in panel (a).
loglog(axCorr, rUsedSrc, ClineSrc, '--', ...
    'Color', blue, 'LineWidth', 2, 'HandleVisibility', 'off');
loglog(axCorr, rUsedBEP, ClineBEP, '--', ...
    'Color', orange, 'LineWidth', 2, 'HandleVisibility', 'off');

xline(axCorr, rFitSrc(1), ':', ...
    'Color', blue, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(axCorr, rFitSrc(2), ':', ...
    'Color', blue, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(axCorr, rFitBEP(1), ':', ...
    'Color', orange, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(axCorr, rFitBEP(2), ':', ...
    'Color', orange, 'LineWidth', 1.2, 'HandleVisibility', 'off');

% Local-slope statistics within the selected scaling intervals
idxSrc = rSlopeSrc >= rFitSrc(1) & rSlopeSrc <= rFitSrc(2);
idxBEP = rSlopeBEP >= rFitBEP(1) & rSlopeBEP <= rFitBEP(2);

sSrc = slopeSrc(idxSrc);
sBEP = slopeBEP(idxBEP);

fprintf('\nCORRELATION-DIMENSION ESTIMATES\n');
fprintf('---------------------------------------------\n');
fprintf('Source D2               : %.6f\n', D2src);
fprintf('Source log-log R2       : %.6f\n', R2src);
fprintf('Source nominal OLS SE   : %.6f\n', SEsrc);
fprintf('Source fit points       : %d\n', nFitSrc);
fprintf('BEP D2                  : %.6f\n', D2bep);
fprintf('BEP log-log R2          : %.6f\n', R2bep);
fprintf('BEP nominal OLS SE      : %.6f\n', SEbep);
fprintf('BEP fit points          : %d\n', nFitBEP);
fprintf('Difference              : %.6f\n', D2src-D2bep);
fprintf('Relative reduction      : %.4f %%\n', ...
    100*(D2src-D2bep)/D2src);

fprintf('\nLOCAL-SLOPE STABILITY\n');
fprintf('---------------------------------------------\n');
fprintf('Source mean / SD / range: %.5f / %.5f / [%.5f, %.5f]\n', ...
    mean(sSrc), std(sSrc), min(sSrc), max(sSrc));
fprintf('BEP mean / SD / range   : %.5f / %.5f / [%.5f, %.5f]\n', ...
    mean(sBEP), std(sBEP), min(sBEP), max(sBEP));

figSlope = figure( ...
    'Color', 'w', ...
    'Name', 'Local correlation slopes', ...
    'Position', [150, 120, 900, 650]);

axSlope = axes(figSlope);
hold(axSlope, 'on');
box(axSlope, 'on');
grid(axSlope, 'on');

set(axSlope, ...
    'XScale', 'log', ...
    'YScale', 'linear', ...
    'Color', 'w', ...
    'XColor', 'k', ...
    'YColor', 'k', ...
    'FontSize', 13, ...
    'LineWidth', 1);

xlim(axSlope, [rMin, rMax]);
ylim(axSlope, [0, 2.5]);

semilogx(axSlope, rSlopeSrc, slopeSrc, ...
    'Color', blue, 'LineWidth', 1.8);

semilogx(axSlope, rSlopeBEP, slopeBEP, ...
    'Color', orange, 'LineWidth', 1.8);

% Emphasize the selected local-slope intervals
semilogx(axSlope, rSlopeSrc(idxSrc), slopeSrc(idxSrc), ...
    '-', 'Color', blue, 'LineWidth', 3.2, ...
    'HandleVisibility', 'off');

semilogx(axSlope, rSlopeBEP(idxBEP), slopeBEP(idxBEP), ...
    '-', 'Color', orange, 'LineWidth', 3.2, ...
    'HandleVisibility', 'off');

% Black horizontal segments show the OLS estimates.
% Circle markers identify the source estimate; square markers identify BEP.
semilogx(axSlope, rFitSrc, [D2src, D2src], ...
    'k-', 'LineWidth', 1.6, 'HandleVisibility', 'off');
semilogx(axSlope, rFitSrc, [D2src, D2src], ...
    'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7, ...
    'LineStyle', 'none', 'HandleVisibility', 'off');

semilogx(axSlope, rFitBEP, [D2bep, D2bep], ...
    'k-', 'LineWidth', 1.6, 'HandleVisibility', 'off');
semilogx(axSlope, rFitBEP, [D2bep, D2bep], ...
    'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 7, ...
    'LineStyle', 'none', 'HandleVisibility', 'off');

% Colored vertical dotted lines identify the fitted radius intervals
xline(axSlope, rFitSrc(1), ':', ...
    'Color', blue, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(axSlope, rFitSrc(2), ':', ...
    'Color', blue, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(axSlope, rFitBEP(1), ':', ...
    'Color', orange, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(axSlope, rFitBEP(2), ':', ...
    'Color', orange, 'LineWidth', 1.2, 'HandleVisibility', 'off');

xlabel(axSlope, 'Radius r', 'FontSize', 15);
ylabel(axSlope, 'Local slope', 'FontSize', 15);
title(axSlope, '(b)', ...
    'FontSize', 16, 'FontWeight', 'bold', ...
    'Color', 'k', 'Interpreter', 'none');

legend(axSlope, ...
    {'Original Lorenz projection', 'BEP Lorenz representation'}, ...
    'Location', 'best');

% Value labels and arrows associate each OLS estimate with its curve.
% The arrow endpoints are specified in data coordinates.
sourceLabelX = 1.65;
sourceLabelY = 1.55;
bepLabelX = 0.32;
bepLabelY = 1.10;

text(axSlope, sourceLabelX, sourceLabelY, ...
    sprintf('$D_2^{(\\mathrm{src})}=%.3f$', D2src), ...
    'Interpreter', 'latex', 'Color', blue, ...
    'FontSize', 17, 'FontWeight', 'bold');

text(axSlope, bepLabelX, bepLabelY, ...
    sprintf('$D_2^{(\\mathrm{BEP})}=%.3f$', D2bep), ...
    'Interpreter', 'latex', 'Color', orange, ...
    'FontSize', 17, 'FontWeight', 'bold');

drawnow;
addDataArrow(figSlope, axSlope, ...
    [sourceLabelX, sourceLabelY-0.05], [1.05, D2src+0.02], blue);
addDataArrow(figSlope, axSlope, ...
    [bepLabelX-0.02, bepLabelY+0.08], [0.10, D2bep+0.02], orange);

%% 9. EXPORT CORRELATION-DIMENSION FIGURES

exportgraphics(figCorr, ...
    fullfile(outputDirectory, 'fig_corr_sums.png'), ...
    'Resolution', 600);
exportgraphics(figCorr, ...
    fullfile(outputDirectory, 'fig_corr_sums.eps'), ...
    'ContentType', 'vector');

exportgraphics(figSlope, ...
    fullfile(outputDirectory, 'fig_local_slopes.png'), ...
    'Resolution', 600);
exportgraphics(figSlope, ...
    fullfile(outputDirectory, 'fig_local_slopes.eps'), ...
    'ContentType', 'vector');

fprintf('\nCorrelation-dimension figures exported to:\n');
fprintf('  %s\n', outputDirectory);

%% 10. THEILER-WINDOW SENSITIVITY ANALYSIS

DimensionResults = table( ...
    ["Original"; "BEP"], ...
    [D2src; D2bep], ...
    [R2src; R2bep], ...
    [SEsrc; SEbep], ...
    [rFitSrc(1); rFitBEP(1)], ...
    [rFitSrc(2); rFitBEP(2)], ...
    repmat(Nadm, 2, 1), ...
    'VariableNames', { ...
    'Representation', 'D2', 'R2_loglog', 'SE_OLS', ...
    'r_min', 'r_max', 'N_adm'});

writetable(DimensionResults, ...
    fullfile(outputDirectory, 'correlation_dimension_estimates.csv'));

if runTheilerSensitivity

    nWindows = numel(correlation.WSensitivity);

    D2srcW = nan(nWindows,1);
    D2bepW = nan(nWindows,1);
    R2srcW = nan(nWindows,1);
    R2bepW = nan(nWindows,1);

    fprintf('\nTHEILER-WINDOW SENSITIVITY\n');
    fprintf('This step recomputes the exact pair counts for each W.\n');

    for k = 1:nWindows
        Wk = correlation.WSensitivity(k);

        [CsrcW, CbepW] = correlationSumTwoTheiler( ...
            Ysrc, Ybep, Wk, rGrid);

        [dSource, rSource] = ...
            fitCorrelationSlope(rGrid, CsrcW, rFitSrc);
        [dBEP, rBEP] = ...
            fitCorrelationSlope(rGrid, CbepW, rFitBEP);

        D2srcW(k) = dSource;
        R2srcW(k) = rSource;
        D2bepW(k) = dBEP;
        R2bepW(k) = rBEP;
    end

    TheilerResults = table( ...
        correlation.WSensitivity(:), ...
        D2srcW, D2bepW, R2srcW, R2bepW, ...
        'VariableNames', { ...
        'TheilerWindow', 'D2_Source', 'D2_BEP', ...
        'R2_Source', 'R2_BEP'});

    disp(TheilerResults);

    writetable(TheilerResults, ...
        fullfile(outputDirectory, 'theiler_sensitivity.csv'));

    figTheiler = figure( ...
        'Color', 'w', ...
        'Name', 'Theiler-window sensitivity', ...
        'Position', [200, 150, 800, 550]);

    axTheiler = axes(figTheiler);
    hold(axTheiler, 'on');
    box(axTheiler, 'on');
    grid(axTheiler, 'on');

    plot(axTheiler, correlation.WSensitivity, D2srcW, '-o', ...
        'LineWidth', 1.8, 'MarkerSize', 7);
    plot(axTheiler, correlation.WSensitivity, D2bepW, '-s', ...
        'LineWidth', 1.8, 'MarkerSize', 7);

    xlabel(axTheiler, 'Theiler window W');
    ylabel(axTheiler, 'Estimated correlation dimension D_2');
    legend(axTheiler, ...
        {'Original Lorenz projection', 'BEP Lorenz representation'}, ...
        'Location', 'best');
    title(axTheiler, 'Sensitivity of D_2 to the Theiler window');

    exportgraphics(figTheiler, ...
        fullfile(outputDirectory, 'theiler_sensitivity.png'), ...
        'Resolution', 600);
    exportgraphics(figTheiler, ...
        fullfile(outputDirectory, 'theiler_sensitivity.eps'), ...
        'ContentType', 'vector');
end

%% 11. SAVE NUMERICAL OUTPUTS

save(fullfile(outputDirectory, 'BEP_Lorenz_numerical_outputs.mat'), ...
    'tTextile', 'PTextile', 'QTextile', ...
    'tAnalysis', 'PAnalysis', 'QAnalysis', ...
    'DimensionResults', 'correlation', 'geometry', 'mapping');

fprintf('\nPROCESS COMPLETED\n');
fprintf('---------------------------------------------\n');
fprintf('Textile samples             : %d\n', size(QTextile,1));
fprintf('Extended analysis samples   : %d\n', size(QAnalysis,1));
fprintf('Source correlation dimension: %.6f\n', D2src);
fprintf('BEP correlation dimension   : %.6f\n', D2bep);
fprintf('Output directory            : %s\n', outputDirectory);

%% LOCAL FUNCTIONS

function [t, X] = simulateLorenzTrajectory(lorenz, t0, tf, simulation)
%SIMULATELORENZTRAJECTORY Integrate the classical Lorenz system.
% The requested output times are uniformly spaced by simulation.dt.
% ode45 uses adaptive internal integration steps.

    tspan = t0:simulation.dt:tf;

    options = odeset( ...
        'RelTol', simulation.RelTol, ...
        'AbsTol', simulation.AbsTol);

    [t, X] = ode45( ...
        @(time, state) lorenzODE(time, state, ...
        lorenz.sigma, lorenz.rho, lorenz.beta), ...
        tspan, lorenz.x0, options);
end

function dx = lorenzODE(~, x, sigma, rho, beta)
%LORENZODE Right-hand side of the classical Lorenz system.

    dx = zeros(3,1);
    dx(1) = sigma*(x(2)-x(1));
    dx(2) = x(1)*(rho-x(3))-x(2);
    dx(3) = x(1)*x(2)-beta*x(3);
end

function [Q, info] = mapTrajectoryToBEP(P, geometry, mapping, targetRegion)
%MAPTRAJECTORYTOBEP Map a source (x,-z) trajectory into the BEP domain.
%
% PCA parameters are fitted separately to the left and right source lobes.
% Both fitted maps are then evaluated for every source point and their
% candidate images are combined using complementary logistic weights.

    sourceAxis = mapping.sourceLobeAxis;

    idxLeft = P(:,1) <= sourceAxis;
    idxRight = P(:,1) > sourceAxis;

    if ~any(idxLeft) || ~any(idxRight)
        error('Both source lobes must contain at least one sample.');
    end

    mapLeft = fitLobeToEllipse( ...
        P(idxLeft,:), geometry.cLeft, ...
        geometry.e1Left, geometry.e2Left, ...
        geometry.a, geometry.b, mapping.eta);

    mapRight = fitLobeToEllipse( ...
        P(idxRight,:), geometry.cRight, ...
        geometry.e1Right, geometry.e2Right, ...
        geometry.a, geometry.b, mapping.eta);

    % Evaluate both lobe-specific transformations over all samples.
    QleftAll = applyEllipseMap(P, mapLeft);
    QrightAll = applyEllipseMap(P, mapRight);

    % Logistic blending based on the source horizontal coordinate.
    wRight = 1 ./ (1 + exp(-(P(:,1)-sourceAxis)/mapping.blendWidth));
    wLeft = 1-wRight;

    Q = wLeft.*QleftAll + wRight.*QrightAll;

    % The contraction anchor must belong to the target union.
    anchor = [geometry.uSym, geometry.vCenter];
    anchorInside = isInsideBiEllipse(anchor, geometry, ...
        mapping.geometryTolerance);

    if ~anchorInside
        error(['The global-contraction anchor is outside the target ', ...
               'domain. Choose a valid anchor before using contraction.']);
    end

    Qinitial = Q;
    insideInitial = isInsideBiEllipse( ...
        Q, geometry, mapping.geometryTolerance);

    contractionApplied = false;
    shrinkFactor = 1;
    iterations = 0;

    if ~all(insideInitial)
        contractionApplied = true;

        while iterations < mapping.maxContractionIterations
            iterations = iterations+1;
            shrinkFactor = shrinkFactor*mapping.contractionStep;

            Q = anchor + shrinkFactor*(Qinitial-anchor);

            insideCurrent = isInsideBiEllipse( ...
                Q, geometry, mapping.geometryTolerance);

            if all(insideCurrent)
                break;
            end
        end
    end

    insideFinal = isInsideBiEllipse( ...
        Q, geometry, mapping.geometryTolerance);

    if ~all(insideFinal)
        error(['Containment was not achieved after the maximum ', ...
               'number of global-contraction iterations.']);
    end

    % Independent numerical check using the polygonal polyshape union.
    insidePolyshape = isinterior(targetRegion, Q(:,1), Q(:,2));

    info.nSamples = size(P,1);
    info.insideAnalyticInitial = sum(insideInitial);
    info.insideAnalyticFinal = sum(insideFinal);
    info.insidePolyshapeFinal = sum(insidePolyshape);
    info.contractionApplied = contractionApplied;
    info.shrinkFactor = shrinkFactor;
    info.iterations = iterations;
    info.mapLeft = mapLeft;
    info.mapRight = mapRight;
end

function inside = isInsideBiEllipse(P, geometry, tolerance)
%ISINSIDEBIELLIPSE Analytic point-in-union test for the two ellipses.

    P = reshape(P, [], 2);

    dLeft = P-geometry.cLeft;
    dRight = P-geometry.cRight;

    xiLeft = dLeft*geometry.e1Left;
    zetaLeft = dLeft*geometry.e2Left;

    xiRight = dRight*geometry.e1Right;
    zetaRight = dRight*geometry.e2Right;

    FLeft = (xiLeft/geometry.a).^2 + (zetaLeft/geometry.b).^2;
    FRight = (xiRight/geometry.a).^2 + (zetaRight/geometry.b).^2;

    inside = (FLeft <= 1+tolerance) | (FRight <= 1+tolerance);
end

function printContainmentDiagnostics(info)
%PRINTCONTAINMENTDIAGNOSTICS Display the mapping-containment results.

    fprintf('Analytically contained   : %d / %d\n', ...
        info.insideAnalyticFinal, info.nSamples);
    fprintf('Polyshape contained      : %d / %d\n', ...
        info.insidePolyshapeFinal, info.nSamples);
    fprintf('Contraction applied      : %d\n', info.contractionApplied);
    fprintf('Final contraction factor : %.6f\n', info.shrinkFactor);
    fprintf('Contraction iterations   : %d\n', info.iterations);
end

function map = fitLobeToEllipse(Praw, targetCenter, e1, e2, a, b, eta)
%FITLOBETTOELLIPSE Fit a deterministic PCA-based affine map for one lobe.

    if size(Praw,1) < 3
        error('At least three samples are required to fit a lobe.');
    end

    sourceCenter = mean(Praw,1);
    centeredData = Praw-sourceCenter;

    covarianceMatrix = cov(centeredData);
    [eigenvectors, eigenvalueMatrix] = eig(covarianceMatrix);
    [~, order] = sort(diag(eigenvalueMatrix), 'descend');

    % Fix the sign of the principal eigenvector to make the PCA orientation
    % deterministic. The second vector completes a right-handed basis.
    v1 = eigenvectors(:,order(1));
    [~, largestComponent] = max(abs(v1));

    if v1(largestComponent) < 0
        v1 = -v1;
    end

    v2 = [-v1(2); v1(1)];
    V = [v1, v2];

    principalCoordinates = centeredData*V;

    r1 = max(abs(principalCoordinates(:,1)));
    r2 = max(abs(principalCoordinates(:,2)));

    r1 = max(r1, eps);
    r2 = max(r2, eps);

    radialMaximum = max(sqrt( ...
        (principalCoordinates(:,1)/r1).^2 + ...
        (principalCoordinates(:,2)/r2).^2));
    radialMaximum = max(radialMaximum, eps);

    map.sourceCenter = sourceCenter;
    map.V = V;
    map.r1 = r1;
    map.r2 = r2;
    map.radialMaximum = radialMaximum;
    map.targetCenter = targetCenter(:).';
    map.e1 = e1(:).';
    map.e2 = e2(:).';
    map.a = a;
    map.b = b;
    map.eta = eta;
end

function Q = applyEllipseMap(P, map)
%APPLYELLIPSEMAP Apply a fitted PCA-normalization and affine ellipse map.

    centeredData = P-map.sourceCenter;
    principalCoordinates = centeredData*map.V;

    n1 = (map.eta/map.radialMaximum) ...
        *(principalCoordinates(:,1)/map.r1);
    n2 = (map.eta/map.radialMaximum) ...
        *(principalCoordinates(:,2)/map.r2);

    Q = map.targetCenter ...
        + [map.a*n1, map.b*n2]*[map.e1; map.e2];
end

function [C1, C2, nAdmissible] = correlationSumTwoTheiler( ...
    Y1, Y2, W, radiusGrid)
%CORRELATIONSUMTWOTHEILER Exact correlation sums for two point sets.
%
% All unordered pairs satisfying |i-j| > W are included. Distances are
% processed in blocks indexed by the first sample, avoiding storage of a
% full N-by-N distance matrix.

    N = size(Y1,1);

    if size(Y2,1) ~= N
        error('The two trajectories must contain the same number of points.');
    end

    if W < 0 || W ~= floor(W) || W >= N-1
        error('The Theiler window is invalid.');
    end

    radiusGrid = radiusGrid(:).';

    if any(diff(radiusGrid) <= 0) || any(radiusGrid <= 0)
        error('The radius grid must be positive and strictly increasing.');
    end

    nAdmissible = (N-W-1)*(N-W)/2;

    edges = [0, radiusGrid, Inf];
    histogram1 = zeros(1, numel(edges)-1);
    histogram2 = zeros(1, numel(edges)-1);

    for i = 1:(N-W-1)
        firstJ = i+W+1;

        dx1 = Y1(firstJ:N,1)-Y1(i,1);
        dy1 = Y1(firstJ:N,2)-Y1(i,2);
        distances1 = hypot(dx1,dy1);

        dx2 = Y2(firstJ:N,1)-Y2(i,1);
        dy2 = Y2(firstJ:N,2)-Y2(i,2);
        distances2 = hypot(dx2,dy2);

        histogram1 = histogram1 + histcounts(distances1, edges);
        histogram2 = histogram2 + histcounts(distances2, edges);
    end

    cumulative1 = cumsum(histogram1(1:end-1));
    cumulative2 = cumsum(histogram2(1:end-1));

    C1 = cumulative1/nAdmissible;
    C2 = cumulative2/nAdmissible;
end

function [D2, R2, SE, nFit, rUsed, CUsed, Cline] = ...
    fitCorrelationSlope(radius, correlationSum, radiusRange)
%FITCORRELATIONSLOPE Estimate D2 by OLS in the selected log-log interval.

    idx = radius >= radiusRange(1) & ...
          radius <= radiusRange(2) & ...
          correlationSum > 0 & correlationSum < 1;

    rUsed = radius(idx);
    CUsed = correlationSum(idx);
    nFit = numel(rUsed);

    if nFit < 3
        error(['The selected scaling interval contains fewer than ', ...
               'three valid points.']);
    end

    x = log(rUsed(:));
    y = log(CUsed(:));

    coefficients = polyfit(x,y,1);
    D2 = coefficients(1);

    yHat = polyval(coefficients,x);

    SSE = sum((y-yHat).^2);
    SST = sum((y-mean(y)).^2);

    if SST > 0
        R2 = 1-SSE/SST;
    else
        R2 = NaN;
    end

    Sxx = sum((x-mean(x)).^2);
    SE = sqrt((SSE/(nFit-2))/Sxx);

    Cline = exp(yHat);
end

function addDataArrow(fig, ax, tailData, headData, arrowColor)
%ADDDATAARROW Add a figure annotation arrow specified in axes data units.
% This helper supports a logarithmic x-axis and a linear y-axis.

    drawnow;

    originalUnits = ax.Units;
    ax.Units = 'normalized';
    axesPosition = ax.Position;
    ax.Units = originalUnits;

    xLimits = ax.XLim;
    yLimits = ax.YLim;

    if strcmpi(ax.XScale, 'log')
        xTailFraction = (log10(tailData(1))-log10(xLimits(1))) ...
            /(log10(xLimits(2))-log10(xLimits(1)));
        xHeadFraction = (log10(headData(1))-log10(xLimits(1))) ...
            /(log10(xLimits(2))-log10(xLimits(1)));
    else
        xTailFraction = (tailData(1)-xLimits(1))/diff(xLimits);
        xHeadFraction = (headData(1)-xLimits(1))/diff(xLimits);
    end

    yTailFraction = (tailData(2)-yLimits(1))/diff(yLimits);
    yHeadFraction = (headData(2)-yLimits(1))/diff(yLimits);

    xTailFigure = axesPosition(1)+xTailFraction*axesPosition(3);
    xHeadFigure = axesPosition(1)+xHeadFraction*axesPosition(3);
    yTailFigure = axesPosition(2)+yTailFraction*axesPosition(4);
    yHeadFigure = axesPosition(2)+yHeadFraction*axesPosition(4);

    annotation(fig, 'textarrow', ...
        [xTailFigure, xHeadFigure], ...
        [yTailFigure, yHeadFigure], ...
        'Color', arrowColor, ...
        'LineWidth', 1.1, ...
        'HeadLength', 8, ...
        'HeadWidth', 8);
end
