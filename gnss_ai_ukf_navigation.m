% gnss_ai_ukf_navigation.m — Compare GNSS and AI-feature UKF navigation.
% The script reads SPICE/CSV reference data and runs two complete scaled UKFs.
% Author: Pasquale Marzaioli

clear;
close all;
clc;

%% Configuration, supplied estimate, and required data discovery

projectDirectory = fileparts(mfilename("fullpath"));
functionDirectory = fullfile(projectDirectory, "functions");
miceSourceDirectory = fullfile(projectDirectory, "mice", "src", "mice");
miceLibraryDirectory = fullfile(projectDirectory, "mice", "lib");
assert(isfolder(functionDirectory), ...
    "The project functions directory is missing.");
assert(isfolder(miceSourceDirectory) && isfolder(miceLibraryDirectory), ...
    "Install MICE under mice/ before running this analysis.");
originalPath = path;
pathCleanup = onCleanup(@()path(originalPath));
addpath(miceSourceDirectory);
addpath(miceLibraryDirectory);
addpath(functionDirectory);
assert(exist("cspice_furnsh", "file") == 2 && exist("mice", "file") == 3, ...
    "The installed MICE MATLAB wrappers or MEX library are unavailable.");

muEarth = 398600.4418;       % km^3/s^2
earthJ2 = 1.08262668e-3;
earthEquatorialRadius = 6378.137; % km
initialEpoch = datetime(2027, 5, 2, 1, 0, 0, ...
    "TimeZone", "UTC", "Format", "yyyy-MM-dd'T'HH:mm:ss.SSS");
finalEpoch = datetime(2027, 5, 2, 12, 0, 0, ...
    "TimeZone", "UTC", "Format", "yyyy-MM-dd'T'HH:mm:ss.SSS");
timeStep = 5; % s
epochs = (initialEpoch:seconds(timeStep):finalEpoch).';

initialMean = [-436.489; 872.269; -6904.868; 7.126589; 2.598426; -0.131473];
initialCovariance = diag([25, 25, 25, 0.005, 0.005, 0.005]);
gnssSigma = 0.020; % km
aiRadiusSigma = 10.12; % km
aiAngularSigma = 0.07; % deg
processAccelerationSigma = 3e-7; % km/s^2 per five-second prediction
alpha = 0.01;
beta = 2;
kappa = 0;
randomSeed = 42;
saveFigures = true;
figureDirectory = "plots";

aiFile = char(fullfile(projectDirectory, "ai_ip_measurements.csv"));
kernelDirectory = char(fullfile(projectDirectory, "kernels"));
leapSecondsKernel = char(fullfile(kernelDirectory, "naif0012.tls"));
planetaryConstantsKernel = char(fullfile(kernelDirectory, "pck00010.tpc"));
truthKernel = char(fullfile(kernelDirectory, "future_j2.bsp"));
truthTargetId = -10003001;
requiredFiles = [string(aiFile), string(leapSecondsKernel), ...
    string(planetaryConstantsKernel), string(truthKernel)];
assert(all(isfile(requiredFiles)), ...
    "This analysis requires the AI measurement CSV and named SPICE kernels in the project.");

cspice_furnsh(leapSecondsKernel);
cspice_furnsh(planetaryConstantsKernel);
spiceCleanup = onCleanup(@()cspice_kclear());

initialEt = cspice_str2et(char(initialEpoch));
finalEt = cspice_str2et(char(finalEpoch));
assertSpkCoverage(truthKernel, truthTargetId, initialEt, finalEt);
cspice_furnsh(truthKernel);
fprintf("Using SPK reference target %d from %s.\n", truthTargetId, truthKernel);

%% Read and validate the AI image-processing measurements

aiMeasurements = readAiMeasurements(aiFile, initialEpoch, finalEpoch);
gridOffsets = seconds(aiMeasurements.EpochUTC - initialEpoch) / timeStep;
assert(max(abs(gridOffsets - round(gridOffsets))) < 1e-5, ...
    "AI measurement epochs must lie on the five-second analysis grid.");
aiMeasurements.GridIndex = round(gridOffsets) + 1;
assert(numel(unique(aiMeasurements.GridIndex)) == height(aiMeasurements), ...
    "The AI CSV contains duplicate measurement epochs.");
aiMeasurementAtGridIndex = zeros(numel(epochs), 1);
aiMeasurementAtGridIndex(aiMeasurements.GridIndex) = 1:height(aiMeasurements);
acquisitionMask = aiMeasurementAtGridIndex > 0;

%% SPICE reference trajectory and inertial-to-Earth-fixed rotations

ephemerisTimes = initialEt + seconds(epochs - initialEpoch).';
truthStates = cspice_spkezr(num2str(truthTargetId), ephemerisTimes, ...
    'J2000', 'NONE', 'EARTH');
assert(isequal(size(truthStates), [6, numel(epochs)]), ...
    "The reference SPK did not return one six-state per grid epoch.");
priorError = initialMean - truthStates(:, 1);
priorNees = priorError.' / initialCovariance * priorError;
fprintf("Initial prior error: %.6f km position, %.6f km/s velocity, NEES %.6f.\n", ...
    norm(priorError(1:3)), norm(priorError(4:6)), priorNees);

% The uploaded AI coordinates are generated in IAU_EARTH: direct residual
% checks against the SPK are unbiased in this frame and biased in ITRF93.
inertialToFixed = cspice_pxform('J2000', 'IAU_EARTH', ephemerisTimes);
assert(isequal(size(inertialToFixed), [3, 3, numel(epochs)]), ...
    "The Earth-fixed frame transformation is unavailable over the full interval.");

% Confirm that the selected Earth-fixed frame reproduces the supplied AI
% measurement noise before using it inside the filter.
measurementRotations = inertialToFixed(:, :, aiMeasurements.GridIndex);
measurementPositions = reshape(pagemtimes(measurementRotations, reshape( ...
    truthStates(1:3, aiMeasurements.GridIndex), 3, 1, [])), 3, []);
measurementRadii = vecnorm(measurementPositions, 2, 1).';
expectedAiMeasurements = [measurementRadii, ...
    atan2d(measurementPositions(2, :), measurementPositions(1, :)).', ...
    asind(measurementPositions(3, :).' ./ measurementRadii)];
observedAiMeasurements = aiMeasurements{:, 2:4};
aiPassThroughResiduals = observedAiMeasurements - expectedAiMeasurements;
aiPassThroughResiduals(:, 2) = wrapTo180Local(aiPassThroughResiduals(:, 2));
aiPassThroughRms = sqrt(mean(aiPassThroughResiduals.^2, 1));
assert(abs(aiPassThroughRms(1) - aiRadiusSigma) < 0.2 * aiRadiusSigma ...
    && all(abs(aiPassThroughRms(2:3) - aiAngularSigma) < 0.2 * aiAngularSigma), ...
    "IAU_EARTH does not reproduce the supplied AI measurement noise.");
fprintf("AI pass-through RMS in IAU_EARTH: %.4f km, %.4f deg, %.4f deg.\n", ...
    aiPassThroughRms);

%% Ground tracks from both supplied and SPK initial states

suppliedTrajectory = propagateFixedStep(initialMean, timeStep, numel(epochs), ...
    muEarth, earthJ2, earthEquatorialRadius);
truthInitializedTrajectory = propagateFixedStep(truthStates(:, 1), timeStep, ...
    numel(epochs), muEarth, earthJ2, earthEquatorialRadius);
modelErrors = truthInitializedTrajectory - truthStates;
modelPositionErrors = vecnorm(modelErrors(1:3, :), 2, 1);
modelVelocityErrors = vecnorm(modelErrors(4:6, :), 2, 1);
fprintf("J2 model versus SPK: position RMS %.6f km, final %.6f km; " + ...
    "velocity RMS %.9f km/s, final %.9f km/s.\n", ...
    sqrt(mean(modelPositionErrors.^2)), modelPositionErrors(end), ...
    sqrt(mean(modelVelocityErrors.^2)), modelVelocityErrors(end));

[suppliedLatitude, suppliedLongitude] = groundTrack( ...
    suppliedTrajectory, inertialToFixed);
[truthInitializedLatitude, truthInitializedLongitude] = groundTrack( ...
    truthInitializedTrajectory, inertialToFixed);

plotGroundTrack(suppliedLongitude, suppliedLatitude, acquisitionMask, ...
    "Ground track from the supplied initial state", ...
    "supplied_state_ground_track", saveFigures, figureDirectory);
plotGroundTrack(truthInitializedLongitude, truthInitializedLatitude, acquisitionMask, ...
    "Ground track from the SPK initial state", ...
    "spk_initialized_ground_track", saveFigures, figureDirectory);

%% Simulated GNSS-like Cartesian position fixes

rng(randomSeed, "twister");
gnssNoise = gnssSigma * randn(3, numel(epochs));
gnssMeasurements = truthStates(1:3, :) + gnssNoise;
plotGnssResiduals(epochs, 1000 * gnssNoise, 3000 * gnssSigma, ...
    "GNSS-like Cartesian position-fix residuals", "gnss_measurement_residuals", ...
    saveFigures, figureDirectory);

%% GNSS-like and AI scaled unscented Kalman filters

fprintf("Running the GNSS-like UKF over %d five-second epochs...\n", numel(epochs));
[gnssMeans, gnssCovariances, gnssDiagnostics] = runUnscentedFilter( ...
    initialMean, initialCovariance, ...
    epochs, timeStep, muEarth, earthJ2, earthEquatorialRadius, ...
    alpha, beta, kappa, "gnss", gnssMeasurements, [], ...
    inertialToFixed, gnssSigma, aiRadiusSigma, aiAngularSigma, ...
    processAccelerationSigma);

fprintf("Running the AI-feature UKF over %d epochs and %d updates...\n", ...
    numel(epochs), height(aiMeasurements));
[aiMeans, aiCovariances, aiDiagnostics] = runUnscentedFilter( ...
    initialMean, initialCovariance, ...
    epochs, timeStep, muEarth, earthJ2, earthEquatorialRadius, ...
    alpha, beta, kappa, "ai", [], aiMeasurements, ...
    inertialToFixed, gnssSigma, aiRadiusSigma, aiAngularSigma, ...
    processAccelerationSigma);

%% Cartesian and NTC error assessment

gnssErrors = gnssMeans - truthStates;
aiErrors = aiMeans - truthStates;
gnssPositionErrors = vecnorm(gnssErrors(1:3, :), 2, 1);
gnssVelocityErrors = vecnorm(gnssErrors(4:6, :), 2, 1);
aiPositionErrors = vecnorm(aiErrors(1:3, :), 2, 1);
aiVelocityErrors = vecnorm(aiErrors(4:6, :), 2, 1);
fprintf("GNSS accuracy: position RMS %.6f km, max %.6f km; " + ...
    "velocity RMS %.9f km/s, max %.9f km/s.\n", ...
    sqrt(mean(gnssPositionErrors.^2)), max(gnssPositionErrors), ...
    sqrt(mean(gnssVelocityErrors.^2)), max(gnssVelocityErrors));
fprintf("AI accuracy: position RMS %.6f km, max %.6f km; " + ...
    "velocity RMS %.9f km/s, max %.9f km/s.\n", ...
    sqrt(mean(aiPositionErrors.^2)), max(aiPositionErrors), ...
    sqrt(mean(aiVelocityErrors.^2)), max(aiVelocityErrors));
[gnssPositionBound, gnssVelocityBound] = covarianceNormBounds(gnssCovariances);
[aiPositionBound, aiVelocityBound] = covarianceNormBounds(aiCovariances);

plotFilterNormErrors(epochs, gnssErrors, aiErrors, ...
    gnssPositionBound, gnssVelocityBound, aiPositionBound, aiVelocityBound, ...
    acquisitionMask, "UKF norm errors and trace-based uncertainty envelopes", ...
    "ukf_norm_errors", saveFigures, figureDirectory);

[gnssNtcErrors, gnssNtcSigmas] = transformErrorsToNtc( ...
    gnssErrors, gnssCovariances, truthStates);
[aiNtcErrors, aiNtcSigmas] = transformErrorsToNtc( ...
    aiErrors, aiCovariances, truthStates);

gnssNees = normalizedEstimationError(gnssErrors, gnssCovariances);
aiNees = normalizedEstimationError(aiErrors, aiCovariances);
printFilterConsistency("GNSS-like", gnssDiagnostics, gnssNees, ...
    gnssNtcErrors, gnssNtcSigmas);
printFilterConsistency("AI", aiDiagnostics, aiNees, aiNtcErrors, aiNtcSigmas);

plotNtcErrors(epochs, gnssNtcErrors, gnssNtcSigmas, false(size(acquisitionMask)), ...
    "GNSS-like UKF errors in NTC", "gnss_ukf_ntc_errors", saveFigures, figureDirectory);
plotNtcErrors(epochs, aiNtcErrors, aiNtcSigmas, acquisitionMask, ...
    "AI-feature UKF errors in NTC", "ai_ukf_ntc_errors", saveFigures, figureDirectory);

%% Numerical and statistical verification

sampleStandardDeviation = std(gnssNoise, 0, 2);
assert(all(abs(sampleStandardDeviation - gnssSigma) < 0.05 * gnssSigma), ...
    "GNSS-like sample standard deviations differ by more than five percent from the model.");
sampleMean = mean(gnssNoise, 2);
meanStandardError = gnssSigma / sqrt(numel(epochs));
assert(all(abs(sampleMean) < 4 * meanStandardError), ...
    "GNSS-like sample mean is inconsistent with zero at the four-sigma level.");
assertCovarianceHistory(gnssCovariances, "GNSS-like UKF");
assertCovarianceHistory(aiCovariances, "AI UKF");
assert(all(isfinite(gnssMeans), "all") && all(isfinite(aiMeans), "all"), ...
    "A UKF produced a non-finite state estimate.");
assert(all(isfinite(gnssDiagnostics.Nis(gnssDiagnostics.UpdateMask))) ...
    && all(isfinite(aiDiagnostics.Nis(aiDiagnostics.UpdateMask))), ...
    "A UKF produced a non-finite normalized innovation.");
clear spiceCleanup;
clear pathCleanup;
fprintf("UKF navigation verification passed: reference coverage, statistics, and covariance checks.\n");
