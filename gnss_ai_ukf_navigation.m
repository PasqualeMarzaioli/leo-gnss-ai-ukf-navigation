% gnss_ai_ukf_navigation.m — Compare GNSS and AI-feature UKF navigation.
% The script reads SPICE/CSV truth data and runs two complete scaled UKFs.
% Author: Pasquale Marzaioli

clear;
close all;
clc;

%% Configuration, supplied estimate, and required data discovery

projectDirectory = fileparts(mfilename("fullpath"));
originalPath = path;
pathCleanup = onCleanup(@()path(originalPath));
addpath(fullfile(projectDirectory, "mice", "src", "mice"));
addpath(fullfile(projectDirectory, "mice", "lib"));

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
fprintf("Using SPK truth target %d from %s.\n", truthTargetId, truthKernel);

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

%% SPICE ground truth and inertial-to-Earth-fixed rotations

ephemerisTimes = initialEt + seconds(epochs - initialEpoch).';
truthStates = cspice_spkezr(num2str(truthTargetId), ephemerisTimes, ...
    'J2000', 'NONE', 'EARTH');
assert(isequal(size(truthStates), [6, numel(epochs)]), ...
    "The ground-truth SPK did not return one six-state per grid epoch.");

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

%% Simulated GNSS position measurements

rng(randomSeed, "twister");
gnssNoise = gnssSigma * randn(3, numel(epochs));
gnssMeasurements = truthStates(1:3, :) + gnssNoise;
plotGnssResiduals(epochs, 1000 * gnssNoise, 3000 * gnssSigma, ...
    "GNSS pass-through residuals", "gnss_measurement_residuals", ...
    saveFigures, figureDirectory);

%% GNSS and AI scaled unscented Kalman filters

fprintf("Running the GNSS UKF over %d five-second epochs...\n", numel(epochs));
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
[gnssPositionBound, gnssVelocityBound] = covarianceNormBounds(gnssCovariances);
[aiPositionBound, aiVelocityBound] = covarianceNormBounds(aiCovariances);

plotFilterNormErrors(epochs, gnssErrors, aiErrors, ...
    gnssPositionBound, gnssVelocityBound, aiPositionBound, aiVelocityBound, ...
    acquisitionMask, "UKF norm errors and three-sigma bounds", ...
    "ukf_norm_errors", saveFigures, figureDirectory);

[gnssNtcErrors, gnssNtcSigmas] = transformErrorsToNtc( ...
    gnssErrors, gnssCovariances, truthStates);
[aiNtcErrors, aiNtcSigmas] = transformErrorsToNtc( ...
    aiErrors, aiCovariances, truthStates);

gnssNees = normalizedEstimationError(gnssErrors, gnssCovariances);
aiNees = normalizedEstimationError(aiErrors, aiCovariances);
printFilterConsistency("GNSS", gnssDiagnostics, gnssNees, ...
    gnssNtcErrors, gnssNtcSigmas);
printFilterConsistency("AI", aiDiagnostics, aiNees, aiNtcErrors, aiNtcSigmas);

plotNtcErrors(epochs, gnssNtcErrors, gnssNtcSigmas, false(size(acquisitionMask)), ...
    "GNSS UKF errors in NTC", "gnss_ukf_ntc_errors", saveFigures, figureDirectory);
plotNtcErrors(epochs, aiNtcErrors, aiNtcSigmas, acquisitionMask, ...
    "AI-feature UKF errors in NTC", "ai_ukf_ntc_errors", saveFigures, figureDirectory);

%% Numerical and statistical verification

sampleStandardDeviation = std(gnssNoise, 0, 2);
assert(all(abs(sampleStandardDeviation - gnssSigma) < 0.05 * gnssSigma), ...
    "GNSS sample standard deviations differ by more than five percent from the model.");
sampleMean = mean(gnssNoise, 2);
meanStandardError = gnssSigma / sqrt(numel(epochs));
assert(all(abs(sampleMean) < 4 * meanStandardError), ...
    "GNSS sample mean is inconsistent with zero at the four-sigma level.");
assertCovarianceHistory(gnssCovariances, "GNSS UKF");
assertCovarianceHistory(aiCovariances, "AI UKF");
assert(all(isfinite(gnssMeans), "all") && all(isfinite(aiMeans), "all"), ...
    "A UKF produced a non-finite state estimate.");
assert(all(isfinite(gnssDiagnostics.Nis(gnssDiagnostics.UpdateMask))) ...
    && all(isfinite(aiDiagnostics.Nis(aiDiagnostics.UpdateMask))), ...
    "A UKF produced a non-finite normalized innovation.");
clear spiceCleanup;
clear pathCleanup;
fprintf("UKF navigation verification passed: truth coverage, statistics, and covariance checks.\n");

%% Local functions

function derivative = j2Dynamics(state, mu, j2, equatorialRadius)
% Evaluate Earth point-mass and J2 acceleration in the inertial frame.
position = state(1:3, :);
radius = vecnorm(position, 2, 1);
zRatioSquared = (position(3, :) ./ radius).^2;
j2Factor = 1.5 * j2 * mu * equatorialRadius^2 ./ radius.^5;
acceleration = -mu * position ./ radius.^3 + j2Factor .* [ ...
    position(1, :) .* (5 * zRatioSquared - 1); ...
    position(2, :) .* (5 * zRatioSquared - 1); ...
    position(3, :) .* (5 * zRatioSquared - 3)];
derivative = [state(4:6, :); acceleration];
end

function nextState = rk4Step(state, step, mu, j2, equatorialRadius)
% Advance one five-second interval with the fourth-order Runge-Kutta method.
k1 = j2Dynamics(state, mu, j2, equatorialRadius);
k2 = j2Dynamics(state + step * k1 / 2, mu, j2, equatorialRadius);
k3 = j2Dynamics(state + step * k2 / 2, mu, j2, equatorialRadius);
k4 = j2Dynamics(state + step * k3, mu, j2, equatorialRadius);
nextState = state + step * (k1 + 2 * k2 + 2 * k3 + k4) / 6;
end

function history = propagateFixedStep(initialState, step, count, mu, j2, radius)
% Propagate a complete trajectory on the uniform five-second time grid.
history = zeros(6, count);
history(:, 1) = initialState;
for index = 2:count
    history(:, index) = rk4Step(history(:, index - 1), step, mu, j2, radius);
end
end

function [means, covariances, diagnostics] = runUnscentedFilter( ...
    initialMean, initialCovariance, ...
    epochs, step, mu, j2, radius, alpha, beta, kappa, mode, ...
    gnssMeasurements, aiMeasurements, rotations, gnssSigma, radiusSigma, ...
    angleSigma, processAccelerationSigma)
% Run one scaled UKF, predicting at every grid point and updating when data exist.
count = numel(epochs);
means = zeros(6, count);
covariances = zeros(6, 6, count);
currentMean = initialMean;
currentCovariance = initialCovariance;
processNoiseMapping = [0.5 * step^2 * eye(3); step * eye(3)];
processNoise = processAccelerationSigma^2 * ...
    (processNoiseMapping * processNoiseMapping.');
diagnostics = struct('Nis', NaN(count, 1), 'UpdateMask', false(count, 1), ...
    'MeasurementDimension', zeros(count, 1));
if mode == "ai"
    measurementAtIndex = zeros(count, 1);
    measurementAtIndex(aiMeasurements.GridIndex) = 1:height(aiMeasurements);
else
    measurementAtIndex = (1:count).';
end

for index = 1:count
    [sigmaPoints, meanWeights, covarianceWeights] = sigmaPointSet( ...
        currentMean, currentCovariance, alpha, beta, kappa);
    if index > 1
        sigmaPoints = rk4Step(sigmaPoints, step, mu, j2, radius);
        [currentMean, currentCovariance] = sigmaStatistics( ...
            sigmaPoints, meanWeights, covarianceWeights);
        currentCovariance = currentCovariance + processNoise;
        [sigmaPoints, meanWeights, covarianceWeights] = sigmaPointSet( ...
            currentMean, currentCovariance, alpha, beta, kappa);
    end

    measurementIndex = measurementAtIndex(index);
    if measurementIndex > 0
        if mode == "gnss"
            measurementSigmaPoints = sigmaPoints(1:3, :);
            measurement = gnssMeasurements(:, index);
            measurementNoise = gnssSigma^2 * eye(3);
            periodicComponent = 0;
        else
            measurementSigmaPoints = aiMeasurementFunction( ...
                sigmaPoints, rotations(:, :, index));
            measurement = [aiMeasurements.RadiusKm(measurementIndex); ...
                aiMeasurements.LongitudeDeg(measurementIndex); ...
                aiMeasurements.LatitudeDeg(measurementIndex)];
            measurementNoise = diag([radiusSigma^2, angleSigma^2, angleSigma^2]);
            periodicComponent = 2;
        end
        [currentMean, currentCovariance, innovation, innovationCovariance] = ...
            unscentedUpdate( ...
            currentMean, currentCovariance, sigmaPoints, measurementSigmaPoints, ...
            measurement, measurementNoise, meanWeights, covarianceWeights, periodicComponent);
        diagnostics.Nis(index) = innovation.' / innovationCovariance * innovation;
        diagnostics.UpdateMask(index) = true;
        diagnostics.MeasurementDimension(index) = numel(innovation);
    end
    means(:, index) = currentMean;
    covariances(:, :, index) = currentCovariance;

    if mod(index, 1000) == 0
        fprintf("  UKF progress: %d/%d\n", index, count);
    end
end
end

function [points, meanWeights, covarianceWeights] = sigmaPointSet( ...
    meanState, covariance, alpha, beta, kappa)
% Construct the scaled Julier-Uhlmann sigma points with a PSD-safe square root.
dimension = numel(meanState);
lambda = alpha^2 * (dimension + kappa) - dimension;
scale = dimension + lambda;
squareRoot = covarianceSquareRoot(scale * covariance);
points = [meanState, meanState + squareRoot, meanState - squareRoot];
meanWeights = [lambda / scale; repmat(1 / (2 * scale), 2 * dimension, 1)];
covarianceWeights = meanWeights;
covarianceWeights(1) = covarianceWeights(1) + 1 - alpha^2 + beta;
end

function squareRoot = covarianceSquareRoot(covariance)
% Factor a symmetric PSD covariance while repairing only roundoff-level negatives.
covariance = (covariance + covariance.') / 2;
[squareRoot, factorizationFailure] = chol(covariance, "lower");
if factorizationFailure == 0
    return;
end
[eigenvectors, eigenvalues] = eig(covariance, "vector");
scale = max(1, max(abs(eigenvalues)));
assert(min(eigenvalues) > -1e-10 * scale, ...
    "A covariance became materially indefinite.");
eigenvalues = max(eigenvalues, 1e-15 * scale);
squareRoot = eigenvectors * diag(sqrt(eigenvalues));
end

function [meanState, covariance] = sigmaStatistics(points, meanWeights, covarianceWeights)
% Recover weighted mean and covariance from propagated state sigma points.
meanState = points * meanWeights;
centered = points - meanState;
covariance = (centered .* covarianceWeights.') * centered.';
covariance = (covariance + covariance.') / 2;
end

function measurementPoints = aiMeasurementFunction(statePoints, rotation)
% Map inertial sigma points to ECEF radius, longitude, and geocentric latitude.
fixedPosition = rotation * statePoints(1:3, :);
radialDistance = vecnorm(fixedPosition, 2, 1);
longitude = atan2d(fixedPosition(2, :), fixedPosition(1, :));
latitude = asind(fixedPosition(3, :) ./ radialDistance);
measurementPoints = [radialDistance; longitude; latitude];
end

function [updatedMean, updatedCovariance, innovation, measurementCovariance] = ...
    unscentedUpdate(priorMean, priorCovariance, ...
    statePoints, measurementPoints, measurement, measurementNoise, ...
    meanWeights, covarianceWeights, periodicComponent)
% Apply the nonlinear measurement update, including longitude periodicity.
predictedMeasurement = measurementPoints * meanWeights;
if periodicComponent > 0
    referenceAngle = measurementPoints(periodicComponent, 1);
    angleDeviations = wrapTo180Local( ...
        measurementPoints(periodicComponent, :) - referenceAngle);
    predictedMeasurement(periodicComponent) = wrapTo180Local( ...
        referenceAngle + angleDeviations * meanWeights);
end

stateDeviations = statePoints - priorMean;
measurementDeviations = measurementPoints - predictedMeasurement;
innovation = measurement - predictedMeasurement;
if periodicComponent > 0
    measurementDeviations(periodicComponent, :) = wrapTo180Local( ...
        measurementDeviations(periodicComponent, :));
    innovation(periodicComponent) = wrapTo180Local(innovation(periodicComponent));
end

measurementCovariance = (measurementDeviations .* covarianceWeights.') ...
    * measurementDeviations.' + measurementNoise;
crossCovariance = (stateDeviations .* covarianceWeights.') * measurementDeviations.';
kalmanGain = crossCovariance / measurementCovariance;
updatedMean = priorMean + kalmanGain * innovation;
updatedCovariance = priorCovariance - kalmanGain * measurementCovariance * kalmanGain.';
updatedCovariance = (updatedCovariance + updatedCovariance.') / 2;
end

function [latitude, longitude] = groundTrack(states, rotations)
% Convert inertial position histories to geocentric latitude and wrapped longitude.
count = size(states, 2);
fixedPosition = reshape(pagemtimes(rotations, reshape(states(1:3, :), 3, 1, count)), ...
    3, count);
radius = vecnorm(fixedPosition, 2, 1);
latitude = asind(fixedPosition(3, :) ./ radius).';
longitude = atan2d(fixedPosition(2, :), fixedPosition(1, :)).';
end

function [positionBound, velocityBound] = covarianceNormBounds(covariances)
% Compute conservative three-sigma bounds for Cartesian position and velocity norms.
count = size(covariances, 3);
positionBound = zeros(count, 1);
velocityBound = zeros(count, 1);
for index = 1:count
    positionBound(index) = 3 * sqrt(trace(covariances(1:3, 1:3, index)));
    velocityBound(index) = 3 * sqrt(trace(covariances(4:6, 4:6, index)));
end
end

function [ntcErrors, ntcSigmas] = transformErrorsToNtc(errors, covariances, truthStates)
% Rotate error and covariance histories into normal-tangential-crosstrack axes.
count = size(errors, 2);
ntcErrors = zeros(6, count);
ntcSigmas = zeros(6, count);
for index = 1:count
    radial = truthStates(1:3, index) / norm(truthStates(1:3, index));
    crossTrack = cross(truthStates(1:3, index), truthStates(4:6, index));
    crossTrack = crossTrack / norm(crossTrack);
    tangential = cross(crossTrack, radial);
    normal = radial;
    transform3 = [normal.'; tangential.'; crossTrack.'];
    transform6 = blkdiag(transform3, transform3);
    ntcErrors(:, index) = transform6 * errors(:, index);
    ntcCovariance = transform6 * covariances(:, :, index) * transform6.';
    ntcSigmas(:, index) = sqrt(max(diag(ntcCovariance), 0));
end
end

function measurements = readAiMeasurements(filePath, initialEpoch, finalEpoch)
% Parse the four AI measurement columns (epoch, radius, lon, lat).
raw = readtable(filePath, TextType="string", VariableNamingRule="preserve");
requiredNames = ["timetag", "range", "lon", "lat"];
names = lower(string(raw.Properties.VariableNames));
assert(all(ismember(requiredNames, names)), ...
    "AI CSV columns must be timetag, range, lon, and lat.");
measurementEpochs = datetime(raw{:, names == "timetag"}, "TimeZone", "UTC");
if isempty(measurementEpochs.TimeZone)
    measurementEpochs.TimeZone = "UTC";
end
measurements = table(measurementEpochs, double(raw{:, names == "range"}), ...
    double(raw{:, names == "lon"}), double(raw{:, names == "lat"}), ...
    'VariableNames', {'EpochUTC', 'RadiusKm', 'LongitudeDeg', 'LatitudeDeg'});
measurements = sortrows(measurements, "EpochUTC");
assert(all(measurements.EpochUTC >= initialEpoch & measurements.EpochUTC <= finalEpoch), ...
    "AI measurements fall outside the analysis interval.");
assert(all(isfinite(measurements{:, 2:4}), "all"), ...
    "AI measurements contain non-finite values.");
assert(all(abs(measurements.LongitudeDeg) <= 180) ...
    && all(abs(measurements.LatitudeDeg) <= 90), ...
    "AI longitude or latitude values are outside physical ranges.");
end

function assertSpkCoverage(kernelPath, targetId, startEt, endEt)
% Verify that the named truth object covers the complete analysis interval.
objectIds = cspice_spkobj(kernelPath, 1000);
assert(any(objectIds == targetId), "The truth SPK does not contain target %d.", targetId);
coverage = cspice_spkcov(kernelPath, targetId, 2000);
covered = false;
for intervalIndex = 1:cspice_wncard(coverage)
    [intervalStart, intervalEnd] = cspice_wnfetd(coverage, intervalIndex);
    covered = covered || (intervalStart <= startEt && intervalEnd >= endEt);
end
assert(covered, "The truth SPK does not cover the complete analysis interval.");
end

function nees = normalizedEstimationError(errors, covariances)
% Compute the state-space consistency statistic at every filter epoch.
nees = zeros(size(errors, 2), 1);
for index = 1:size(errors, 2)
    covariance = (covariances(:, :, index) + covariances(:, :, index).') / 2;
    [squareRoot, factorizationFailure] = chol(covariance, "lower");
    if factorizationFailure == 0
        whitenedError = squareRoot \ errors(:, index);
        nees(index) = dot(whitenedError, whitenedError);
    else
        nees(index) = errors(:, index).' * pinv(covariance) * errors(:, index);
    end
end
end

function printFilterConsistency(label, diagnostics, nees, componentErrors, componentSigmas)
% Report normalized innovation, state error, and componentwise coverage metrics.
updateNis = diagnostics.Nis(diagnostics.UpdateMask);
measurementDimension = diagnostics.MeasurementDimension(diagnostics.UpdateMask);
sigmaRatio = abs(componentErrors) ./ max(componentSigmas, eps);
meanNis = mean(updateNis);
expectedNis = mean(measurementDimension);
meanNees = mean(nees);
outsideFraction = mean(sigmaRatio > 3, "all");
fprintf("%s consistency: mean NIS %.3f (expected %.1f), mean NEES %.3f " + ...
    "(expected 6), %.3f%% outside componentwise 3-sigma, max ratio %.3f.\n", ...
    label, meanNis, expectedNis, meanNees, 100 * outsideFraction, ...
    max(sigmaRatio, [], "all"));
assert(meanNis > 0.5 * expectedNis && meanNis < 2 * expectedNis, ...
    "%s innovations are statistically inconsistent.", label);
assert(meanNees > 1.5 && meanNees < 24, ...
    "%s state covariance is statistically inconsistent.", label);
assert(outsideFraction < 0.01, ...
    "%s has excessive componentwise three-sigma violations.", label);
end

function wrapped = wrapTo180Local(angle)
% Map degree-valued innovations to the principal interval.
wrapped = mod(angle + 180, 360) - 180;
end

function assertCovarianceHistory(covariances, label)
% Verify symmetry and positive semidefiniteness over the complete filter history.
for index = 1:size(covariances, 3)
    covariance = covariances(:, :, index);
    scale = max(1, norm(covariance, "fro"));
    assert(norm(covariance - covariance.', "fro") < 1e-10 * scale, ...
        "%s covariance is not symmetric at sample %d.", label, index);
    assert(min(eig((covariance + covariance.') / 2)) > -1e-10 * scale, ...
        "%s covariance is not PSD at sample %d.", label, index);
end
end

function plotGroundTrack(longitude, latitude, acquisitionMask, figureName, fileName, saveFlag, folder)
% Plot the full ground track and emphasize every AI acquisition opportunity.
figure("Name", figureName, "Color", "w");
load coastlines coastlat coastlon;
plot(coastlon, coastlat, "Color", [0.55, 0.55, 0.55]);
hold on;
plotWrappedTrack(longitude, latitude, [0.95, 0.25, 0.60], 1.0);
acquisitionLongitude = longitude;
acquisitionLatitude = latitude;
acquisitionLongitude(~acquisitionMask) = NaN;
acquisitionLatitude(~acquisitionMask) = NaN;
plotWrappedTrack(acquisitionLongitude, acquisitionLatitude, [0.95, 0.25, 0.60], 4.0);
plot(longitude(1), latitude(1), "o", "Color", [0.95, 0.25, 0.60], ...
    "MarkerSize", 8, "LineWidth", 1.5);
plot(longitude(end), latitude(end), "x", "Color", [0.95, 0.25, 0.60], ...
    "MarkerSize", 8, "LineWidth", 1.5);
xlim([-180, 180]);
ylim([-90, 90]);
axis equal;
grid on;
xlabel("Longitude / deg");
ylabel("Latitude / deg");
legend("Coastline", "Ground track", "AI measurements", "Start", "End", ...
    "Location", "northoutside", "Orientation", "horizontal");
saveNamedFigure(gcf, fileName, saveFlag, folder);
end

function plotWrappedTrack(longitude, latitude, color, lineWidth)
% Break plotting at the longitude branch cut to avoid false lines across the map.
longitude = longitude(:);
latitude = latitude(:);
branchCrossings = [false; abs(diff(longitude)) > 180];
longitude(branchCrossings) = NaN;
latitude(branchCrossings) = NaN;
plot(longitude, latitude, "Color", color, "LineWidth", lineWidth);
end

function plotGnssResiduals(epochs, residualsMeters, threeSigmaMeters, figureName, fileName, saveFlag, folder)
% Plot all three GNSS residual components against their requested three-sigma band.
figure("Name", figureName, "Color", "w");
tiledlayout(3, 1, "TileSpacing", "compact");
for component = 1:3
    nexttile;
    plot(epochs, residualsMeters(component, :), ".", ...
        "Color", [0.95, 0.25, 0.60], "MarkerSize", 3);
    hold on;
    yline(threeSigmaMeters, "--k");
    yline(-threeSigmaMeters, "--k");
    grid on;
    ylabel(sprintf("\\Delta r_%d / m", component));
end
saveNamedFigure(gcf, fileName, saveFlag, folder);
end

function plotFilterNormErrors(epochs, gnssErrors, aiErrors, gnssPositionBound, ...
    gnssVelocityBound, aiPositionBound, aiVelocityBound, acquisitionMask, ...
    figureName, fileName, saveFlag, folder)
% Compare GNSS and AI norm errors with conservative three-sigma covariance bounds.
figure("Name", figureName, "Color", "w");
tiledlayout(2, 2, "TileSpacing", "compact");
errorSets = {gnssErrors, aiErrors};
positionBounds = {gnssPositionBound, aiPositionBound};
velocityBounds = {gnssVelocityBound, aiVelocityBound};
labels = ["GNSS", "AI"];
for filterIndex = 1:2
    nexttile(filterIndex);
    boundHandle = plotThreeSigmaArea(epochs, positionBounds{filterIndex});
    errorHandle = semilogy(epochs, ...
        max(vecnorm(errorSets{filterIndex}(1:3, :), 2, 1), eps), ...
        "k", "LineWidth", 1.0);
    if filterIndex == 2
        shadeAcquisitionWindows(epochs, acquisitionMask);
    end
    grid on;
    xlim([epochs(1), epochs(end)]);
    ylabel(sprintf("||\\Delta r_{%s}|| / km", labels(filterIndex)));
    legend([errorHandle, boundHandle], "Error", "3\sigma", "Location", "best");
    nexttile(filterIndex + 2);
    plotThreeSigmaArea(epochs, velocityBounds{filterIndex});
    semilogy(epochs, max(vecnorm(errorSets{filterIndex}(4:6, :), 2, 1), eps), ...
        "k", "LineWidth", 1.0);
    if filterIndex == 2
        shadeAcquisitionWindows(epochs, acquisitionMask);
    end
    grid on;
    xlim([epochs(1), epochs(end)]);
    ylabel(sprintf("||\\Delta v_{%s}|| / km/s", labels(filterIndex)));
end
saveNamedFigure(gcf, fileName, saveFlag, folder);
end

function plotNtcErrors(epochs, ntcErrors, ntcSigmas, acquisitionMask, ...
    figureName, fileName, saveFlag, folder)
% Plot absolute NTC component errors and their corresponding componentwise bounds.
figure("Name", figureName, "Color", "w");
tiledlayout(3, 2, "TileSpacing", "compact");
componentLabels = ["n", "t", "c"];
for component = 1:3
    nexttile;
    boundHandle = plotThreeSigmaArea(epochs, 3 * ntcSigmas(component, :));
    errorHandle = semilogy(epochs, max(abs(ntcErrors(component, :)), eps), ...
        "k", "LineWidth", 1.0);
    shadeAcquisitionWindows(epochs, acquisitionMask);
    grid on;
    xlim([epochs(1), epochs(end)]);
    ylabel(sprintf("|\\Delta r_%s| / km", componentLabels(component)));
    if component == 1
        legend([errorHandle, boundHandle], "Error", "3\sigma", "Location", "best");
    end
    nexttile;
    plotThreeSigmaArea(epochs, 3 * ntcSigmas(component + 3, :));
    semilogy(epochs, max(abs(ntcErrors(component + 3, :)), eps), ...
        "k", "LineWidth", 1.0);
    shadeAcquisitionWindows(epochs, acquisitionMask);
    grid on;
    xlim([epochs(1), epochs(end)]);
    ylabel(sprintf("|\\Delta v_%s| / km/s", componentLabels(component)));
end
saveNamedFigure(gcf, fileName, saveFlag, folder);
end

function areaHandle = plotThreeSigmaArea(epochs, bound)
% Fill a positive three-sigma region so it remains valid on logarithmic axes.
bound = max(bound(:), eps);
positiveFloor = max(min(bound) * 1e-3, eps);
areaHandle = fill([epochs; flipud(epochs)], ...
    [repmat(positiveFloor, numel(epochs), 1); flipud(bound)], ...
    [0.95, 0.25, 0.60], "FaceAlpha", 0.28, "EdgeColor", "none");
hold on;
set(gca, "YScale", "log");
end

function shadeAcquisitionWindows(epochs, mask)
% Add unobtrusive vertical patches for contiguous AI measurement windows.
if ~any(mask)
    return;
end
transitions = diff([false; mask(:); false]);
startIndices = find(transitions == 1);
endIndices = find(transitions == -1) - 1;
limits = ylim;
for windowIndex = 1:numel(startIndices)
    patch([epochs(startIndices(windowIndex)), epochs(endIndices(windowIndex)), ...
        epochs(endIndices(windowIndex)), epochs(startIndices(windowIndex))], ...
        [limits(1), limits(1), limits(2), limits(2)], [0.95, 0.25, 0.60], ...
        "FaceAlpha", 0.08, "EdgeColor", "none", "HandleVisibility", "off");
end
end

function saveNamedFigure(figureHandle, fileName, saveFlag, folder)
% Export only when requested while keeping descriptive names stable in the script.
if ~saveFlag
    return;
end
if ~isfolder(folder)
    mkdir(folder);
end
exportgraphics(figureHandle, fullfile(folder, string(fileName) + ".png"), ...
    "Resolution", 300);
end
