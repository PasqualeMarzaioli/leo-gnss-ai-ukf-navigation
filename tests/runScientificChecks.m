% runScientificChecks.m — Independent physical and mathematical regression checks.
% Exercises force-model identities, RK4 order, UKF algebra, covariance guards,
% frame handling, and bundled-data agreement without running the full filters.
% Author: Pasquale Marzaioli

clear;
clc;

%% Project paths and constants

projectDirectory = fileparts(fileparts(mfilename('fullpath')));
originalPath = path;
pathCleanup = onCleanup(@()path(originalPath));
addpath(fullfile(projectDirectory, "functions"));
addpath(fullfile(projectDirectory, "mice", "src", "mice"));
addpath(fullfile(projectDirectory, "mice", "lib"));

muEarth = 398600.4418; % km^3/s^2
earthJ2 = 1.08262668e-3;
earthEquatorialRadius = 6378.137; % km
referenceRadius = 7000; % km

%% Closed-form J2 identities

equatorialDerivative = j2Dynamics([referenceRadius; 0; 0; 0; 0; 0], ...
    muEarth, earthJ2, earthEquatorialRadius);
expectedEquatorialAcceleration = -muEarth / referenceRadius^2 ...
    - 1.5 * earthJ2 * muEarth * earthEquatorialRadius^2 / referenceRadius^4;
assert(abs(equatorialDerivative(4) - expectedEquatorialAcceleration) ...
    < 10 * eps(abs(expectedEquatorialAcceleration)), ...
    "The equatorial J2 acceleration does not match the closed form.");

polarDerivative = j2Dynamics([0; 0; referenceRadius; 0; 0; 0], ...
    muEarth, earthJ2, earthEquatorialRadius);
expectedPolarAcceleration = -muEarth / referenceRadius^2 ...
    + 3 * earthJ2 * muEarth * earthEquatorialRadius^2 / referenceRadius^4;
assert(abs(polarDerivative(6) - expectedPolarAcceleration) ...
    < 10 * eps(abs(expectedPolarAcceleration)), ...
    "The polar J2 acceleration does not match the closed form.");

%% RK4 convergence against an analytic circular two-body orbit

testDuration = 600; % s
circularSpeed = sqrt(muEarth / referenceRadius);
initialCircularState = [referenceRadius; 0; 0; 0; circularSpeed; 0];
angularRate = sqrt(muEarth / referenceRadius^3);
finalAngle = angularRate * testDuration;
exactFinalState = [referenceRadius * cos(finalAngle); ...
    referenceRadius * sin(finalAngle); 0; ...
    -circularSpeed * sin(finalAngle); circularSpeed * cos(finalAngle); 0];
steps = [20, 10, 5];
positionErrors = zeros(size(steps));
velocityErrors = zeros(size(steps));
for stepIndex = 1:numel(steps)
    step = steps(stepIndex);
    trajectory = propagateFixedStep(initialCircularState, step, ...
        testDuration / step + 1, muEarth, 0, earthEquatorialRadius);
    positionErrors(stepIndex) = norm(trajectory(1:3, end) - exactFinalState(1:3));
    velocityErrors(stepIndex) = norm(trajectory(4:6, end) - exactFinalState(4:6));
end
assert(all(positionErrors(1:2) ./ positionErrors(2:3) > 15) ...
    && all(velocityErrors(1:2) ./ velocityErrors(2:3) > 15), ...
    "RK4 does not show the expected fourth-order convergence.");

%% Unscented-transform and update algebra

referenceMean = [-437; 871; -6906; 7.08; 2.61; -0.13];
referenceCovariance = diag([25, 25, 25, 0.005, 0.005, 0.005]);
[sigmaPoints, meanWeights, covarianceWeights] = sigmaPointSet( ...
    referenceMean, referenceCovariance, 0.01, 2, 0);
[recoveredMean, recoveredCovariance] = sigmaStatistics( ...
    sigmaPoints, meanWeights, covarianceWeights);
assert(norm(recoveredMean - referenceMean) < 1e-8 ...
    && norm(recoveredCovariance - referenceCovariance, "fro") < 1e-9, ...
    "The sigma points do not reconstruct their input moments.");

measurementMatrix = [eye(3), zeros(3)];
measurementNoise = 0.020^2 * eye(3);
measurement = referenceMean(1:3) + [0.01; -0.02; 0.03];
[ukfMean, ukfCovariance] = unscentedUpdate( ...
    referenceMean, referenceCovariance, sigmaPoints, ...
    measurementMatrix * sigmaPoints, measurement, measurementNoise, ...
    meanWeights, covarianceWeights, 0);
innovationCovariance = measurementMatrix * referenceCovariance ...
    * measurementMatrix.' + measurementNoise;
kalmanGain = referenceCovariance * measurementMatrix.' / innovationCovariance;
kfMean = referenceMean + kalmanGain * (measurement - measurementMatrix * referenceMean);
kfCovariance = referenceCovariance ...
    - kalmanGain * innovationCovariance * kalmanGain.';
assert(norm(ukfMean - kfMean) < 1e-8 ...
    && norm(ukfCovariance - kfCovariance, "fro") < 1e-9, ...
    "The UKF does not reduce to the Kalman update for a linear measurement.");

% A measurement crossing +180 to -180 degrees must produce a short innovation.
[~, ~, wrappedInnovation] = unscentedUpdate(0, 1, [0, 1, -1], ...
    [179, -179, 177], -179, 0.1, [0; 0.5; 0.5], [2; 0.5; 0.5], 1);
assert(abs(wrappedInnovation - 2) < eps, ...
    "Longitude wrapping selected the long path across the branch cut.");
assert(isequal(wrapTo180Local([-180, 180]), [-180, -180]), ...
    "The documented angle interval does not match the implementation.");

%% Covariance scaling and NTC transformation

repairedRoot = covarianceSquareRoot(diag([1e-4, -1e-15]));
assert(min(eig(repairedRoot * repairedRoot.')) > 0, ...
    "Roundoff-level covariance repair did not return a positive matrix.");
rejectedMaterialIndefiniteness = false;
try
    covarianceSquareRoot(diag([1e-4, -1e-12]));
catch
    rejectedMaterialIndefiniteness = true;
end
assert(rejectedMaterialIndefiniteness, ...
    "A materially indefinite small covariance was accepted.");

cartesianError = (1:6).';
cartesianCovariance = reshape(diag(1:6), 6, 6, 1);
referenceState = [referenceRadius; 0; 0; 0; circularSpeed; 0];
[ntcError, ntcSigma] = transformErrorsToNtc( ...
    cartesianError, cartesianCovariance, referenceState);
assert(isequal(ntcError, cartesianError) ...
    && norm(ntcSigma - sqrt((1:6).')) < eps, ...
    "The NTC transform is inconsistent with an axis-aligned circular orbit.");

%% Bundled SPK, frame, and measurement checks

leapSecondsKernel = fullfile(projectDirectory, "kernels", "naif0012.tls");
planetaryConstantsKernel = fullfile(projectDirectory, "kernels", "pck00010.tpc");
earthOrientationKernel = fullfile( ...
    projectDirectory, "kernels", "earth_070425_370426_predict.bpc");
earthFrameKernel = fullfile(projectDirectory, "kernels", "earth_fixed.tf");
truthKernel = fullfile(projectDirectory, "kernels", "future_j2.bsp");
cspice_furnsh(char(leapSecondsKernel));
cspice_furnsh(char(planetaryConstantsKernel));
cspice_furnsh(char(earthOrientationKernel));
cspice_furnsh(char(earthFrameKernel));
cspice_furnsh(char(truthKernel));
spiceCleanup = onCleanup(@()cspice_kclear());

initialEpoch = datetime(2027, 5, 2, 1, 0, 0, "TimeZone", "UTC");
finalEpoch = datetime(2027, 5, 2, 12, 0, 0, "TimeZone", "UTC");
timeStep = 5; % s
epochs = (initialEpoch:seconds(timeStep):finalEpoch).';
initialEt = cspice_str2et(char(initialEpoch));
ephemerisTimes = initialEt + seconds(epochs - initialEpoch).';
truthStates = cspice_spkezr('-10003001', ephemerisTimes, ...
    'J2000', 'NONE', 'EARTH');
propagatedStates = propagateFixedStep(truthStates(:, 1), timeStep, ...
    numel(epochs), muEarth, earthJ2, earthEquatorialRadius);
modelPositionError = vecnorm(propagatedStates(1:3, :) - truthStates(1:3, :), 2, 1);
assert(modelPositionError(end) < 1, ...
    "The J2 propagator differs from the bundled SPK by more than one kilometre.");

% Axisymmetric J2 dynamics conserve specific energy and axial angular momentum.
radiusHistory = vecnorm(propagatedStates(1:3, :), 2, 1);
sinLatitude = propagatedStates(3, :) ./ radiusHistory;
legendreP2 = 0.5 * (3 * sinLatitude.^2 - 1);
potential = -muEarth ./ radiusHistory .* (1 ...
    - earthJ2 * (earthEquatorialRadius ./ radiusHistory).^2 .* legendreP2);
specificEnergy = 0.5 * sum(propagatedStates(4:6, :).^2, 1) + potential;
angularMomentum = cross(propagatedStates(1:3, :), propagatedStates(4:6, :), 1);
assert(max(abs((specificEnergy - specificEnergy(1)) / specificEnergy(1))) < 1e-9 ...
    && max(abs((angularMomentum(3, :) - angularMomentum(3, 1)) ...
    / angularMomentum(3, 1))) < 1e-9, ...
    "The J2 propagation violates its conserved quantities.");

aiMeasurements = readAiMeasurements(fullfile( ...
    projectDirectory, "ai_ip_measurements.csv"), initialEpoch, finalEpoch);
gridIndices = round(seconds(aiMeasurements.EpochUTC - initialEpoch) / timeStep) + 1;
measurementTimes = ephemerisTimes(gridIndices);
measurementTruth = truthStates(1:3, gridIndices);
frames = {'IAU_EARTH', 'ITRF93'};
longitudeRms = zeros(1, numel(frames));
for frameIndex = 1:numel(frames)
    rotations = cspice_pxform('J2000', frames{frameIndex}, measurementTimes);
    fixedPositions = reshape(pagemtimes(rotations, ...
        reshape(measurementTruth, 3, 1, [])), 3, []);
    radii = vecnorm(fixedPositions, 2, 1).';
    expectedMeasurements = [radii, ...
        atan2d(fixedPositions(2, :), fixedPositions(1, :)).', ...
        asind(fixedPositions(3, :).' ./ radii)];
    residuals = aiMeasurements{:, 2:4} - expectedMeasurements;
    residuals(:, 2) = wrapTo180Local(residuals(:, 2));
    longitudeRms(frameIndex) = sqrt(mean(residuals(:, 2).^2));
    if frameIndex == 1
        iauResidualRms = sqrt(mean(residuals.^2, 1));
    end
end
assert(abs(iauResidualRms(1) - 10.12) < 0.2 * 10.12 ...
    && all(abs(iauResidualRms(2:3) - 0.07) < 0.2 * 0.07), ...
    "IAU_EARTH no longer reproduces the supplied measurement dispersion.");
assert(longitudeRms(2) > longitudeRms(1) + 0.04, ...
    "The documented IAU_EARTH versus ITRF93 frame result changed.");

clear spiceCleanup;
clear pathCleanup;
fprintf("Scientific checks passed: J2 identities/invariants, RK4 order, " + ...
    "UKF algebra, covariance guards, NTC axes, SPK drift, and frame agreement.\n");
