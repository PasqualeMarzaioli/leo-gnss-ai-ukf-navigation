% runUnscentedFilter.m — Scaled UKF loop for GNSS or AI measurements.
% Predicts the 6-D Cartesian state at every grid epoch with RK4 on sigma
% points, then applies an unscented measurement update when data exist.
% Mode "gnss" updates with direct inertial position; mode "ai" updates with
% geocentric radius, longitude, and latitude via aiMeasurementFunction.
% Process noise maps a piecewise-constant random acceleration over each
% step through the discrete double-integrator mapping [0.5 h^2 I; h I].
% Outputs means, covariances, and NIS diagnostics for consistency checks.
% Author: Pasquale Marzaioli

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
% Discrete mapping from one constant acceleration draw to [r; v].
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
            % Longitude is periodic; wrap innovations around +/-180 deg.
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
