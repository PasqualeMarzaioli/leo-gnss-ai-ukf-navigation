% unscentedUpdate.m — Nonlinear UKF measurement update with angle wrap.
% Predicts the measurement mean from sigma points, forms the innovation
% and cross-covariance, then applies the Kalman gain update
%   K = P_xz P_zz^{-1},  x^+ = x^- + K nu,  P^+ = P^- - K P_zz K^T.
% When periodicComponent > 0 (longitude), angle deviations and innovations
% are wrapped with wrapTo180Local so the update stays continuous across
% the +/-180 deg branch cut.
% Author: Pasquale Marzaioli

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
