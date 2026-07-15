% covarianceNormBounds.m — Trace-based 3x-RMS position/velocity envelopes.
% Uses 3 sqrt(trace(P_rr)) and 3 sqrt(trace(P_vv)) as trace-based plotting
% envelopes. They equal three times the predicted RMS error magnitude, not
% a 99.73% confidence interval for a three-dimensional Gaussian norm.
% Author: Pasquale Marzaioli

function [positionBound, velocityBound] = covarianceNormBounds(covariances)
% Compute trace-based 3x-RMS envelopes for position and velocity norms.
count = size(covariances, 3);
positionBound = zeros(count, 1);
velocityBound = zeros(count, 1);
for index = 1:count
    positionBound(index) = 3 * sqrt(trace(covariances(1:3, 1:3, index)));
    velocityBound(index) = 3 * sqrt(trace(covariances(4:6, 4:6, index)));
end
end
