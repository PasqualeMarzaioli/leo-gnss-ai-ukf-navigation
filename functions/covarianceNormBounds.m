% covarianceNormBounds.m — Conservative 3-sigma position/velocity norms.
% Uses 3 sqrt(trace(P_rr)) and 3 sqrt(trace(P_vv)) as upper bounds on the
% Euclidean norms of the position and velocity error. These are
% conservative (Frobenius / RMS) envelopes for semilog error plots.
% Author: Pasquale Marzaioli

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
