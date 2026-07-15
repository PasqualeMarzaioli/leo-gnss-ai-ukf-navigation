% normalizedEstimationError.m — Per-epoch NEES consistency statistic.
% Computes NEES_k = e_k^T P_k^{-1} e_k using the same validated covariance
% square-root policy as the UKF sigma-point generator.
% For a consistent filter, mean NEES over time should be near the state
% dimension (here 6) under Gaussian assumptions.
% Author: Pasquale Marzaioli

function nees = normalizedEstimationError(errors, covariances)
% Compute the state-space consistency statistic at every filter epoch.
nees = zeros(size(errors, 2), 1);
for index = 1:size(errors, 2)
    covariance = (covariances(:, :, index) + covariances(:, :, index).') / 2;
    squareRoot = covarianceSquareRoot(covariance);
    whitenedError = squareRoot \ errors(:, index);
    nees(index) = dot(whitenedError, whitenedError);
end
end
