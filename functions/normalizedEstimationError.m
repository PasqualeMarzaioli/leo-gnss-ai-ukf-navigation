% normalizedEstimationError.m — Per-epoch NEES consistency statistic.
% Computes NEES_k = e_k^T P_k^{-1} e_k (via Cholesky when possible).
% For a consistent filter, mean NEES over time should be near the state
% dimension (here 6) under Gaussian assumptions.
% Author: Pasquale Marzaioli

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
