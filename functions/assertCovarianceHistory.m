% assertCovarianceHistory.m — Assert symmetry and PSD of filter covariances.
% Checks every epoch of a 6x6xN covariance history for numerical symmetry
% and positive semidefiniteness (allowing tiny negative eigenvalues).
% Author: Pasquale Marzaioli

function assertCovarianceHistory(covariances, label)
% Verify symmetry and positive semidefiniteness over the complete filter history.
for index = 1:size(covariances, 3)
    covariance = covariances(:, :, index);
    scale = max(norm(covariance, "fro"), eps);
    assert(norm(covariance - covariance.', "fro") < 1e-10 * scale, ...
        "%s covariance is not symmetric at sample %d.", label, index);
    assert(min(eig((covariance + covariance.') / 2)) > -1e-10 * scale, ...
        "%s covariance is not PSD at sample %d.", label, index);
end
end
