% covarianceSquareRoot.m — PSD-safe symmetric matrix square root.
% Prefers lower Cholesky; if roundoff makes P slightly indefinite,
% repairs tiny negative eigenvalues and returns V diag(sqrt(max(eig,0))).
% Asserts that any negative eigenvalue is only at roundoff scale.
% Author: Pasquale Marzaioli

function squareRoot = covarianceSquareRoot(covariance)
% Factor a symmetric PSD covariance while repairing only roundoff-level negatives.
covariance = (covariance + covariance.') / 2;
[squareRoot, factorizationFailure] = chol(covariance, "lower");
if factorizationFailure == 0
    return;
end
[eigenvectors, eigenvalues] = eig(covariance, "vector");
scale = max(max(abs(eigenvalues)), eps);
assert(min(eigenvalues) > -1e-10 * scale, ...
    "A covariance became materially indefinite.");
eigenvalues = max(eigenvalues, 1e-15 * scale);
squareRoot = eigenvectors * diag(sqrt(eigenvalues));
end
