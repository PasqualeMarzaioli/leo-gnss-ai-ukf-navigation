% sigmaPointSet.m — Scaled Julier-Uhlmann sigma points and weights.
% Builds the 2n+1 sigma set for an n-dimensional Gaussian with scaling
% parameters alpha, beta, kappa (van der Merwe / Julier form):
%   lambda = alpha^2 (n + kappa) - n,
%   chi_0 = mu,  chi_{+/-i} = mu +/- sqrt((n+lambda) P) e_i,
%   W_m^{(0)} = lambda/(n+lambda),  W_c^{(0)} = W_m^{(0)} + 1 - alpha^2 + beta,
%   W_m^{(i)} = W_c^{(i)} = 1 / (2 (n+lambda)).
% Uses covarianceSquareRoot for a PSD-safe matrix square root.
% Author: Pasquale Marzaioli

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
