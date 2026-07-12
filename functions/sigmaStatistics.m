% sigmaStatistics.m — Weighted mean and covariance from sigma points.
% Recovers the UT moment estimates
%   mu = sum_i W_m^{(i)} chi_i,
%   P  = sum_i W_c^{(i)} (chi_i - mu)(chi_i - mu)^T,
% then symmetrizes P to remove roundoff antisymmetry.
% Author: Pasquale Marzaioli

function [meanState, covariance] = sigmaStatistics(points, meanWeights, covarianceWeights)
% Recover weighted mean and covariance from propagated state sigma points.
meanState = points * meanWeights;
centered = points - meanState;
covariance = (centered .* covarianceWeights.') * centered.';
covariance = (covariance + covariance.') / 2;
end
