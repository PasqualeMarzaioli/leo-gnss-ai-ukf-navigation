% transformErrorsToNtc.m — Rotate errors/covariances into NTC axes.
% Builds the local normal-tangential-crosstrack (NTC) frame from truth
% position and velocity at each epoch:
%   n = r/|r| (radial / local vertical),
%   c = (r x v) / |r x v| (orbit normal / crosstrack),
%   t = c x n (along-track / tangential).
% Applies the 6x6 block-diagonal transform to errors and covariances,
% returning componentwise NTC errors and one-sigma diagonals.
% Author: Pasquale Marzaioli

function [ntcErrors, ntcSigmas] = transformErrorsToNtc(errors, covariances, truthStates)
% Rotate error and covariance histories into normal-tangential-crosstrack axes.
count = size(errors, 2);
ntcErrors = zeros(6, count);
ntcSigmas = zeros(6, count);
for index = 1:count
    radial = truthStates(1:3, index) / norm(truthStates(1:3, index));
    crossTrack = cross(truthStates(1:3, index), truthStates(4:6, index));
    crossTrack = crossTrack / norm(crossTrack);
    tangential = cross(crossTrack, radial);
    normal = radial;
    transform3 = [normal.'; tangential.'; crossTrack.'];
    transform6 = blkdiag(transform3, transform3);
    ntcErrors(:, index) = transform6 * errors(:, index);
    ntcCovariance = transform6 * covariances(:, :, index) * transform6.';
    ntcSigmas(:, index) = sqrt(max(diag(ntcCovariance), 0));
end
end
