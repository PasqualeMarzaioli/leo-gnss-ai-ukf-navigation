% groundTrack.m — Inertial states to geocentric latitude and longitude.
% Rotates each ECI position into ECEF with the matching Earth-rotation
% matrix, then converts to geocentric lat/lon for ground-track plots.
% Author: Pasquale Marzaioli

function [latitude, longitude] = groundTrack(states, rotations)
% Convert inertial position histories to geocentric latitude and wrapped longitude.
count = size(states, 2);
fixedPosition = reshape(pagemtimes(rotations, reshape(states(1:3, :), 3, 1, count)), ...
    3, count);
radius = vecnorm(fixedPosition, 2, 1);
latitudeArgument = max(-1, min(1, fixedPosition(3, :) ./ radius));
latitude = asind(latitudeArgument).';
longitude = atan2d(fixedPosition(2, :), fixedPosition(1, :)).';
end
