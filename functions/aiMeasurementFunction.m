% aiMeasurementFunction.m — Inertial sigma points to ECEF radius/lon/lat.
% Applies the Earth-fixed rotation to inertial position, then maps to
% geocentric spherical observables used by the AI-feature UKF:
%   rho = ||R r||,  lon = atan2(y,x),  lat = asin(z/rho).
% Author: Pasquale Marzaioli

function measurementPoints = aiMeasurementFunction(statePoints, rotation)
% Map inertial sigma points to ECEF radius, longitude, and geocentric latitude.
fixedPosition = rotation * statePoints(1:3, :);
radialDistance = vecnorm(fixedPosition, 2, 1);
longitude = atan2d(fixedPosition(2, :), fixedPosition(1, :));
latitudeArgument = max(-1, min(1, fixedPosition(3, :) ./ radialDistance));
latitude = asind(latitudeArgument);
measurementPoints = [radialDistance; longitude; latitude];
end
