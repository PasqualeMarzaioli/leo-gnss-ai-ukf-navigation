% plotWrappedTrack.m — Plot lon/lat with NaN breaks at the date line.
% Inserts NaNs wherever consecutive longitudes jump by more than 180 deg
% so MATLAB does not draw a horizontal line across the map.
% Author: Pasquale Marzaioli

function plotWrappedTrack(longitude, latitude, color, lineWidth)
% Break plotting at the longitude branch cut to avoid false lines across the map.
longitude = longitude(:);
latitude = latitude(:);
branchCrossings = [false; abs(diff(longitude)) > 180];
longitude(branchCrossings) = NaN;
latitude(branchCrossings) = NaN;
plot(longitude, latitude, "Color", color, "LineWidth", lineWidth);
end
