% plotGroundTrack.m — Plot ground track with coastlines and AI highlights.
% Draws the full lon/lat track, overlays AI acquisition samples, and marks
% start/end. Uses plotWrappedTrack to avoid false lines at +/-180 deg.
% Author: Pasquale Marzaioli

function plotGroundTrack(longitude, latitude, acquisitionMask, figureName, fileName, saveFlag, folder)
% Plot the full ground track and emphasize every AI acquisition opportunity.
figure("Name", figureName, "Color", "w");
load coastlines coastlat coastlon;
plot(coastlon, coastlat, "Color", [0.55, 0.55, 0.55]);
hold on;
plotWrappedTrack(longitude, latitude, [0.95, 0.25, 0.60], 1.0);
acquisitionLongitude = longitude;
acquisitionLatitude = latitude;
acquisitionLongitude(~acquisitionMask) = NaN;
acquisitionLatitude(~acquisitionMask) = NaN;
plotWrappedTrack(acquisitionLongitude, acquisitionLatitude, [0.95, 0.25, 0.60], 4.0);
plot(longitude(1), latitude(1), "o", "Color", [0.95, 0.25, 0.60], ...
    "MarkerSize", 8, "LineWidth", 1.5);
plot(longitude(end), latitude(end), "x", "Color", [0.95, 0.25, 0.60], ...
    "MarkerSize", 8, "LineWidth", 1.5);
xlim([-180, 180]);
ylim([-90, 90]);
pbaspect([2, 1, 1]);
grid on;
xlabel("Longitude / deg");
ylabel("Latitude / deg");
title(figureName);
legend("Coastline", "Ground track", "AI measurements", "Start", "End", ...
    "Location", "northoutside", "Orientation", "horizontal");
saveNamedFigure(gcf, fileName, saveFlag, folder);
end
