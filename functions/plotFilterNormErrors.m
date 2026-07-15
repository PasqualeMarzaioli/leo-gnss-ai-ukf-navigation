% plotFilterNormErrors.m — GNSS vs AI position/velocity norm errors.
% 2-by-2 semilog layout comparing error norms with trace-based 3x-RMS
% covariance bounds; shades AI acquisition windows on the AI panels.
% Author: Pasquale Marzaioli

function plotFilterNormErrors(epochs, gnssErrors, aiErrors, gnssPositionBound, ...
    gnssVelocityBound, aiPositionBound, aiVelocityBound, acquisitionMask, ...
    figureName, fileName, saveFlag, folder)
% Compare GNSS and AI norm errors with trace-based covariance envelopes.
figure("Name", figureName, "Color", "w");
tiledlayout(2, 2, "TileSpacing", "compact");
errorSets = {gnssErrors, aiErrors};
positionBounds = {gnssPositionBound, aiPositionBound};
velocityBounds = {gnssVelocityBound, aiVelocityBound};
labels = ["GNSS", "AI"];
for filterIndex = 1:2
    nexttile(filterIndex);
    boundHandle = plotThreeSigmaArea(epochs, positionBounds{filterIndex});
    errorHandle = semilogy(epochs, ...
        max(vecnorm(errorSets{filterIndex}(1:3, :), 2, 1), eps), ...
        "k", "LineWidth", 1.0);
    if filterIndex == 2
        shadeAcquisitionWindows(epochs, acquisitionMask);
    end
    grid on;
    xlim([epochs(1), epochs(end)]);
    ylabel(sprintf("||\\Delta r_{%s}|| / km", labels(filterIndex)));
    legend([errorHandle, boundHandle], "Error", "3\times RMS", "Location", "best");
    nexttile(filterIndex + 2);
    plotThreeSigmaArea(epochs, velocityBounds{filterIndex});
    semilogy(epochs, max(vecnorm(errorSets{filterIndex}(4:6, :), 2, 1), eps), ...
        "k", "LineWidth", 1.0);
    if filterIndex == 2
        shadeAcquisitionWindows(epochs, acquisitionMask);
    end
    grid on;
    xlim([epochs(1), epochs(end)]);
    ylabel(sprintf("||\\Delta v_{%s}|| / km/s", labels(filterIndex)));
end
sgtitle(figureName);
saveNamedFigure(gcf, fileName, saveFlag, folder);
end
