% plotGnssResiduals.m — GNSS residual components vs 3-sigma bands.
% Three stacked panels for the Cartesian residual components with
% horizontal +/- threeSigmaMeters reference lines.
% Author: Pasquale Marzaioli

function plotGnssResiduals(epochs, residualsMeters, threeSigmaMeters, figureName, fileName, saveFlag, folder)
% Plot all three GNSS residual components against their requested three-sigma band.
figure("Name", figureName, "Color", "w");
tiledlayout(3, 1, "TileSpacing", "compact");
for component = 1:3
    nexttile;
    plot(epochs, residualsMeters(component, :), ".", ...
        "Color", [0.95, 0.25, 0.60], "MarkerSize", 3);
    hold on;
    yline(threeSigmaMeters, "--k");
    yline(-threeSigmaMeters, "--k");
    grid on;
    ylabel(sprintf("\\Delta r_%d / m", component));
end
sgtitle(figureName);
saveNamedFigure(gcf, fileName, saveFlag, folder);
end
