% plotNtcErrors.m — NTC component errors and componentwise 3-sigma.
% 3-by-2 semilog layout for normal, tangential, and crosstrack position
% and velocity absolute errors with shaded AI acquisition windows.
% Author: Pasquale Marzaioli

function plotNtcErrors(epochs, ntcErrors, ntcSigmas, acquisitionMask, ...
    figureName, fileName, saveFlag, folder)
% Plot absolute NTC component errors and their corresponding componentwise bounds.
figure("Name", figureName, "Color", "w");
tiledlayout(3, 2, "TileSpacing", "compact");
componentLabels = ["n", "t", "c"];
for component = 1:3
    nexttile;
    boundHandle = plotThreeSigmaArea(epochs, 3 * ntcSigmas(component, :));
    errorHandle = semilogy(epochs, max(abs(ntcErrors(component, :)), eps), ...
        "k", "LineWidth", 1.0);
    shadeAcquisitionWindows(epochs, acquisitionMask);
    grid on;
    xlim([epochs(1), epochs(end)]);
    ylabel(sprintf("|\\Delta r_%s| / km", componentLabels(component)));
    if component == 1
        legend([errorHandle, boundHandle], "Error", "3\sigma", "Location", "best");
    end
    nexttile;
    plotThreeSigmaArea(epochs, 3 * ntcSigmas(component + 3, :));
    semilogy(epochs, max(abs(ntcErrors(component + 3, :)), eps), ...
        "k", "LineWidth", 1.0);
    shadeAcquisitionWindows(epochs, acquisitionMask);
    grid on;
    xlim([epochs(1), epochs(end)]);
    ylabel(sprintf("|\\Delta v_%s| / km/s", componentLabels(component)));
end
sgtitle(figureName);
saveNamedFigure(gcf, fileName, saveFlag, folder);
end
