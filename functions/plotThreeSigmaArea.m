% plotThreeSigmaArea.m — Fill a positive 3-sigma band on log axes.
% Uses a small positive floor so fill remains valid when the axes are
% logarithmic (MATLAB cannot fill through zero on a log scale).
% Author: Pasquale Marzaioli

function areaHandle = plotThreeSigmaArea(epochs, bound)
% Fill a positive three-sigma region so it remains valid on logarithmic axes.
bound = max(bound(:), eps);
positiveFloor = max(min(bound) * 1e-3, eps);
areaHandle = fill([epochs; flipud(epochs)], ...
    [repmat(positiveFloor, numel(epochs), 1); flipud(bound)], ...
    [0.95, 0.25, 0.60], "FaceAlpha", 0.28, "EdgeColor", "none");
hold on;
set(gca, "YScale", "log");
end
