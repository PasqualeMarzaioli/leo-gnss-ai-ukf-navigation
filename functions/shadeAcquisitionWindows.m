% shadeAcquisitionWindows.m — Vertical patches for AI acquisition intervals.
% Finds contiguous true-runs in the acquisition mask and shades those
% epoch ranges as translucent patches behind the current axes.
% Author: Pasquale Marzaioli

function shadeAcquisitionWindows(epochs, mask)
% Add unobtrusive vertical patches for contiguous AI measurement windows.
if ~any(mask)
    return;
end
transitions = diff([false; mask(:); false]);
startIndices = find(transitions == 1);
endIndices = find(transitions == -1) - 1;
limits = ylim;
for windowIndex = 1:numel(startIndices)
    patch([epochs(startIndices(windowIndex)), epochs(endIndices(windowIndex)), ...
        epochs(endIndices(windowIndex)), epochs(startIndices(windowIndex))], ...
        [limits(1), limits(1), limits(2), limits(2)], [0.95, 0.25, 0.60], ...
        "FaceAlpha", 0.08, "EdgeColor", "none", "HandleVisibility", "off");
end
end
