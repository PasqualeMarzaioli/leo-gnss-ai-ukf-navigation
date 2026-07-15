% saveNamedFigure.m — Conditionally export a figure to PNG.
% When saveFlag is true, writes figureHandle into folder as fileName.png
% at 300 dpi. Centralises export settings so every archived plot is
% reproduced consistently.
% Author: Pasquale Marzaioli

function saveNamedFigure(figureHandle, fileName, saveFlag, folder)
% Export only when requested while keeping descriptive names stable.
if ~saveFlag
    return;
end
if ~isfolder(folder)
    mkdir(folder);
end
% Interactive axes controls are useful on screen but must not enter archives.
axesHandles = findall(figureHandle, "Type", "axes");
for axesIndex = 1:numel(axesHandles)
    axesHandles(axesIndex).Toolbar.Visible = "off";
end
exportgraphics(figureHandle, fullfile(folder, string(fileName) + ".png"), ...
    "Resolution", 300, "BackgroundColor", "white");
end
