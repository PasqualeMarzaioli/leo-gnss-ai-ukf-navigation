% printFilterConsistency.m — Print and assert NIS/NEES consistency.
% Reports mean NIS (vs measurement dimension), mean NEES (vs state dim 6),
% and the fraction of componentwise 3-sigma violations. Asserts that the
% filter is statistically consistent within wide but useful bounds.
% Author: Pasquale Marzaioli

function printFilterConsistency(label, diagnostics, nees, componentErrors, componentSigmas)
% Report normalized innovation, state error, and componentwise coverage metrics.
updateNis = diagnostics.Nis(diagnostics.UpdateMask);
measurementDimension = diagnostics.MeasurementDimension(diagnostics.UpdateMask);
sigmaRatio = abs(componentErrors) ./ max(componentSigmas, eps);
meanNis = mean(updateNis);
expectedNis = mean(measurementDimension);
meanNees = mean(nees);
outsideFraction = mean(sigmaRatio > 3, "all");
fprintf("%s consistency: mean NIS %.3f (expected %.1f), mean NEES %.3f " + ...
    "(expected 6), %.3f%% outside componentwise 3-sigma, max ratio %.3f.\n", ...
    label, meanNis, expectedNis, meanNees, 100 * outsideFraction, ...
    max(sigmaRatio, [], "all"));
assert(meanNis > 0.5 * expectedNis && meanNis < 2 * expectedNis, ...
    "%s innovations are statistically inconsistent.", label);
assert(meanNees > 1.5 && meanNees < 24, ...
    "%s state covariance is statistically inconsistent.", label);
assert(outsideFraction < 0.01, ...
    "%s has excessive componentwise three-sigma violations.", label);
end
