% assertSpkCoverage.m — Verify SPK kernel covers the analysis interval.
% Uses CSPICE to confirm the truth target ID exists in the kernel and that
% at least one coverage window fully contains [startEt, endEt].
% Author: Pasquale Marzaioli

function assertSpkCoverage(kernelPath, targetId, startEt, endEt)
% Verify that the named truth object covers the complete analysis interval.
objectIds = cspice_spkobj(kernelPath, 1000);
assert(any(objectIds == targetId), "The truth SPK does not contain target %d.", targetId);
coverage = cspice_spkcov(kernelPath, targetId, 2000);
covered = false;
for intervalIndex = 1:cspice_wncard(coverage)
    [intervalStart, intervalEnd] = cspice_wnfetd(coverage, intervalIndex);
    covered = covered || (intervalStart <= startEt && intervalEnd >= endEt);
end
assert(covered, "The truth SPK does not cover the complete analysis interval.");
end
