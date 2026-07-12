% readAiMeasurements.m — Parse and validate the AI measurement CSV.
% Expects columns timetag, range, lon, lat; returns a sorted table of
% EpochUTC, RadiusKm, LongitudeDeg, LatitudeDeg. Asserts coverage of the
% analysis interval, finite values, and physical lon/lat ranges.
% Author: Pasquale Marzaioli

function measurements = readAiMeasurements(filePath, initialEpoch, finalEpoch)
% Parse the four AI measurement columns (epoch, radius, lon, lat).
raw = readtable(filePath, TextType="string", VariableNamingRule="preserve");
requiredNames = ["timetag", "range", "lon", "lat"];
names = lower(string(raw.Properties.VariableNames));
assert(all(ismember(requiredNames, names)), ...
    "AI CSV columns must be timetag, range, lon, and lat.");
measurementEpochs = datetime(raw{:, names == "timetag"}, "TimeZone", "UTC");
if isempty(measurementEpochs.TimeZone)
    measurementEpochs.TimeZone = "UTC";
end
measurements = table(measurementEpochs, double(raw{:, names == "range"}), ...
    double(raw{:, names == "lon"}), double(raw{:, names == "lat"}), ...
    'VariableNames', {'EpochUTC', 'RadiusKm', 'LongitudeDeg', 'LatitudeDeg'});
measurements = sortrows(measurements, "EpochUTC");
assert(all(measurements.EpochUTC >= initialEpoch & measurements.EpochUTC <= finalEpoch), ...
    "AI measurements fall outside the analysis interval.");
assert(all(isfinite(measurements{:, 2:4}), "all"), ...
    "AI measurements contain non-finite values.");
assert(all(abs(measurements.LongitudeDeg) <= 180) ...
    && all(abs(measurements.LatitudeDeg) <= 90), ...
    "AI longitude or latitude values are outside physical ranges.");
end
