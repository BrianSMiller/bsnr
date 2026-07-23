%% Systematic accelPenalty sweep, scored against known synthetic ground truth
% Since ground truth is exactly known here, this can be tuned by actually
% scoring each candidate value, not just guessing and eyeballing plots.
%
% Two things matter, and they trade off against each other:
%   1. Real-signal bound error (Low/Moderate/High SNR conditions) -- how
%      close recovered t0/tEnd/fLow/fHigh land to the true values. Lower
%      accelPenalty gives the tracker more freedom to follow a real sweep
%      precisely, so this generally IMPROVES as accelPenalty decreases.
%   2. Noise-only leakage (fracFramesPresent in the Noise-only condition)
%      -- how much the tracker falsely commits to PRESENT with no real
%      signal. This generally IMPROVES (decreases) as accelPenalty
%      INCREASES, since noise can't sustain a consistent acceleration.
%
% The right value balances these -- there is no single "correct" answer
% independent of how much false-positive risk you're willing to accept
% against how tightly you need real bounds. This script reports both
% explicitly so that tradeoff is visible, not hidden in a single score.

ACCEL_PENALTY_VALUES = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0];

CONDITIONS = {
    'Noise only',    0.0;
    'Low SNR',       0.3;
    'Moderate SNR',  1.0;
    'High SNR',      3.0;
};

sweepResults = table();

for a = 1:numel(ACCEL_PENALTY_VALUES)
    accelPenalty = ACCEL_PENALTY_VALUES(a);

    for c = 1:size(CONDITIONS, 1)
        label = CONDITIONS{c, 1};
        sweepAmplitude = CONDITIONS{c, 2};

        r = runSyntheticRidgeTest(sweepAmplitude, 'accelPenalty', accelPenalty);

        if isnan(r.bounds.t0)
            % Model inferred ABSENT throughout -- treat bound errors as
            % undefined (NaN) rather than a misleading zero or huge number.
            t0Err = NaN; tEndErr = NaN; fLowErr = NaN; fHighErr = NaN;
        else
            t0Err = abs(r.bounds.t0 - r.trueT0);
            tEndErr = abs(r.bounds.tEnd - r.trueTEnd);
            fLowErr = abs(r.bounds.fLow - r.trueFLow);
            fHighErr = abs(r.bounds.fHigh - r.trueFHigh);
        end

        sweepResults = [sweepResults; table(accelPenalty, {label}, sweepAmplitude, ...
            r.fracFramesPresent, t0Err, tEndErr, fLowErr, fHighErr, ...
            'VariableNames', {'accelPenalty', 'condition', 'sweepAmplitude', ...
            'fracFramesPresent', 't0Err', 'tEndErr', 'fLowErr', 'fHighErr'})]; %#ok<AGROW>
    end
end

fprintf('\n=== Full sweep results ===\n');
disp(sweepResults);

%% Summary view: pivot to see the two competing objectives side by side
fprintf('\n=== Summary: noise-only leakage vs real-signal bound error, by accelPenalty ===\n');
noiseOnlyRows = sweepResults(strcmp(sweepResults.condition, 'Noise only'), :);
realSignalRows = sweepResults(~strcmp(sweepResults.condition, 'Noise only'), :);

summary = table();
for a = 1:numel(ACCEL_PENALTY_VALUES)
    accelPenalty = ACCEL_PENALTY_VALUES(a);
    noiseLeakage = noiseOnlyRows.fracFramesPresent(noiseOnlyRows.accelPenalty == accelPenalty);
    theseReal = realSignalRows(realSignalRows.accelPenalty == accelPenalty, :);
    meanTimeErr = mean([theseReal.t0Err; theseReal.tEndErr], 'omitnan');
    meanFreqErr = mean([theseReal.fLowErr; theseReal.fHighErr], 'omitnan');

    summary = [summary; table(accelPenalty, noiseLeakage, meanTimeErr, meanFreqErr, ...
        'VariableNames', {'accelPenalty', 'noiseOnly_fracPresent', ...
        'meanTimeErr_s', 'meanFreqErr_Hz'})]; %#ok<AGROW>
end
disp(summary);

fprintf(['\nLook for the accelPenalty value where noiseOnly_fracPresent drops to an\n' ...
    'acceptable level WITHOUT meanTimeErr_s/meanFreqErr_Hz degrading much on the\n' ...
    'real-signal conditions -- likely somewhere in the middle of the swept range,\n' ...
    'not at either extreme. If no value achieves both simultaneously, that is a\n' ...
    'real, informative result -- not every problem has a clean single-parameter\n' ...
    'solution, and it may point back to needing a better emission measure or a\n' ...
    'different jump/acceleration cost shape (e.g. quadratic near zero, flatter\n' ...
    'for larger deviations) rather than endlessly retuning this one number.\n']);
