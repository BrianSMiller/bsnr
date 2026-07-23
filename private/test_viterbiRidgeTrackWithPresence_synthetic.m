%% Synthetic validation of viterbiRidgeTrackWithPresence
% Now a thin wrapper around runSyntheticRidgeTest.m -- fixture-building
% logic lives there (shared with sweep_accelPenalty.m), this script just
% loops over the 4 SNR conditions, prints results, and plots the EMISSION
% MATRIX (what the algorithm actually looks at) rather than raw spectrogram.

CONDITIONS = {
    'Noise only',    0.0;
    'Low SNR',       0.3;
    'Moderate SNR',  1.0;
    'High SNR',      3.0;
};

ACCEL_PENALTY = 10;  % adjust here, or use sweep_accelPenalty.m for a systematic search

results = table();
figure;
tl = tiledlayout('flow');
for c = 1:size(CONDITIONS, 1)
    label = CONDITIONS{c, 1};
    sweepAmplitude = CONDITIONS{c, 2};

    r = runSyntheticRidgeTest(sweepAmplitude, 'accelPenalty', ACCEL_PENALTY);

    results = [results; table({label}, sweepAmplitude, r.fracFramesPresent, ...
        r.bounds.t0, r.bounds.tEnd, r.bounds.fLow, r.bounds.fHigh, ...
        'VariableNames', {'condition', 'sweepAmplitude', 'fracFramesPresent', ...
        'recovered_t0', 'recovered_tEnd', 'recovered_fLow', 'recovered_fHigh'})]; %#ok<AGROW>
    nexttile;
    plotRidgeTrack(r.T, r.freqTrack, r.presentMask, r.bounds, ...
        'emissionMatrix', r.emissionPresent_dB, 'Fband', r.Fband, ...
        'title', sprintf('SYNTHETIC: %s (true t0=%.1f tEnd=%.1f, freq=[%d %d]Hz)', ...
        label, r.trueT0, r.trueTEnd, r.trueFLow, r.trueFHigh));
end

fprintf('\n=== Ground truth (all conditions share the same true bounds) ===\n');
fprintf('true t0=%.1f, tEnd=%.1f, fLow=%.1f, fHigh=%.1f\n', r.trueT0, r.trueTEnd, r.trueFLow, r.trueFHigh);
fprintf('\n=== Results (accelPenalty = %g) ===\n', ACCEL_PENALTY);
disp(results);
