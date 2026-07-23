%% Side-by-side: grid-Viterbi momentum tracker vs switching-Kalman prototype
% Same 4 synthetic conditions as test_viterbiRidgeTrackWithPresence_synthetic.m
% and sweep_leakageParams.m, run through BOTH tracker architectures on the
% SAME fixture (via buildSyntheticSweepFixture.m, so any difference is
% genuinely about the tracker, not about a different noise draw).
%
% What to look for: the grid-Viterbi tracker (sweep_leakageParams.m)
% could not get noiseOnly_fracPresent much below ~0.7-0.8 without also
% suppressing highSNR_fracPresent by a similar amount -- no real
% separation, regardless of which of 3 parameters was swept. If
% viterbiKalmanPresenceTrack's likelihood-ratio-based emission is doing
% its job, noiseOnly should drop towards 0 while highSNR stays high,
% i.e. actual separation, not just a shared bar moving.
%
% This is a genuine architecture comparison, not a tuning sweep -- both
% trackers are run here with defaults, not hand-picked best-case
% parameters for either.

CONDITIONS = {
    'Noise only',    0.0;
    'Low SNR',       0.3;
    'Moderate SNR',  1.0;
    'High SNR',      3.0;
};

results = table();

figure;
tl = tiledlayout('flow');
title(tl, 'Grid-Viterbi (momentum) vs Switching-Kalman -- same fixture per row');

for c = 1:size(CONDITIONS, 1)
    label = CONDITIONS{c, 1};
    sweepAmplitude = CONDITIONS{c, 2};

    fixture = buildSyntheticSweepFixture(sweepAmplitude);

    % --- Grid-Viterbi momentum tracker (existing, accelPenalty=10 per
    % test_viterbiRidgeTrackWithPresence_synthetic.m's own default) ---
    [freqTrack_grid, presentMask_grid, ~, emissionPresent_dB, Fband] = ...
        viterbiRidgeTrackWithPresence(fixture.S, fixture.F, fixture.searchBand, 'accelPenalty', 10);
    bounds_grid = deriveBoundsFromPresenceTrack(fixture.T, freqTrack_grid, presentMask_grid);
    fracPresent_grid = mean(presentMask_grid);

    % --- Switching-Kalman prototype (defaults) ---
    [freqTrack_kf, presentMask_kf, logLik_kf, diagInfo_kf] = ...
        viterbiKalmanPresenceTrack(fixture.S, fixture.F, fixture.searchBand);
    bounds_kf = deriveBoundsFromPresenceTrack(fixture.T, freqTrack_kf, presentMask_kf);
    fracPresent_kf = mean(presentMask_kf);

    results = [results; table({label}, sweepAmplitude, ...
        fracPresent_grid, fracPresent_kf, ...
        'VariableNames', {'condition', 'sweepAmplitude', ...
        'fracPresent_gridViterbi', 'fracPresent_switchingKalman'})]; %#ok<AGROW>

    % Plot: grid tracker's own emission-matrix view (left column logic
    % unavailable here since tiledlayout('flow') just fills in order --
    % put both trackers' tracks on the SAME raw-spectrogram panel per
    % condition, colour-coded, since the Kalman tracker has no emission
    % MATRIX of its own (see viterbiKalmanPresenceTrack's docstring) --
    % 'raw' displayMode is the fair common ground for both.
    nexttile;
    plotRidgeTrack(fixture.T, freqTrack_grid, presentMask_grid, bounds_grid, ...
        'displayMode', 'raw', 'S', fixture.S, 'F', fixture.F, ...
        'title', sprintf('%s -- grid-Viterbi (frac=%.2f)', label, fracPresent_grid));

    nexttile;
    plotRidgeTrack(fixture.T, freqTrack_kf, presentMask_kf, bounds_kf, ...
        'displayMode', 'raw', 'S', fixture.S, 'F', fixture.F, ...
        'title', sprintf('%s -- switching-Kalman (frac=%.2f)', label, fracPresent_kf));
end

fprintf('\n=== Grid-Viterbi vs switching-Kalman, fracFramesPresent per condition ===\n');
disp(results);

fprintf(['\nLook for: fracPresent_switchingKalman near 0 for Noise/Low SNR and\n' ...
    'near the true duty cycle (~0.5, callDur_s=3 of a ~9s clip with 2s loose\n' ...
    'padding each side) for Moderate/High SNR -- i.e. actual separation between\n' ...
    'conditions, not both columns moving together the way every parameter in\n' ...
    'sweep_leakageParams.m did for the grid tracker.\n']);
