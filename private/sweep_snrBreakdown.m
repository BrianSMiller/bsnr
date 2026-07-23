%% Find the SNR at which bound recovery breaks down, both trackers
% Reframing from "detect vs no detect" to what actually matters for the
% Koogu-fixed-window use case: given a real call IS present somewhere in
% a loose window, how tight/accurate are the recovered bounds, and how
% often does the tracker go silent on a real call (dropout) rather than
% just being loose?
%
% Unlike compareTrackers_synthetic.m's 4 single-draw conditions, this
% sweeps sweepAmplitude FINELY (spaced evenly in dB, converted back to
% amplitude) and repeats each level N_REPEATS times with independent
% noise draws (buildSyntheticSweepFixture is unseeded by design), so we
% get a distribution per SNR level, not one potentially-lucky/unlucky
% draw -- important since compareTrackers_synthetic.m's Noise-only/Low
% SNR both landing on exactly 0.00 was itself worth a second look before
% trusting it.
%
% Metrics per SNR level (across N_REPEATS draws):
%   dropoutRate      fraction of trials where bounds.t0 is NaN (tracker
%                    declared no call at all, despite one being present
%                    at true SNR) -- the failure mode that matters most
%                    for the actual use case.
%   Among trials that DID detect something:
%     t0Err/tEndErr (s), fLowErr/fHighErr (Hz) -- median absolute error
%     against known ground truth (median, not mean, so a rare bad
%     outlier trial doesn't dominate the summary the way it would for
%     grid-Viterbi's stray-segment failure mode).

N_REPEATS = 15;

SNR_DB_GRID = -20:2:8;   % roughly spans Low SNR (-13.5dB) to High SNR (+6.5dB), finer resolution
noiseRMS = 1.0;
sweepAmplitudes = sqrt(2 * 10.^(SNR_DB_GRID/10)) * noiseRMS;

trackers = struct( ...
    'name', {'gridViterbi', 'switchingKalman'}, ...
    'fcn', {@viterbiRidgeTrackWithPresence, @viterbiKalmanPresenceTrack}, ...
    'args', {{'accelPenalty', 10}, {}} );

results = table();

for s = 1:numel(SNR_DB_GRID)
    snrDB = SNR_DB_GRID(s);
    amp = sweepAmplitudes(s);

    for trk = 1:numel(trackers)
        trackerName = trackers(trk).name;
        trackerFcn  = trackers(trk).fcn;
        trackerArgs = trackers(trk).args;

        detected = false(N_REPEATS, 1);
        t0Err = nan(N_REPEATS, 1); tEndErr = nan(N_REPEATS, 1);
        fLowErr = nan(N_REPEATS, 1); fHighErr = nan(N_REPEATS, 1);

        for r = 1:N_REPEATS
            fixture = buildSyntheticSweepFixture(amp);
            [freqTrack, presentMask] = trackerFcn(fixture.S, fixture.F, fixture.searchBand, trackerArgs{:});
            bounds = deriveBoundsFromPresenceTrack(fixture.T, freqTrack, presentMask);

            detected(r) = ~isnan(bounds.t0);
            if detected(r)
                t0Err(r)    = abs(bounds.t0 - fixture.trueT0);
                tEndErr(r)  = abs(bounds.tEnd - fixture.trueTEnd);
                fLowErr(r)  = abs(bounds.fLow - fixture.trueFLow);
                fHighErr(r) = abs(bounds.fHigh - fixture.trueFHigh);
            end
        end

        results = [results; table(snrDB, {trackerName}, ...
            1 - mean(detected), ...
            median(t0Err, 'omitnan'), median(tEndErr, 'omitnan'), ...
            median(fLowErr, 'omitnan'), median(fHighErr, 'omitnan'), ...
            'VariableNames', {'snrDB', 'tracker', 'dropoutRate', ...
            'medT0Err_s', 'medTEndErr_s', 'medFLowErr_Hz', 'medFHighErr_Hz'})]; %#ok<AGROW>
    end

    fprintf('SNR=%+.0f dB done (%d/%d)\n', snrDB, s, numel(SNR_DB_GRID));
end

fprintf('\n=== SNR breakdown sweep (N_REPEATS=%d per level) ===\n', N_REPEATS);
disp(results);

%% Plot: dropout rate and bound error vs SNR, both trackers overlaid
figure;
tl = tiledlayout(3, 1);
title(tl, sprintf('SNR breakdown (N=%d draws/level, unseeded noise each draw)', N_REPEATS));

gridRows = strcmp(results.tracker, 'gridViterbi');
kfRows   = strcmp(results.tracker, 'switchingKalman');

nexttile;
plot(results.snrDB(gridRows), results.dropoutRate(gridRows), 'o-', 'DisplayName', 'grid-Viterbi'); hold on;
plot(results.snrDB(kfRows), results.dropoutRate(kfRows), 's-', 'DisplayName', 'switching-Kalman');
xlabel('SNR (dB)'); ylabel('Dropout rate'); ylim([0 1]); legend('Location', 'best'); grid on;
title('Fraction of trials with NO detection (real call present)');

nexttile;
plot(results.snrDB(gridRows), results.medT0Err_s(gridRows), 'o-', 'DisplayName', 'grid-Viterbi t0'); hold on;
plot(results.snrDB(kfRows), results.medT0Err_s(kfRows), 's-', 'DisplayName', 'switching-Kalman t0');
xlabel('SNR (dB)'); ylabel('Median |t0 error| (s)'); legend('Location', 'best'); grid on;
title('Time bound accuracy (detected trials only)');

nexttile;
plot(results.snrDB(gridRows), results.medFLowErr_Hz(gridRows), 'o-', 'DisplayName', 'grid-Viterbi fLow'); hold on;
plot(results.snrDB(kfRows), results.medFLowErr_Hz(kfRows), 's-', 'DisplayName', 'switching-Kalman fLow');
xlabel('SNR (dB)'); ylabel('Median |fLow error| (Hz)'); legend('Location', 'best'); grid on;
title('Frequency bound accuracy (detected trials only)');

fprintf(['\nLook for: the SNR at which dropoutRate climbs away from 0, and whether\n' ...
    'bound errors are already degrading BEFORE dropout kicks in (a warning sign,\n' ...
    'not just a cliff) or stay tight right up until the tracker goes silent (a\n' ...
    'cleaner failure mode -- wrong bounds are worse than no bounds, since a\n' ...
    'silent/NaN result is at least visibly a non-answer). Compare where the two\n' ...
    'trackers'' curves cross, if they do.\n']);
