%% Real-data batch: ridge / momentumRidge / kalmanRidge vs human / Koogu / paper
%
% Casey2019 D-calls (Miller et al. 2022). Samples N_SAMPLE analyst true
% positives (not all 1319 -- keep this fast to iterate), and produces:
%   (1) a numeric table + scatter plots: SNR for all three methods vs.
%       the paper's own snrLurton, for qualitative agreement/spread
%   (2) a tiled visual grid: kalmanRidge's spectrogram + recovered bounds
%       for every sampled call, so bounds tightness can be scanned across
%       many calls in one screenful (snrEstimate's public API doesn't
%       expose per-call methodData/bounds numerically -- this is the
%       visual equivalent, same convention as the single-row pilot script)
%
% Uses the SAME loose-window construction as the (manually tuned) pilot
% script: Koogu's own box, no time padding (already wide), freq raised by
% 10 Hz on the low end only (to exclude low-frequency noise/shipping
% clutter well below the call band).

wavRoot = 'S:\work\annotatedLibrary\BAFAAL\wav\Casey2019';

captureHistoryFile = fullfile(fileparts(mfilename('fullpath')), ...
    'S4-captureHistory_casey2019MGA_vs_denseNetBmD24_judgedBSM_cut.csv');

ch = readtable(captureHistoryFile, 'VariableNamingRule', 'preserve');
tpMask = ch.verdict == 1 & ch.detect_t1 == 1;
chTP   = ch(tpMask, :);
nTP    = height(chTP);
fprintf('%d analyst true positives available\n', nTP);

%% <<< CHANGE THIS to pick a different sample >>>
N_SAMPLE  = 20;
RNG_SEED  = 7;   % change for a different random draw
% Or bypass random sampling entirely -- set sampleRows directly, e.g.:
% sampleRows = [1 2 3 4 17 42 108 250];

rng(RNG_SEED);
sampleRows = randperm(nTP, min(N_SAMPLE, nTP));
nSample = numel(sampleRows);
fprintf('Sampling %d rows (seed=%d)...\n\n', nSample, RNG_SEED);

padding_s  = 0;        % Koogu boxes are already wide -- no extra time padding
freqPad_Hz = [-10, 0]; % [subtract-from-fLow, add-to-fHigh] -- raises fLow by
                        % 10 Hz only, per pilot findings (low-frequency
                        % clutter below the call band was biasing peak-pick)

results = table();

for i = 1:nSample
    idx = sampleRows(i);
    row = chTP(idx, :);

    annotLoose = table();
    annotLoose.soundFolder    = {wavRoot};
    annotLoose.t0             = row.t0_table2 - padding_s/86400;
    annotLoose.tEnd           = row.tEnd_table2 + padding_s/86400;
    annotLoose.duration       = row.duration_table2 + 2*padding_s;
    annotLoose.freq           = [max(0, row.fLow_table2 - freqPad_Hz(1)), row.fHigh_table2 + freqPad_Hz(2)];
    annotLoose.channel        = row.channel_table2;
    annotLoose.classification = {'Bm-D'};

    try
        snrRidgeVal = snrEstimate(annotLoose, struct('snrType', 'ridge',         'showClips', false)).snr(1);
        snrMomVal   = snrEstimate(annotLoose, struct('snrType', 'momentumRidge', 'showClips', false)).snr(1);
        snrKalVal   = snrEstimate(annotLoose, struct('snrType', 'kalmanRidge',   'showClips', false)).snr(1);
        snrSpecVal  = snrEstimate(annotLoose, struct('snrType', 'spectrogramSlices', 'showClips', false)).snr(1);
        errMsg = '';
    catch ME
        snrRidgeVal = NaN; snrMomVal = NaN; snrKalVal = NaN; snrSpecVal = NaN;
        errMsg = ME.message;
    end

    results = [results; table(idx, row.BeginFile_table1(1), row.snrLurton, ...
        row.fLow_table1, row.fHigh_table1, row.duration_table1, ...
        row.fLow_table2, row.fHigh_table2, row.duration_table2, ...
        snrRidgeVal, snrMomVal, snrKalVal, snrSpecVal, {errMsg}, ...
        'VariableNames', {'row', 'wavFile', 'paper_snrLurton', ...
        'human_fLow', 'human_fHigh', 'human_dur', ...
        'koogu_fLow', 'koogu_fHigh', 'koogu_dur', ...
        'snr_ridge', 'snr_momentumRidge', 'snr_kalmanRidge', 'snr_spectrogramSlices', 'errMsg'})]; %#ok<AGROW>

    if isempty(errMsg)
        fprintf('  %d/%d (row %d): paper=%.1fdB  ridge=%.1f  momentumRidge=%.1f  kalmanRidge=%.1f  spectrogramSlices=%.1f\n', ...
            i, nSample, idx, row.snrLurton, snrRidgeVal, snrMomVal, snrKalVal, snrSpecVal);
    else
        fprintf('  %d/%d (row %d): ERROR -- %s\n', i, nSample, idx, errMsg);
    end
end

fprintf('\n');
disp(results(:, {'row','wavFile','paper_snrLurton','snr_ridge','snr_momentumRidge','snr_kalmanRidge','snr_spectrogramSlices'}));

outFile = fullfile(fileparts(mfilename('fullpath')), 'snr_dcalls_casey2019_kalmanBatch_results.csv');
writetable(results, outFile);
fprintf('Saved: %s\n\n', outFile);

%% (1) Numeric comparison: scatter plots vs paper snrLurton and vs each other
ok = ~isnan(results.snr_kalmanRidge);

figScatter = figure('Name', 'kalmanRidge batch — numeric comparison', ...
    'Units', 'pixels', 'Position', [50 50 1450 380]);
tloS = tiledlayout(figScatter, 1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tloS, sprintf('Casey2019 D-calls, n=%d sampled true positives', nSample), 'FontWeight', 'bold');

nexttile(tloS);
scatter(results.paper_snrLurton(ok), results.snr_kalmanRidge(ok), 30, 'filled');
hold on; lims = [min(xlim, ylim) max(xlim, ylim)]; plot(lims, lims, 'k--'); hold off;
xlabel('paper snrLurton (dB)'); ylabel('kalmanRidge (dB)'); title('kalmanRidge vs paper'); grid on; axis square;

nexttile(tloS);
scatter(results.snr_momentumRidge(ok), results.snr_kalmanRidge(ok), 30, 'filled');
hold on; lims = [min(xlim, ylim) max(xlim, ylim)]; plot(lims, lims, 'k--'); hold off;
xlabel('momentumRidge (dB)'); ylabel('kalmanRidge (dB)'); title('kalmanRidge vs momentumRidge'); grid on; axis square;

nexttile(tloS);
scatter(results.snr_ridge(ok), results.snr_kalmanRidge(ok), 30, 'filled');
hold on; lims = [min(xlim, ylim) max(xlim, ylim)]; plot(lims, lims, 'k--'); hold off;
xlabel('ridge (dB)'); ylabel('kalmanRidge (dB)'); title('kalmanRidge vs ridge'); grid on; axis square;

nexttile(tloS);
scatter(results.snr_spectrogramSlices(ok), results.snr_kalmanRidge(ok), 30, 'filled');
hold on; lims = [min(xlim, ylim) max(xlim, ylim)]; plot(lims, lims, 'k--'); hold off;
xlabel('spectrogramSlices, simple (dB)'); ylabel('kalmanRidge (dB)'); title('kalmanRidge vs spectrogramSlices'); grid on; axis square;

%% (2) Visual comparison: kalmanRidge's recovered bounds, tiled across the sample
pShow = struct('yLims', [0 150], 'pre', 1, 'post', 1);

figGrid = figure('Name', 'kalmanRidge batch — bounds grid', ...
    'Units', 'pixels', 'Position', [50 50 1500 800]);
tloG = tiledlayout(figGrid, ceil(nSample/5), 5, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tloG, 'kalmanRidge recovered bounds, all sampled calls', 'FontWeight', 'bold');

for i = 1:nSample
    idx = sampleRows(i);
    row = chTP(idx, :);
    if ~isnan(results.snr_kalmanRidge(i))
        annotLoose = table();
        annotLoose.soundFolder    = {wavRoot};
        annotLoose.t0             = row.t0_table2 - padding_s/86400;
        annotLoose.tEnd           = row.tEnd_table2 + padding_s/86400;
        annotLoose.duration       = row.duration_table2 + 2*padding_s;
        annotLoose.freq           = [max(0, row.fLow_table2 - freqPad_Hz(1)), row.fHigh_table2 + freqPad_Hz(2)];
        annotLoose.channel        = row.channel_table2;
        annotLoose.classification = {'Bm-D'};

        nexttile(tloG);
        p = struct('snrType', 'kalmanRidge', 'showClips', true, 'pauseAfterPlot', false, 'plotParams', pShow);
        snrVal = snrEstimate(annotLoose, p).snr(1);
        title(sprintf('row %d | %.1f dB', idx, snrVal), 'interpreter', 'none', 'FontSize', 7);
    end
end

fprintf(['\nLook for: does kalmanRidge''s tightened box consistently sit on the ' ...
    'highest-SNR core of each call, or does it sometimes latch onto something ' ...
    'unrelated (as row 1 did before the whitening fix)? Note any rows worth a ' ...
    'closer look with the single-row pilot script.\n']);
