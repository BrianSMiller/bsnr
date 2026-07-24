%% Real-data pilot: kalmanRidge vs human vs Koogu, ONE D-call at a time
%
% Casey2019 D-call dataset (Miller et al. 2022). For a single analyst
% true-positive detection, compares:
%   - human-annotated bounds (table1)
%   - Koogu's fixed detection box (table2) -- the "denseNetBmD24" detector
%   - ridge / momentumRidge / kalmanRidge's own recovered bounds, given
%     ONLY Koogu's loose box (+ padding) as input -- the actual
%     motivating use case: can bsnr recover something closer to the
%     human box from Koogu's fixed one?
%
% CHANGE PICK_ROW BELOW AND RE-RUN to step through detections. Printed at
% the top is nTP (total analyst true positives available) so you know the
% valid range.

wavRoot = 'S:\work\annotatedLibrary\BAFAAL\wav\Casey2019';

captureHistoryFile = fullfile(fileparts(mfilename('fullpath')), ...
    'S4-captureHistory_casey2019MGA_vs_denseNetBmD24_judgedBSM_cut.csv');

ch = readtable(captureHistoryFile, 'VariableNamingRule', 'preserve');
tpMask = ch.verdict == 1 & ch.detect_t1 == 1;
chTP   = ch(tpMask, :);
nTP    = height(chTP);
fprintf('%d analyst true positives available (valid PICK_ROW range: 1-%d)\n', nTP, nTP);

%% <<< CHANGE THIS to step through detections >>>
% PICK_ROW = 2;

row = chTP(PICK_ROW, :);
fprintf('\nRow %d/%d: %s  t0=%.3f  paper snrLurton=%.1f dB\n', ...
    PICK_ROW, nTP, row.BeginFile_table1{1}, row.t0_table1, row.snrLurton);
fprintf('  Human box:  [%.1f %.1f] Hz, %.2f s (t0=%.6f tEnd=%.6f)\n', ...
    row.fLow_table1, row.fHigh_table1, row.duration_table1, row.t0_table1, row.tEnd_table1);
fprintf('  Koogu box:  [%.1f %.1f] Hz, %.2f s (t0=%.6f tEnd=%.6f)\n', ...
    row.fLow_table2, row.fHigh_table2, row.duration_table2, row.t0_table2, row.tEnd_table2);

%% Build the loose (Koogu box + padding) window that ridge/momentumRidge/
% kalmanRidge will all be asked to refine
padding_s = 0;      % time padding, both sides
freqPad_Hz = [-10, 0];    % frequency padding, both sides

annotLoose = table();
annotLoose.soundFolder = {wavRoot};
annotLoose.t0          = row.t0_table2 - padding_s/86400;
annotLoose.tEnd        = row.tEnd_table2 + padding_s/86400;
annotLoose.duration    = row.duration_table2 + 2*padding_s;
annotLoose.freq        = [max(0, row.fLow_table2 - freqPad_Hz(1)), row.fHigh_table2 + freqPad_Hz(2)];
annotLoose.channel     = row.channel_table2;
annotLoose.classification = {'Bm-D'};

fprintf('  Loose window fed to trackers: [%.1f %.1f] Hz, %.2f s\n\n', ...
    annotLoose.freq(1), annotLoose.freq(2), annotLoose.duration);

%% Run ridge / momentumRidge / kalmanRidge on the SAME loose window
% showClips=true draws the spectrogram with the recovered bounds/ridge
% overlaid -- that overlay IS the qualitative comparison against the
% human/Koogu numbers printed above.

pShow = struct('yLims', [0 150], 'pre', 1, 'post', 1);

fig = figure('Name', sprintf('Row %d: %s', PICK_ROW, row.BeginFile_table1{1}), ...
    'Units', 'pixels', 'Position', [50 50 1400 380]);
tlo = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tlo, sprintf(['Row %d/%d -- human [%.0f %.0f]Hz %.2fs | Koogu [%.0f %.0f]Hz %.2fs | ' ...
    'paper snrLurton=%.1fdB'], PICK_ROW, nTP, row.fLow_table1, row.fHigh_table1, ...
    row.duration_table1, row.fLow_table2, row.fHigh_table2, row.duration_table2, row.snrLurton), ...
    'FontWeight', 'bold', 'FontSize', 9);

nexttile(tlo);
p = struct('snrType', 'ridge', 'showClips', true, 'pauseAfterPlot', false, 'plotParams', pShow);
snrRidgeVal = snrEstimate(annotLoose, p).snr(1);
title(sprintf('ridge (assumes whole loose box) | %.1f dB', snrRidgeVal), ...
    'interpreter', 'none', 'FontSize', 8);

nexttile(tlo);
p = struct('snrType', 'momentumRidge', 'showClips', true, 'pauseAfterPlot', false, 'plotParams', pShow);
snrMomVal = snrEstimate(annotLoose, p).snr(1);
title(sprintf('momentumRidge (own bounds) | %.1f dB', snrMomVal), ...
    'interpreter', 'none', 'FontSize', 8);

nexttile(tlo);
p = struct('snrType', 'kalmanRidge', 'showClips', true, ...
    'pauseAfterPlot', false, 'plotParams', pShow,...
    'ridgeParams', struct('meanPresentDuration_frames', 60,...
                          'measNoiseFreq_bins2',2));
snrKalVal = snrEstimate(annotLoose, p).snr(1);
title(sprintf('kalmanRidge (own bounds, RECOMMENDED) | %.1f dB', snrKalVal), ...
    'interpreter', 'none', 'FontSize', 8);

fprintf('ridge=%.1f dB  momentumRidge=%.1f dB  kalmanRidge=%.1f dB\n', ...
    snrRidgeVal, snrMomVal, snrKalVal);
if isnan(snrKalVal)
    fprintf(['NOTE: kalmanRidge returned NaN -- dropout (no detectable call at ' ...
        'trackable confidence). Real, calibrated behaviour, not necessarily a bug -- ' ...
        'see snrKalmanRidge.m. Worth noting which rows this happens on.\n']);
end
