%% Visual sweep: 20-call spectrogram grid, 9 parameter combinations
%
% Same 20 Casey2019 D-calls as the batch/numeric sweep scripts (same
% RNG_SEED). Rather than aggregate detect-rate numbers (which showed no
% visible movement across 50-75 / 2-12), this just shows the actual
% spectrograms + recovered bounds for every combination of LOW/DEFAULT/
% HIGH settings of globalReferencePercentile and meanAbsentDuration_frames
% -- 9 combinations total, one tiled 20-panel figure each, same layout as
% snr_dcalls_casey2019_kalmanBatch.m's bounds grid.
%
% Values pushed wider apart than the earlier numeric sweep (which tested
% 50-75 and 2-12 and found no difference) specifically to give a real
% chance of seeing something -- change these if you want a different range.

wavRoot = 'S:\work\annotatedLibrary\BAFAAL\wav\Casey2019';
captureHistoryFile = fullfile(fileparts(mfilename('fullpath')), ...
    'S4-captureHistory_casey2019MGA_vs_denseNetBmD24_judgedBSM_cut.csv');
ch = readtable(captureHistoryFile, 'VariableNamingRule', 'preserve');
tpMask = ch.verdict == 1 & ch.detect_t1 == 1;
chTP   = ch(tpMask, :);
nTP    = height(chTP);

RNG_SEED = 7;   % SAME seed as snr_dcalls_casey2019_kalmanBatch.m
N_SAMPLE = 20;
rng(RNG_SEED);
sampleRows = randperm(nTP, min(N_SAMPLE, nTP));
nSample = numel(sampleRows);

padding_s  = 0;
freqPad_Hz = [-10, 0];

%% <<< CHANGE THESE to try different low/default/high values >>>
grpValues = [70];    % globalReferencePercentile: low, default, high
madValues = [3 5 10];    % meanAbsentDuration_frames:  low, default, high

%% Build all 20 loose annotations once
annotsLoose = table();
for i = 1:nSample
    row = chTP(sampleRows(i), :);
    a = table();
    a.soundFolder    = {wavRoot};
    a.t0             = row.t0_table2 - padding_s/86400;
    a.tEnd           = row.tEnd_table2 + padding_s/86400;
    a.duration       = row.duration_table2 + 2*padding_s;
    a.freq           = [max(0, row.fLow_table2 - freqPad_Hz(1)), row.fHigh_table2 + freqPad_Hz(2)];
    a.channel        = row.channel_table2;
    a.classification = {'Bm-D'};
    annotsLoose = [annotsLoose; a]; %#ok<AGROW>
end

pShow = struct('yLims', [0 150], 'pre', 1, 'post', 1);
labels = {'low', 'default', 'high'};

fprintf('9 combinations x %d calls = %d spectrogram renders -- this will take a while.\n\n', ...
    nSample, 9*nSample);

for gIdx = 1:length(grpValues)
    for mIdx = 1:length(madValues)
        grp = grpValues(gIdx);
        mad = madValues(mIdx);
        fprintf('globalReferencePercentile=%s(%.1f), meanAbsentDuration_frames=%s(%.1f)...\n', ...
            labels{gIdx}, grp, labels{mIdx}, mad);

        fig = figure('Name', sprintf('grp=%s(%.0f) mad=%s(%.1f)', labels{gIdx}, grp, labels{mIdx}, mad), ...
            'Units', 'pixels', 'Position', [50 50 1500 800]);
        tlo = tiledlayout(fig, ceil(nSample/5), 5, 'TileSpacing', 'compact', 'Padding', 'compact');
        title(tlo, sprintf('globalReferencePercentile=%s (%.1f), meanAbsentDuration\\_frames=%s (%.1f)', ...
            labels{gIdx}, grp, labels{mIdx}, mad), 'FontWeight', 'bold', 'Interpreter', 'none');

        for i = 1:nSample
            p = struct('snrType', 'kalmanRidge', 'showClips', true, 'pauseAfterPlot', false, ...
                'plotParams', pShow, 'ridgeParams', struct( ...
                'globalReferencePercentile', grp, 'meanAbsentDuration_frames', mad));

            nexttile(tlo);
            try
                snrVal = snrEstimate(annotsLoose(i,:), p).snr(1);
                title(sprintf('row %d | %.1f dB', sampleRows(i), snrVal), 'interpreter', 'none', 'FontSize', 7);
            catch ME
                title(sprintf('row %d | ERROR', sampleRows(i)), 'interpreter', 'none', 'FontSize', 7);
                fprintf('    row %d ERROR: %s\n', sampleRows(i), ME.message);
            end
        end
    end
end

fprintf(['\nDone -- 9 figure windows, one per combination. Compare the same row ' ...
    'across figures (e.g. all nine "row 42" panels) to see whether the tracked ' ...
    'line/bounds actually change with these settings, rather than reading it off ' ...
    'a summary number.\n']);
