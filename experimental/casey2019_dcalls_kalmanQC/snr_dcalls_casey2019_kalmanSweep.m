%% Sweep globalReferencePercentile / meanAbsentDuration_frames on real D-calls
%
% Same 20 Casey2019 D-calls as snr_dcalls_casey2019_kalmanBatch.m (same
% RNG_SEED, so directly comparable). Currently kalmanRidge misses calls
% below ~5dB paper snrLurton (returns NaN -- dropout). Goal: can either
% parameter push detection down to lower SNR without degrading the
% already-good performance on louder calls?
%
% ONE PARAMETER AT A TIME (not a joint grid) -- same attribution-first
% methodology as sweep_leakageParams.m. Want to know which lever (if
% either) actually helps before combining them.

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

%% Build all 20 loose annotations once
annotsLoose = table();
paperSNR = nan(nSample, 1);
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
    paperSNR(i) = row.snrLurton;
end

FAINT_THRESHOLD_DB = 5;
faintMask = paperSNR < FAINT_THRESHOLD_DB;
fprintf('%d/%d sampled calls are "faint" (paper snrLurton < %g dB)\n\n', ...
    sum(faintMask), nSample, FAINT_THRESHOLD_DB);

%% Sweep 1: globalReferencePercentile (default 75)
grpValues = [50 60 65 70 75];
resultsGRP = table();
fprintf('=== Sweeping globalReferencePercentile ===\n');
for v = 1:numel(grpValues)
    grp = grpValues(v);
    p = struct('snrType', 'kalmanRidge', 'showClips', false, ...
        'ridgeParams', struct('globalReferencePercentile', grp));
    snrVals = nan(nSample, 1);
    for i = 1:nSample
        try
            snrVals(i) = snrEstimate(annotsLoose(i,:), p).snr(1);
        catch
            snrVals(i) = NaN;
        end
    end
    detectRateAll   = mean(~isnan(snrVals));
    detectRateFaint = mean(~isnan(snrVals(faintMask)));
    detectRateLoud  = mean(~isnan(snrVals(~faintMask)));
    medianSNR_loud  = median(snrVals(~faintMask), 'omitnan');
    resultsGRP = [resultsGRP; table(grp, detectRateAll, detectRateFaint, detectRateLoud, medianSNR_loud, ...
        'VariableNames', {'globalReferencePercentile', 'detectRate_all', 'detectRate_faint', ...
        'detectRate_loud', 'medianSNR_loud'})]; %#ok<AGROW>
    fprintf('  globalReferencePercentile=%2d: detect all=%3.0f%%  faint=%3.0f%%  loud=%3.0f%%  medianSNR(loud)=%.1fdB\n', ...
        grp, 100*detectRateAll, 100*detectRateFaint, 100*detectRateLoud, medianSNR_loud);
end
fprintf('\n'); disp(resultsGRP);

%% Sweep 2: meanAbsentDuration_frames (default 5)
madValues = [2 3 4 5 8 12];
resultsMAD = table();
fprintf('\n=== Sweeping meanAbsentDuration_frames ===\n');
for v = 1:numel(madValues)
    mad = madValues(v);
    p = struct('snrType', 'kalmanRidge', 'showClips', false, ...
        'ridgeParams', struct('meanAbsentDuration_frames', mad));
    snrVals = nan(nSample, 1);
    for i = 1:nSample
        try
            snrVals(i) = snrEstimate(annotsLoose(i,:), p).snr(1);
        catch
            snrVals(i) = NaN;
        end
    end
    detectRateAll   = mean(~isnan(snrVals));
    detectRateFaint = mean(~isnan(snrVals(faintMask)));
    detectRateLoud  = mean(~isnan(snrVals(~faintMask)));
    medianSNR_loud  = median(snrVals(~faintMask), 'omitnan');
    resultsMAD = [resultsMAD; table(mad, detectRateAll, detectRateFaint, detectRateLoud, medianSNR_loud, ...
        'VariableNames', {'meanAbsentDuration_frames', 'detectRate_all', 'detectRate_faint', ...
        'detectRate_loud', 'medianSNR_loud'})]; %#ok<AGROW>
    fprintf('  meanAbsentDuration_frames=%4.1f: detect all=%3.0f%%  faint=%3.0f%%  loud=%3.0f%%  medianSNR(loud)=%.1fdB\n', ...
        mad, 100*detectRateAll, 100*detectRateFaint, 100*detectRateLoud, medianSNR_loud);
end
fprintf('\n'); disp(resultsMAD);

fprintf(['\nLook for: does detectRate_faint climb as the parameter loosens, while ' ...
    'detectRate_loud/medianSNR_loud stay roughly flat? That''s a real win. If ' ...
    'detectRate_faint climbs only by also degrading medianSNR_loud (bounds ' ...
    'loosening on calls that were previously well-tracked), that''s the same ' ...
    'sensitivity/specificity tradeoff we hit before -- not free.\n']);
