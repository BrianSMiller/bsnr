function [snr, rmsSignal, rmsNoise, noiseVar, fileInfo, resolvedParams] = snrEstimateImpl(annot, options)
% Measure the signal-to-noise ratio (SNR) of one or more acoustic detections.
%
% The noise floor is computed from a time segment adjacent to each event,
% with the same bandwidth and duration as the event.
%
% For a scalar annotation, results are returned as scalars.
% For a vector of annotations, results are returned as a table. Processing
% is serial below params.parallelThreshold detections and parallel above it.
%
% INPUTS
%   annot  - Scalar struct, struct array, or table of detections.
%            Required fields per element:
%              .soundFolder   path to folder of wav files (see wavFolderInfo)
%              .t0, .tEnd     Detection start/end as MATLAB datenums (double)
%                             or datetime objects. Datenums are accepted for
%                             backward compatibility but datetime is preferred.
%              .duration      detection duration in seconds
%              .freq          [lowHz highHz] frequency band of detection
%              .channel       recording channel index
%
%
%   params - Optional struct of analysis parameters. All fields optional:
%              .parallelThreshold  Min annotations to trigger parfor.
%                                  Default: 100. Set Inf to force serial,
%                                  1 to force parallel.
%              .verbose            Print progress output. Default: true.
%                                  Set false to suppress all output.
%              .nfft               FFT length in samples for spectrogram-based
%                                  methods. When set, this is used directly
%                                  and recorded in the output for
%                                  reproducibility. Default: [] (derive from
%                                  nSlices).
%                                  IMPORTANT: for batch processing, nfft must
%                                  be constant across all annotations for
%                                  results to be comparable. When not set,
%                                  nfft is derived from the median annotation
%                                  duration and a warning is issued. The
%                                  fraction of annotations too short for the
%                                  chosen nfft is also reported; if >= 10%
%                                  a stronger warning suggests reducing nfft.
%              .nOverlap           FFT overlap in samples. Default: [] (set
%                                  to floor(nfft * 0.75) automatically).
%              .nSlices            Target number of STFT windows across the
%                                  detection. Used to derive nfft when
%                                  params.nfft is not set:
%                                    nfft = 2^nextpow2(duration/nSlices/0.75
%                                                      * sampleRate)
%                                  Default: 30.
%              .noiseDelay         Gap in seconds between signal and noise
%                                  windows. Default: 0.5 s.
%              .noiseLocation      Noise window placement strategy:
%                                    'beforeAndAfter'       (default)
%                                    'before'
%                                    'randomBeforeAndAfter'
%                                  Legacy aliases (use noiseDuration_s instead):
%                                    '25sBefore'            (before, 25 s)
%                                    '30sBeforeAndAfter'    (beforeAndAfter, 30 s)
%              .noiseDuration_s    Noise window duration in seconds.
%                                  Default: [] (match annotation duration).
%                                  Example: params.noiseDuration_s = 60
%                                  sets a 60 s window regardless of call
%                                  duration, with placement from noiseLocation.
%              .freq               Override [lowHz highHz] frequency band.
%                                  Falls back to annot.freq if absent.
%              .snrType            Power estimation method:
%                                    'spectrogram'          (default)
%                                    'spectrogramSlices'
%                                    'timeDomain'
%                                    'ridge'
%                                    'momentumRidge' (switching-state
%                                                   presence/absence ridge
%                                                   tracker; see snrMomentumRidge.
%                                                   Superseded by kalmanRidge
%                                                   for loose-bounds
%                                                   refinement -- kept for
%                                                   comparison/fallback)
%                                    'kalmanRidge'  (RECOMMENDED for loose-
%                                                   bounds refinement:
%                                                   2-state switching-Kalman-
%                                                   filter presence/absence
%                                                   tracker; see
%                                                   snrKalmanRidge. Falls
%                                                   back gracefully rather
%                                                   than returning NaN on
%                                                   dropout -- see
%                                                   .fallbackMode below)
%                                    'synchrosqueeze'
%                                    'quantiles'    (within-window percentile;
%                                                   see Miller et al. 2022)
%                                    'nist'         (frame energy histogram;
%                                                   NIST 1992 / NIST STNR)
%              .ridgeParams        Sub-struct for ridge, momentumRidge,
%                                  kalmanRidge, and synchrosqueeze (fields
%                                  used depend on snrType):
%                                    .ridgePenalty  tfridge penalty (default 1)
%                                    .guardBins     bins excluded around ridge
%                                                   (default 2)
%                                    .accelPenalty  momentumRidge: cost per
%                                                   squared acceleration
%                                                   (default 0.3; see
%                                                   snrMomentumRidge for
%                                                   validated per-dataset
%                                                   ranges)
%                                    .onsetCost_dB  momentumRidge: ABSENT->
%                                                   START cost (default 6)
%                                    .offsetCost_dB momentumRidge: PRESENT->
%                                                   ABSENT cost (default 3)
%                                    .globalReferencePercentile  momentumRidge
%                                                   and kalmanRidge: clip-wide
%                                                   (not per-frame) noise-floor
%                                                   quantile for emission
%                                                   (default 75)
%                                    .processNoiseVel_bins2  kalmanRidge:
%                                                   velocity persistence
%                                                   (default 0.05; see
%                                                   viterbiKalmanPresenceTrack)
%                                    .meanPresentDuration_frames,
%                                    .meanAbsentDuration_frames  kalmanRidge:
%                                                   expected dwell times,
%                                                   set the mode-switch
%                                                   probabilities (defaults
%                                                   20, 5)
%                                    .fallbackMode  kalmanRidge: what to do
%                                                   on dropout (no call
%                                                   found at trackable
%                                                   confidence). Default ''
%                                                   (OFF -- return NaN, no
%                                                   guessing). Set to the
%                                                   name of any other
%                                                   snrType (e.g.
%                                                   'spectrogram',
%                                                   'momentumRidge') to opt
%                                                   into a fallback,
%                                                   dispatched with that
%                                                   method's own defaults.
%                                                   See snrKalmanRidge -- a
%                                                   dropout is a real,
%                                                   calibrated "no call
%                                                   here" signal, not a
%                                                   failure.
%              .useLurton          If true, use Lurton (2010, eq. 6.26):
%                                    SNR = 10*log10((S-N)^2 / noiseVar)
%                                  If false (default), use simple power ratio:
%                                    SNR = 10*log10(rmsSignal / rmsNoise)
%                                  See Miller et al. (2021) for usage.
%              .showClips          Plot signal/noise spectrogram (scalar
%                                  input only). Default false. Ignored
%                                  (with a warning) in parallel mode.
%              .pauseAfterPlot     Pause after each plot. Default true.
%                                  Set false for automated review.
%              .displayType        Display type when showClips=true:
%                                    'spectrogram'  (default for most methods)
%                                    'timeSeries'   per-slice band power vs time
%                                                   (per-sample for timeDomain)
%                                    'histogram'    slice power distributions
%                                  Per-method defaults:
%                                    nist      -> 'histogram'
%                                    timeDomain -> 'timeSeries'
%                                    others    -> 'spectrogram'
%              .plotParams      Optional display overrides (display-only;
%                                  win/overlap are always derived from nSlices
%                                  to match the computation window):
%                                    .yLims  [loHz hiHz] frequency axis range
%                                    .pre    seconds before noise window
%                                    .post   seconds after signal window
%              .removeClicks       Click suppression parameters:
%                                    .threshold  (default 3)
%                                    .power      (default 1000)
%              .calibration        Instrument calibration struct (see metaDataCasey2019).
%                                 Also accepted as .metadata for backward compatibility.
%
% OUTPUTS - scalar input
%   snr        SNR in dB
%   rmsSignal  RMS signal power (linear)
%   rmsNoise   RMS noise power (linear)
%   noiseVar   Variance of noise power (same units as rmsSignal^2)
%   fileInfo   File info struct from getAudioFromFiles
%   resultTable  [] for scalar input
%
% OUTPUTS - vector input
%   snr         Table with columns (same as resultTable):
%   resultTable Table with columns (same as snr, provided for clarity):
%                 snr            SNR in dB  (Tethys: SNR_dB)
%                 signalRMSdB    Signal RMS level in dB
%                 noiseRMSdB     Noise RMS level in dB
%                 noiseVar       Noise power variance
%               When params.calibration is provided, also includes:
%                 signalBandLevel_dBuPa  Calibrated signal level (dB re 1 uPa)
%                 noiseBandLevel_dBuPa   Calibrated noise level  (dB re 1 uPa)
%               Always also includes (2026-07-24):
%                 t0, tEnd, duration, freq  Recovered bounds for methods
%                                with a bounds-refinement concept
%                                (momentumRidge, kalmanRidge); pass
%                                through the ORIGINAL annotation's own
%                                bounds unchanged for every other method,
%                                or when refinement found no call at
%                                trackable confidence (dropout, no
%                                fallback). t0/tEnd here are ALWAYS
%                                absolute datenums (already converted from
%                                the method's own relative-seconds
%                                convention -- see processAnnotation).
%                 boundsRefined  true if t0/tEnd/freq above are genuinely
%                                refined, false if passed through
%                                unchanged. Same convention as
%                                trimAnnotation's trimApplied column.
%               Tethys field mapping:
%                 snr_dB  ← resultTable.snr
%                 ReceivedLevel_dB ← resultTable.signalBandLevel_dBuPa
%                 Start/End ← annot.t0/tEnd (pass as datetime or datenum)
%                 MinFreq_Hz/MaxFreq_Hz ← annot.freq(:,1)/annot.freq(:,2)
%                 NOTE: the Tethys mapping above still reads from the
%                 ORIGINAL annot, not resultTable.t0/tEnd/freq -- using
%                 the refined bounds instead is a reasonable follow-up,
%                 not yet wired in.
%   rmsSignal, rmsNoise, noiseVar, fileInfo are empty ([]) for vector input.
%
% Brian Miller, Australian Antarctic Division, 2017.
% Refactored 2025.

arguments
    annot
    options.snrType            char     = 'spectrogram'
    options.freq                        = []
    options.nfft                        = []
    options.nOverlap                    = []
    options.nSlices            double   = 30
    options.noiseDelay         double   = 0.5
    options.noiseLocation      char     = 'beforeAndAfter'
    options.noiseDuration_s             = []
    options.useLurton          logical  = false
    options.showClips          logical  = false
    options.pauseAfterPlot     logical  = true
    options.verbose            logical  = false
    options.calibration                 = []
    options.metadata                    = []
    options.removeClicks                = []
    options.ridgeParams        struct   = struct()
    options.resampleRate                = []
    options.parallelThreshold  double   = 100
    options.plotParams                  = []
    options.displayType                 = []
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Input handling
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% metadata -> calibration alias
if ~isempty(options.metadata) && isempty(options.calibration)
    options.calibration = options.metadata;
end

% removeClicks sub-field defaults
if ~isempty(options.removeClicks)
    if ~isfield(options.removeClicks, 'threshold')
        options.removeClicks.threshold = 3;
    end
    if ~isfield(options.removeClicks, 'power')
        options.removeClicks.power = 1000;
    end
end

params = options;

if istable(annot)
    annot = table2struct(annot);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Dispatch: scalar vs vector
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Resolve nfft before dispatching so resolvedParams reflects actual values used.
if isempty(params.nfft)
    try
        sf = wavFolderInfo(annot(1).soundFolder, '', false, false);
        sr = sf(1).sampleRate;
    catch
        sr = 2000;
    end
    durations = [annot.duration];
    params.nfft    = 2^nextpow2(floor(median(durations) / params.nSlices / 0.75 * sr));
    params.nOverlap = floor(params.nfft * 0.75);
end
if isempty(params.nOverlap)
    params.nOverlap = floor(params.nfft * 0.75);
end

% Always use processBatch — handles n=1 and n>1 uniformly.
% Always returns a result table.
[snr, rmsSignal, rmsNoise, noiseVar, fileInfo] = processBatch(annot, params);
resolvedParams = params;   % nfft already resolved above

end % snrEstimate

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Batch dispatcher (serial or parallel depending on count)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [snr, rmsSignal, rmsNoise, noiseVar, fileInfo] = ...
    processBatch(annot, params)
% NOTE: outT0Vec/outTEndVec/outFLowVec/outFHighVec/boundsRefinedVec
% (collected in the loop below) become COLUMNS on the same resultTable
% below, not new positional outputs of this function -- matches
% trimAnnotation's convention of returning refined bounds as fields/
% columns on the same object shape, not a second parallel output.

nDet      = numel(annot);
% Use parfor if batch >= parallelThreshold (starts pool if needed)
% or if a pool is already running (always use it, no downside).
% plotFlag (showClips) forces serial — plots require the main thread.
hasParallel = ~isempty(ver('parallel'));
useParfor   = ~params.showClips && hasParallel && ...
    (nDet >= params.parallelThreshold || ~isempty(gcp('nocreate')));
if useParfor && isempty(gcp('nocreate'))
    parpool('Processes', max(1, feature('numcores') - 1));
end

%--------------------------------------------------------------------------
% Resolve nfft/nOverlap at the batch level before any processing begins.
% A constant nfft across all annotations is essential for comparability:
% per-annotation nfft produces SNR values at different frequency resolutions
% that cannot be directly compared or reproduced without knowing each
% annotation's exact duration.
%--------------------------------------------------------------------------
if isempty(params.nfft)
    durations   = [annot.duration];
    medianDur   = median(durations);
    minDur      = min(durations);
    maxDur      = max(durations);
    sampleRate  = [];   % unknown until audio loaded; use a representative value
    % Estimate sampleRate from the first annotation's folder if possible
    try
        sf = wavFolderInfo(annot(1).soundFolder, '', false, false);
        if ~isempty(sf), sampleRate = sf(1).sampleRate; end
    catch
    end
    if isempty(sampleRate)
        sampleRate = 2000;   % safe fallback; warn below
    end

    overlap  = 0.75;
    nfftBatch = 2^nextpow2(floor(medianDur / params.nSlices / overlap * sampleRate));
    nOverlapBatch = floor(nfftBatch * overlap);

    % Count how many annotations are too short for this nfft
    nTooShort   = sum(durations * sampleRate < nfftBatch);
    pctTooShort = 100 * nTooShort / nDet;

    baseMsg = sprintf(['nfft not set for batch of %d annotations. ' ...
        'Using median duration (%.2f s, range %.2f\x96%.2f s) ' ...
        '\x2192 nfft=%d, nOverlap=%d at %d Hz. ' ...
        '%d/%d annotations (%.0f%%) shorter than nfft will return NaN. ' ...
        'Set params.nfft explicitly for reproducible results.'], ...
        nDet, medianDur, minDur, maxDur, ...
        nfftBatch, nOverlapBatch, sampleRate, ...
        nTooShort, nDet, pctTooShort);

    if pctTooShort >= 10
        warning('snrEstimate:nfftHighTruncation', ...
            '%s\nConsider reducing params.nSlices or setting params.nfft directly.', ...
            baseMsg);
    elseif nTooShort > 0
        warning('snrEstimate:nfftTruncation', '%s', baseMsg);
    else
        warning('snrEstimate:nfftAutoSelected', '%s', baseMsg);
    end

    params.nfft    = nfftBatch;
    params.nOverlap = nOverlapBatch;
end

if useParfor && params.showClips && nDet > 1 && ~params.pauseAfterPlot
    warning('snrEstimate:plotsClobbered', ...
        ['showClips=true with %d annotations and pauseAfterPlot=false: ' ...
         'plots will be overwritten without a chance to inspect them. ' ...
         'Set pauseAfterPlot=true to pause after each plot.'], nDet);
end

snrVec      = nan(nDet, 1);
sigVec      = nan(nDet, 1);
noiseVec    = nan(nDet, 1);
noiseVarVec = nan(nDet, 1);
outT0Vec    = nan(nDet, 1);
outTEndVec  = nan(nDet, 1);
outFLowVec  = nan(nDet, 1);
outFHighVec = nan(nDet, 1);
boundsRefinedVec = false(nDet, 1);

% Verbosity tiers — scale output to expected duration:
%   small  (nDet < 10)                       : silent
%   medium (10 <= nDet < 10x parThresh)      : progress counter n/N
%   large  (nDet >= 10x parallelThreshold)   : timestamps + progress bar
% verbose=true forces all output; verbose=false suppresses all output.
if params.verbose
    showTimes   = true;
    showCounter = true;
elseif nDet < 10
    showTimes   = false;
    showCounter = false;
elseif nDet < params.parallelThreshold * 10
    showTimes   = false;
    showCounter = true;
else
    showTimes   = true;
    showCounter = true;
end

if showTimes
    fprintf('SNR analysis started:  %s\n', char(datetime('now')));
    fprintf('%d annotations to process', nDet);
end

if useParfor
    if showTimes || showCounter
        fprintf(' (parallel)\n');
        fprintf('0          25          50          75         100%%\n');
        fprintf('|-----------|-----------|-----------|------------|\n');
    end

    if isempty(gcp('nocreate'))
        parpool('Processes', max(1, feature('numcores') - 1));
    end

    D        = parallel.pool.DataQueue;
    if showTimes || showCounter
        afterEach(D, @(~) fprintf('#'));
    end
    progTrig = false(nDet, 1);
    progTrig(unique(round(linspace(1, nDet, 50)))) = true;

    parfor i = 1:nDet
        [snrVec(i), sigVec(i), noiseVec(i), noiseVarVec(i), ~, ...
            outT0Vec(i), outTEndVec(i), outFLowVec(i), outFHighVec(i), boundsRefinedVec(i)] = ...
            processAnnotation(annot(i), params);                           %#ok<PFBNS>
        if progTrig(i)
            send(D, i);
        end
    end
    if showTimes || showCounter, fprintf('\n'); end

else
    if showTimes, fprintf(' (serial)\n'); end
    str = '';
    tStart = tic;
    for i = 1:nDet
        [snrVec(i), sigVec(i), noiseVec(i), noiseVarVec(i), ~, ...
            outT0Vec(i), outTEndVec(i), outFLowVec(i), outFHighVec(i), boundsRefinedVec(i)] = ...
            processAnnotation(annot(i), params);
        if showCounter && (rem(i, max(1, floor(nDet/20))) == 0 || i == nDet)
            fprintf(repmat('\b', 1, length(str)));
            str = sprintf('%d/%d (%.1f s)', i, nDet, toc(tStart));
            fprintf('%s', str);
        end
    end
    if showCounter, fprintf('\n'); end
end

if showTimes
    fprintf('SNR analysis completed: %s\n', char(datetime('now')));
end

snr         = snrVec;
signalRMSdB = 10 * log10(sigVec);
noiseRMSdB  = 10 * log10(noiseVec);
resultTable = table(snr, signalRMSdB, noiseRMSdB, noiseVarVec, ...
    'VariableNames', {'snr', 'signalRMSdB', 'noiseRMSdB', 'noiseVar'});

% When metadata is provided, add calibrated acoustic level columns.
% snrType determines the unit convention of rmsSignal/rmsNoise:
%   timeDomain:  rmsSignal in uPa^2  -> signalLevel = 10*log10(rmsSignal)
%   spectrogram: rmsSignal in uPa^2/Hz -> signalLevel = 10*log10(rmsSignal*bandwidth)
% For vector input we use the params from the first annotation as representative.
if ~isempty(params.calibration)
    if ~isempty(params.freq)
        bandwidth = diff(params.freq);
    elseif isstruct(annot) && isfield(annot(1), 'freq')
        bandwidth = diff(annot(1).freq);
    else
        bandwidth = 1;
    end
    if isempty(bandwidth) || bandwidth <= 0, bandwidth = 1; end
    % rmsSignal from all methods is total band power in uPa^2 (with calibration)
    % or WAV^2 (without). 10*log10(rmsSignal) = dB re 1 uPa directly.
    % timeDomain: mean(sigFilt^2) = mean instantaneous power in uPa^2
    % spectrogram: mean(sum(PSD)*df) = mean total band power in uPa^2
    signalBandLevel_dBuPa = signalRMSdB;
    noiseBandLevel_dBuPa  = noiseRMSdB;
    resultTable.signalBandLevel_dBuPa = signalBandLevel_dBuPa;
    resultTable.noiseBandLevel_dBuPa  = noiseBandLevel_dBuPa;
end

% Recovered/pass-through bounds, matching trimAnnotation's own output
% convention (t0, tEnd, duration, freq updated; a boolean flag column --
% trimApplied there, boundsRefined here). Present for every row/method:
% pass-through (boundsRefined=false) for methods without a bounds-
% refinement concept, or genuinely refined (boundsRefined=true) for
% momentumRidge/kalmanRidge. See processAnnotation's own comments for the
% relative-seconds-to-datenum conversion this already accounts for.
resultTable.t0            = outT0Vec;
resultTable.tEnd          = outTEndVec;
resultTable.duration      = (outTEndVec - outT0Vec) * 86400;
resultTable.freq          = [outFLowVec, outFHighVec];
resultTable.boundsRefined = boundsRefinedVec;

% ---- detection-table contract: fLow/fHigh derived from freq ------------
% freq just above is this function's own authoritative output (refined
% where boundsRefined==true, pass-through otherwise). syncFreqBounds
% derives fLow/fHigh to match rather than leaving every caller to unpack
% freq(:,1)/freq(:,2) by hand -- see syncFreqBounds.m (annotatedLibrary)
% for the shared fLow/fHigh<->freq contract this and matchbox's
% multiCaptureHistory*.m both honour.
resultTable = syncFreqBounds(resultTable, 'freq');

[rmsSignal, rmsNoise, noiseVar, fileInfo] = deal([], [], [], []);
snr = resultTable;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Single-annotation processor (called by processBatch for each annotation)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [snr, rmsSignal, rmsNoise, noiseVar, fileInfo, ...
    outT0, outTEnd, outFLow, outFHigh, boundsRefined] = processAnnotation(annot, params)

% Unwrap cell-array fields that arise when table2struct converts a
% single table row — e.g. soundFolder becomes {1x1 cell} not char.
if iscell(annot.soundFolder), annot.soundFolder = annot.soundFolder{1}; end
if iscell(annot.freq),        annot.freq        = annot.freq{1};        end
if iscell(annot.t0),          annot.t0          = annot.t0{1};          end
if iscell(annot.tEnd),        annot.tEnd        = annot.tEnd{1};        end

% channel is optional — default to 1 if missing, cell-wrapped, or not a
% valid scalar (e.g. when table2struct produces a matrix from joined tables)
if ~isfield(annot, 'channel')
    annot.channel = 1;
elseif iscell(annot.channel)
    annot.channel = annot.channel{1};
end
if ~isscalar(annot.channel) || ~isnumeric(annot.channel)
    annot.channel = 1;
end

% Convert datetime to datenum if needed (datetime preferred; datenum accepted
% for backward compatibility with annotationSNR-based workflows)
if isdatetime(annot.t0)
    annot.t0   = datenum(annot.t0);
    annot.tEnd = datenum(annot.tEnd);
end

% duration is optional — compute from t0/tEnd if missing or NaN
if ~isfield(annot, 'duration') || ~isscalar(annot.duration) || ~isfinite(annot.duration)
    annot.duration = (annot.tEnd - annot.t0) * 86400;
end

% freq is optional if params.freq is set — but must exist for annot.freq fallback
if ~isfield(annot, 'freq')
    if ~isempty(params.freq)
        annot.freq = params.freq;
    else
        error('snrEstimate:missingFreq', ...
            'annot.freq is missing and params.freq is not set.');
    end
end

if ~isempty(params.freq)
    freq = params.freq;
else
    freq = annot.freq;
end

% Resolve nfft and nOverlap.
% Use params.nfft/nOverlap if explicitly set (reproducibility: the exact
% values used are recorded in the output).  Otherwise derive from nSlices.
overlap = 0.75;

%--------------------------------------------------------------------------
% Load signal audio
%--------------------------------------------------------------------------

% wavFolderInfo prints a message and returns with no output assigned
% when the folder does not exist or contains no WAV files. Catch both
% the unassigned-output error and the empty-struct case.
try
    soundFolder = wavFolderInfo(annot.soundFolder, '', false, false);
catch
    soundFolder = [];
end
if isempty(soundFolder)
    [snr, rmsSignal, rmsNoise, noiseVar, fileInfo] = deal(nan, nan, nan, nan, []);
    [outT0, outTEnd, outFLow, outFHigh, boundsRefined] = deal(annot.t0, annot.tEnd, freq(1), freq(2), false);
    return
end

nativeRate  = soundFolder(1).sampleRate;
targetRate  = nativeRate;
if ~isempty(params.resampleRate)
    targetRate = params.resampleRate;
end

[annot.audio, ~, annot.fileInfo] = getAudioFromFiles( ...
    soundFolder, annot.t0, annot.tEnd, newRate=targetRate);

fileInfo = annot.fileInfo;
if isempty(annot.fileInfo) || isempty(annot.audio)
    [snr, rmsSignal, rmsNoise, noiseVar, fileInfo] = deal(nan, nan, nan, nan, []);
    [outT0, outTEnd, outFLow, outFHigh, boundsRefined] = deal(annot.t0, annot.tEnd, freq(1), freq(2), false);
    return
end

sampleRate = annot.fileInfo(1).sampleRate;

% Only compute spectrogram parameters for methods that need them
needsSpectrogram = ~any(strcmpi(params.snrType, {'timeDomain'}));
% Note: 'ridge' uses spectrogram params (nfft, nOverlap) computed below
if needsSpectrogram
    if ~isempty(params.nfft)
        nfft = params.nfft;
    else
        nfft = 2^nextpow2(floor(annot.duration / params.nSlices / overlap * sampleRate));
    end
    if ~isempty(params.nOverlap)
        nOverlap = params.nOverlap;
    else
        nOverlap = floor(nfft * overlap);
    end
    % Store resolved values back so they are available for output/logging.
    params.nfft    = nfft;
    params.nOverlap = nOverlap;
    if annot.duration * sampleRate < nfft
        [snr, rmsSignal, rmsNoise, noiseVar] = deal(nan, nan, nan, nan);
        [outT0, outTEnd, outFLow, outFHigh, boundsRefined] = deal(annot.t0, annot.tEnd, freq(1), freq(2), false);
        return
    end
else
    nfft     = [];
    nOverlap = [];
end

%--------------------------------------------------------------------------
% Build noise window
%--------------------------------------------------------------------------

[noise, excludeTimes] = buildNoiseWindow(annot, params);

[noise.audio, ~, ~] = getAudioFromFiles(soundFolder, ...
    noise.t0, noise.tEnd, exclusions=excludeTimes, channel=noise.channel, ...
    newRate=targetRate);

if needsSpectrogram && size(noise.audio, 1) < nfft
    [snr, rmsSignal, rmsNoise, noiseVar] = deal(nan, nan, nan, nan);
    [outT0, outTEnd, outFLow, outFHigh, boundsRefined] = deal(annot.t0, annot.tEnd, freq(1), freq(2), false);
    return
end

%--------------------------------------------------------------------------
% Optional click removal
%--------------------------------------------------------------------------

if ~isempty(params.removeClicks)
    annot.audio = removeClicks(annot.audio, ...
        params.removeClicks.threshold, params.removeClicks.power);
    noise.audio = removeClicks(noise.audio, ...
        params.removeClicks.threshold, params.removeClicks.power);
end

%--------------------------------------------------------------------------
% Estimate signal and noise power
%--------------------------------------------------------------------------

[rmsSignal, rmsNoise, noiseVar, methodData] = dispatchSnrMethod( ...
    annot.audio, noise.audio, nfft, nOverlap, sampleRate, freq, ...
    params.calibration, params.snrType, params.ridgeParams);

%--------------------------------------------------------------------------
% Recovered bounds (momentumRidge/kalmanRidge only) -- same convention as
% trimAnnotation's output shape (t0/tEnd/freq updated, a boolean flag
% column), so downstream tools that already know how to consume
% trimAnnotation's output can consume this the same way. Methods without
% a bounds-refinement concept (spectrogram, ridge, etc.), and dropout
% cases with no fallback (methodData.t0 is NaN), pass the ORIGINAL
% annotation bounds through unchanged rather than propagating NaN --
% qcPageDetections-style box-drawing needs a real box either way.
if isfield(methodData, 't0') && isfinite(methodData.t0) && ...
   isfield(methodData, 'tEnd') && isfinite(methodData.tEnd) && ...
   isfield(methodData, 'fLow') && isfinite(methodData.fLow) && ...
   isfield(methodData, 'fHigh') && isfinite(methodData.fHigh)
    % methodData.t0/tEnd are SECONDS relative to the start of sigAudio
    % (i.e. relative to annot.t0), NOT absolute datenums -- see
    % snrMomentumRidge.m's own docstring. fLow/fHigh are already
    % absolute Hz, no conversion needed.
    outT0    = annot.t0 + methodData.t0   / 86400;
    outTEnd  = annot.t0 + methodData.tEnd / 86400;
    outFLow  = methodData.fLow;
    outFHigh = methodData.fHigh;
    boundsRefined = true;
else
    outT0 = annot.t0;
    outTEnd = annot.tEnd;
    outFLow = freq(1);
    outFHigh = freq(2);
    boundsRefined = false;
end

%--------------------------------------------------------------------------
% Compute SNR
%--------------------------------------------------------------------------

if params.useLurton
    % Lurton (2010, eq. 6.26): SNR as a function of the difference between
    % signal and noise power relative to the variance of the noise.
    % abs() handles cases where rmsSignal < rmsNoise.
    snr = 10 * log10(abs((rmsSignal - rmsNoise).^2 / noiseVar));
else
    % Simple power ratio (default): intuitive and widely expected.
    snr = 10 * log10(rmsSignal / rmsNoise);
end

annot.rmsLevel = 10 * log10(rmsSignal);
noise.rmsLevel = 10 * log10(rmsNoise);

%--------------------------------------------------------------------------
% Optional: plot spectrogram with signal/noise annotation
%--------------------------------------------------------------------------

if params.showClips
    levelUnit = 'dBFS';
    if ~isempty(params.calibration), levelUnit = 'dB re 1µPa'; end

    % Gather all method data into one struct for resolveDisplayType
    % methodData is already populated by the method function

    displayType = resolveDisplayType(params, params.snrType, methodData);

    % Build plotParams once — provides pre/post/yLims for all display types,
    % not just the spectrogram case.
    plotParams = buildPlotParams(params, annot, sampleRate, freq, nfft);

    switch displayType
        case 'spectrogram'
            plotParams.snrType = params.snrType;
            if isfield(methodData,'ridgeFreqSmooth') && ~isempty(methodData.ridgeFreqSmooth)
                plotParams.ridgeFreq = methodData.ridgeFreqSmooth;  % smoothed = default
            elseif isfield(methodData,'ridgeFreq') && ~isempty(methodData.ridgeFreq)
                plotParams.ridgeFreq = methodData.ridgeFreq; end
            if params.useLurton,       plotParams.noiseVar        = noiseVar;        end
            if isfield(methodData,'q85thresh') && ~isempty(methodData.q85thresh)
                plotParams.quantileThresh = methodData.q85thresh; end
            if isfield(methodData,'psdCells') && ~isempty(methodData.psdCells)
                plotParams.psdCells = methodData.psdCells; end
            if ~isempty(excludeTimes), plotParams.excludeTimes    = excludeTimes;    end
            if ~isempty(params.removeClicks)
                plotParams.removeClicks = params.removeClicks;
            end
            if strcmpi(params.snrType, 'nist') && isfield(methodData, 'binCentres')
                plotParams.nistThresh = [rmsNoise / diff(freq), rmsSignal / diff(freq)];
            end
            spectroAnnotationAndNoise(annot, noise, soundFolder, plotParams, snr, ...
                params.calibration);

        case 'timeSeries'
            sigFilt = [];
            if isfield(methodData, 'sigFilt'), sigFilt = methodData.sigFilt; end
            if ~isempty(sigFilt)
                % timeDomain method: per-sample FIR-filtered power
                clipT0    = noise.t0 - plotParams.pre  / 86400;
                clipTEnd  = max([annot.tEnd, noise.tEnd]) + plotParams.post / 86400;
                clipAudio = getAudioFromFiles(soundFolder, clipT0, clipTEnd, ...
                    channel=annot.channel, newRate=sampleRate);
                plotBandSamplePower(clipAudio, clipT0, annot, noise, ...
                    freq, sampleRate, rmsSignal, rmsNoise, noiseVar);
            else
                % All other methods: per-slice band power time series
                plotBandSlicePower(methodData.sigSlicePowers, ...
                    methodData.noiseSlicePowers, annot, noise, snr, levelUnit);
            end

        case 'histogram'
            switch lower(params.snrType)
                case 'nist'
                    plotHistogramSNR(methodData, snr, ...
                        annot.rmsLevel, noise.rmsLevel, levelUnit);
                case 'quantiles'
                    if isfield(methodData,'psdCells')
                        plotQuantilesHistogram(methodData.psdCells, methodData.q85thresh, snr, ...
                            annot.rmsLevel, noise.rmsLevel, levelUnit);
                    end
                otherwise
                    % All other methods: unified slice-power histogram
                    plotBandHistogram(methodData.sigSlicePowers, ...
                        methodData.noiseSlicePowers, snr, ...
                        rmsSignal, rmsNoise, noiseVar, levelUnit, params.useLurton);
            end
    end

    if params.pauseAfterPlot
        pause;
    end
end

end % processAnnotation

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local helpers
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



function [noise, excludeTimes] = buildNoiseWindow(annot, params)

noise        = annot;
excludeTimes = [];

% Resolve noise window duration. params.noiseDuration_s sets it explicitly.
% Legacy named cases ('25sBefore', '30sBeforeAndAfter') set it implicitly
% and are mapped to their base strategy. Default: match annotation duration.
noiseDur_s       = params.noiseDuration_s;
noisePlacement   = params.noiseLocation;

switch noisePlacement
    case '25sBefore'
        if isempty(noiseDur_s), noiseDur_s = 25; end
        noisePlacement = 'before';
    case '30sBeforeAndAfter'
        if isempty(noiseDur_s), noiseDur_s = 30; end
        noisePlacement = 'beforeAndAfter';
end

if isempty(noiseDur_s)
    noiseDur_s = annot.duration;
end

switch noisePlacement
    case 'before'
        noise.tEnd = annot.t0   - params.noiseDelay / 86400;
        noise.t0   = noise.tEnd - noiseDur_s        / 86400;

    case 'randomBeforeAndAfter'
        randDelay  = rand * params.noiseDelay;
        noise.t0   = annot.t0   - (0.5 * noiseDur_s + randDelay) / 86400;
        noise.tEnd = annot.tEnd + (0.5 * noiseDur_s + randDelay) / 86400;
        excludeTimes = [annot.t0 annot.tEnd] + randDelay * ([-1 1] / 86400);

    otherwise % 'beforeAndAfter' (default)
        noise.t0   = annot.t0   - (0.5 * noiseDur_s + params.noiseDelay) / 86400;
        noise.tEnd = annot.tEnd + (0.5 * noiseDur_s + params.noiseDelay) / 86400;
        excludeTimes = [annot.t0 annot.tEnd] + params.noiseDelay * ([-1 1] / 86400);
end

end

% -------------------------------------------------------------------------

function plotParams = buildPlotParams(params, annot, sampleRate, freq, computedNfft)
% Build display parameters for spectroAnnotationAndNoise.
%
% win and overlap are ALWAYS derived from computedNfft so the displayed
% spectrogram uses the same window as the SNR computation.  Any win/overlap
% in params.plotParams are silently ignored — allowing them would produce
% a display that misrepresents the measurement.
%
% The caller may supply params.plotParams to control display-only fields:
%   .yLims   [loHz hiHz]  frequency axis range
%   .pre     seconds      clip buffer before noise window
%   .post    seconds      clip buffer after signal window

overlapPercent = 0.75;
if nargin >= 5 && ~isempty(computedNfft)
    win = computedNfft;
else
    win = floor(sampleRate / 4);
end

% Start with defaults, then let caller override display-only fields.
nyquist = sampleRate / 2;
yLo = max(0,       freq(1) - 0.5 * diff(freq));
yHi = min(nyquist, freq(2) + 0.5 * diff(freq));

plotParams.pre    = 1;
plotParams.post   = 1;
plotParams.yLims  = [yLo yHi];
plotParams.win    = win;
plotParams.overlap = floor(win * overlapPercent);
plotParams.freq   = annot.freq;

% Apply user display overrides (yLims, pre, post only).
if isfield(params, 'plotParams') && ~isempty(params.plotParams)
    sp = params.plotParams;
    if isfield(sp, 'yLims'), plotParams.yLims = sp.yLims; end
    if isfield(sp, 'pre'),   plotParams.pre   = sp.pre;   end
    if isfield(sp, 'post'),  plotParams.post  = sp.post;  end
end

end

