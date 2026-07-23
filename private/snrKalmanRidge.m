function [rmsSignal, rmsNoise, noiseVar, methodData] = snrKalmanRidge( ...
    sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, metadata, params)
% Estimate signal and noise power using viterbiKalmanPresenceTrack, a
% genuine 2-state switching-Kalman-filter presence/absence ridge tracker.
%
% RECOMMENDED METHOD for loose-bounds refinement (2026-07-23), replacing
% snrMomentumRidge (the grid-Viterbi momentum tracker) as the primary
% choice. Both were built to solve the same problem -- recovering tight
% bounds from a LOOSE detection window (e.g. Koogu's fixed-band,
% fixed-duration output) without requiring trimAnnotation as a
% prerequisite -- but sweep_leakageParams.m showed the grid-Viterbi
% tracker's noise/high-SNR separation could not be fixed by any of
% globalReferencePercentile, onsetCost_dB/offsetCost_dB, or STFT overlap:
% every lever moved both conditions together rather than discriminating
% between them, the signature of a structural gap (a sustained constant-
% velocity path costs nothing regardless of whether real emission backs
% it -- see viterbiRidgeTrackWithPresence.m's own notes). This method's
% likelihood-ratio-based emission (extreme-value corrected for
% peak-of-nBins selection bias -- see viterbiKalmanPresenceTrack.m)
% resolved that on the same synthetic fixtures: sweep_snrBreakdown.m
% (N=15 draws/level) showed clean, near-perfect bound recovery down to
% about -4dB broadband SNR, degrading through -8/-6dB, and going mostly
% silent (not wrong -- silent) below about -10dB, versus the grid
% tracker's mediocre-but-nonzero accuracy across its ENTIRE tested range
% (never reaching this method's precision even at +8dB).
%
% NOT YET validated against real Bm-D/Koogu-output audio -- everything
% above is from synthetic chirp-in-noise fixtures with known ground
% truth. Real ocean noise has more structure/colour than idealised
% Gaussian noise (per snrMomentumRidge.m's own notes on why its
% accelPenalty needed real-data retuning); this method's parameters
% (globalReferencePercentile, processNoiseVel_bins2,
% meanPresentDuration_frames, meanAbsentDuration_frames) have not been
% retuned against anything but synthetic fixtures either.
%
% DROPOUT HANDLING: viterbiKalmanPresenceTrack sometimes correctly
% declares NO detectable call at very low SNR (dropout) rather than
% guessing -- sweep_snrBreakdown.m confirms this is real, calibrated
% behaviour (dropout rate climbs sharply below about -8dB, not a random
% failure), and a silent/NaN result is preferable to a confidently wrong
% one for a downstream CDE pipeline. But an automated pipeline still
% needs SOME bounds/SNR value to keep running, so on dropout this
% function falls back per params.fallbackMode (see below) rather than
% ever returning NaN bounds itself, and flags the fallback in methodData
% so it can be counted/audited downstream, not silently mixed in with
% genuine detections.
%
% INPUTS
%   sigAudio    Signal audio samples (column vector) -- may be a LOOSE
%               window (e.g. original detection bounds plus padding)
%   noiseAudio  Noise audio samples (column vector), same convention as
%               snrRidge/snrMomentumRidge
%   nfft        FFT length (samples)
%   nOverlap    Window overlap (samples)
%   sampleRate  Sample rate in Hz
%   freq        [lowHz highHz] search band -- should be the LOOSE band
%               (e.g. Koogu's bandwidth_clip)
%   metadata    Calibration metadata struct, or [] for no calibration
%   params      Optional struct of method-specific parameters:
%                 .globalReferencePercentile  see viterbiKalmanPresenceTrack
%                                    (default 75)
%                 .processNoiseVel_bins2      see viterbiKalmanPresenceTrack
%                                    (default 0.05)
%                 .measNoiseFreq_bins2        see viterbiKalmanPresenceTrack
%                                    (default 1)
%                 .meanPresentDuration_frames see viterbiKalmanPresenceTrack
%                                    (default 20)
%                 .meanAbsentDuration_frames  see viterbiKalmanPresenceTrack
%                                    (default 5)
%                 .fallbackMode      What to do on dropout (no detection):
%                                    'looseBounds' (default) -- treat the
%                                       WHOLE window as the call (same
%                                       convention as Koogu's own
%                                       fixed-box assumption, i.e. no
%                                       refinement rather than a wrong
%                                       one), reusing the per-frame peak
%                                       power the Kalman tracker already
%                                       computed for every frame
%                                       regardless of its presence
%                                       decision (no extra work).
%                                     'gridViterbi' -- chain to
%                                       snrMomentumRidge's tracker as a
%                                       second attempt, accepting its
%                                       (typically looser, but nonzero-
%                                       across-the-whole-tested-range)
%                                       bounds instead of NaN. Its own
%                                       params can be set via
%                                       .gridViterbiParams (same fields
%                                       as ridgeParams for 'momentumRidge').
%                                     'nan' -- return NaN bounds/rmsSignal
%                                       as-is, no fallback. Only use this
%                                       if the calling pipeline explicitly
%                                       handles NaN itself.
%
% OUTPUTS
%   rmsSignal   Mean power at the tracked ridge (linear), over the
%               retained run (see methodData.retainedMask) -- or, on
%               dropout with fallbackMode='looseBounds', mean peak power
%               across the WHOLE window (every frame counted).
%   rmsNoise    Mean off-ridge noise power from noiseAudio (linear),
%               same convention as snrRidge/snrMomentumRidge
%   noiseVar    Variance of off-ridge noise power across noiseAudio slices
%   methodData  Struct with fields:
%                 .method            'kalmanRidge'
%                 .ridgeFreq         Tracked frequency per slice (Hz),
%                                    NaN where inferred ABSENT
%                 .presentMask       RAW tracker output (diagnostic only)
%                 .retainedMask      frames actually used for rmsSignal
%                 .t0, .tEnd, .fLow, .fHigh   Bounds (whole-window bounds
%                                    if fallbackMode='looseBounds' triggered)
%                 .logLik            Kalman tracker's accumulated
%                                    log-likelihood (NaN if fallback used
%                                    a different tracker)
%                 .dropoutTriggered  true if viterbiKalmanPresenceTrack
%                                    found no PRESENT run at all -- COUNT
%                                    /AUDIT this in the CDE pipeline rather
%                                    than treating it as a normal detection
%                 .fallbackMode      which fallback was used (only
%                                    meaningful if dropoutTriggered)
%                 .fallbackMethodData  snrMomentumRidge's own methodData,
%                                    present only when
%                                    fallbackMode='gridViterbi' was
%                                    actually used
%                 .sliceSnrdB, .sigSlicePowers, .noiseSlicePowers,
%                 .paramsUsed        as in snrMomentumRidge
%
% See also viterbiKalmanPresenceTrack, snrMomentumRidge, snrEstimate
%
% B. Miller, AAD, 2026, drafted with Claude

if nargin < 8 || isempty(params)
    params = struct();
end
if ~isfield(params, 'globalReferencePercentile') || isempty(params.globalReferencePercentile)
    params.globalReferencePercentile = 75;
end
if ~isfield(params, 'processNoiseVel_bins2') || isempty(params.processNoiseVel_bins2)
    params.processNoiseVel_bins2 = 0.05;
end
if ~isfield(params, 'measNoiseFreq_bins2') || isempty(params.measNoiseFreq_bins2)
    params.measNoiseFreq_bins2 = 1;
end
if ~isfield(params, 'meanPresentDuration_frames') || isempty(params.meanPresentDuration_frames)
    params.meanPresentDuration_frames = 20;
end
if ~isfield(params, 'meanAbsentDuration_frames') || isempty(params.meanAbsentDuration_frames)
    params.meanAbsentDuration_frames = 5;
end
if ~isfield(params, 'fallbackMode') || isempty(params.fallbackMode)
    params.fallbackMode = 'looseBounds';
end
if ~isfield(params, 'gridViterbiParams') || isempty(params.gridViterbiParams)
    params.gridViterbiParams = struct();
end

[sigPsd,   sF, sT] = computeSpectrogram(sigAudio,   nfft, nOverlap, sampleRate);
[noisePsd, ~,  ~ ] = computeSpectrogram(noiseAudio,  nfft, nOverlap, sampleRate);

if ~isempty(metadata)
    sigPsd   = applyCalibration(sigPsd,   sF, sT, metadata);
    noisePsd = applyCalibration(noisePsd, sF, sT, metadata);
end

fIx = sF >= freq(1) & sF <= freq(2);
if sum(fIx) < 3
    warning('snrKalmanRidge:bandTooNarrow', ...
        'Fewer than 3 FFT bins in [%.1f %.1f] Hz -- cannot track ridge.', ...
        freq(1), freq(2));
    [rmsSignal, rmsNoise, noiseVar] = deal(nan, nan, nan);
    methodData = emptyKalmanRidgeData();
    return
end

[ridgeFreq, presentMask, logLik] = viterbiKalmanPresenceTrack( ...
    sigPsd, sF, freq, ...
    'globalReferencePercentile', params.globalReferencePercentile, ...
    'processNoiseVel_bins2', params.processNoiseVel_bins2, ...
    'measNoiseFreq_bins2', params.measNoiseFreq_bins2, ...
    'meanPresentDuration_frames', params.meanPresentDuration_frames, ...
    'meanAbsentDuration_frames', params.meanAbsentDuration_frames);

bounds = deriveBoundsFromPresenceTrack(sT, ridgeFreq, presentMask);

nSlices = numel(sT);
sigBand = sigPsd(fIx, :);
fBand   = sF(fIx);

noiseBand = noisePsd(fIx, :);
noiseSlicePowers = mean(noiseBand, 1)';  % nNoiseSlices x 1
rmsNoise = mean(noiseSlicePowers, 'omitnan');
noiseVar = var(noiseSlicePowers, 'omitnan');

dropoutTriggered = isnan(bounds.t0);
fallbackMethodData = [];

if ~dropoutTriggered
    %% Normal case: retained run, exactly as snrMomentumRidge's own bug fix
    retainedMask = presentMask & sT >= bounds.t0 & sT <= bounds.tEnd;
    sigSlicePowers = nan(nSlices, 1);
    for t = find(retainedMask)
        [~, rb] = min(abs(fBand - ridgeFreq(t)));
        sigSlicePowers(t) = sigBand(rb, t);
    end
    rmsSignal = mean(sigSlicePowers, 'omitnan');

else
    %% Dropout: no PRESENT run found at all. Never return NaN bounds --
    % fall back per params.fallbackMode so automation keeps running, and
    % flag it clearly for downstream counting/audit.
    retainedMask = false(1, nSlices);
    sigSlicePowers = nan(nSlices, 1);

    switch params.fallbackMode
        case 'looseBounds'
            % Treat the WHOLE window as the call -- no refinement, same
            % assumption Koogu's own fixed box already made. Reuses the
            % per-frame peak power the Kalman tracker computed for every
            % frame regardless of its presence decision (no extra work).
            [peakPower, peakBinIdx] = max(sigBand, [], 1);
            sigSlicePowers = peakPower(:);
            rmsSignal = mean(sigSlicePowers, 'omitnan');
            bounds.t0 = sT(1);
            bounds.tEnd = sT(end);
            bounds.fLow = min(fBand(peakBinIdx));
            bounds.fHigh = max(fBand(peakBinIdx));
            ridgeFreq = fBand(peakBinIdx);   % report for diagnostic/plotting continuity
            retainedMask = true(1, nSlices);

        case 'gridViterbi'
            [rmsSignal, ~, ~, fallbackMethodData] = snrMomentumRidge( ...
                sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, metadata, ...
                params.gridViterbiParams);
            bounds.t0 = fallbackMethodData.t0;
            bounds.tEnd = fallbackMethodData.tEnd;
            bounds.fLow = fallbackMethodData.fLow;
            bounds.fHigh = fallbackMethodData.fHigh;
            sigSlicePowers = fallbackMethodData.sigSlicePowers;
            retainedMask = fallbackMethodData.retainedMask;
            ridgeFreq = fallbackMethodData.ridgeFreq;

        case 'nan'
            rmsSignal = nan;

        otherwise
            error('snrKalmanRidge:badFallbackMode', ...
                'Unknown fallbackMode ''%s'' -- expected ''looseBounds'', ''gridViterbi'', or ''nan''.', ...
                params.fallbackMode);
    end
end

methodData.method             = 'kalmanRidge';
methodData.ridgeFreq          = ridgeFreq;
methodData.presentMask        = presentMask;   % RAW Kalman tracker output, unrestricted
methodData.retainedMask       = retainedMask;
methodData.t0                 = bounds.t0;
methodData.tEnd               = bounds.tEnd;
methodData.fLow               = bounds.fLow;
methodData.fHigh              = bounds.fHigh;
methodData.logLik             = logLik;
methodData.dropoutTriggered   = dropoutTriggered;
methodData.fallbackMode       = params.fallbackMode;
methodData.fallbackMethodData = fallbackMethodData;
methodData.sliceSnrdB         = 10 * log10(sigSlicePowers ./ rmsNoise);
methodData.sigSlicePowers     = sigSlicePowers;
methodData.noiseSlicePowers   = noiseSlicePowers;
methodData.paramsUsed         = params;

if dropoutTriggered
    warning('snrKalmanRidge:dropout', ...
        ['No call detected at trackable confidence (logLik=%.2g) -- falling back ' ...
        'to fallbackMode=''%s''. Count/audit this in the CDE pipeline rather than ' ...
        'treating it as a normal detection.'], logLik, params.fallbackMode);
end

end

function md = emptyKalmanRidgeData()
md.method             = 'kalmanRidge';
md.ridgeFreq          = nan(1);
md.presentMask        = false(1);
md.retainedMask       = false(1);
md.t0                 = nan;
md.tEnd               = nan;
md.fLow               = nan;
md.fHigh              = nan;
md.logLik             = nan;
md.dropoutTriggered   = true;
md.fallbackMode       = '';
md.fallbackMethodData = [];
md.sliceSnrdB         = nan(1);
md.sigSlicePowers     = [];
md.noiseSlicePowers   = [];
md.paramsUsed         = struct();
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local helper (identical convention to snrRidge.m/snrMomentumRidge.m)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [psd, sF, sT] = computeSpectrogram(x, window, nOverlap, sampleRate)

if length(x) < window
    window   = length(x);
    nOverlap = 0;
end
x = x - mean(x);

try
    [~, sF, sT, psd] = spectrogram(x, window, nOverlap, window, sampleRate);
catch
    psd = nan; sF = nan; sT = nan;
end

end
