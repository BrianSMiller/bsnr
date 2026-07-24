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
% one for a downstream CDE pipeline. So the DEFAULT is to return NaN on
% dropout -- no guessing unless you explicitly ask for one. Set
% params.fallbackMode to opt in (see below), and check
% methodData.dropoutTriggered either way so a fallback result never gets
% silently mixed in with genuine detections.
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
%                 .fallbackMode      What to do on dropout (no detection).
%                                    Default '' (OFF -- return NaN, no
%                                    guessing). Set to the name of ANY
%                                    other snrType (e.g. 'spectrogram',
%                                    'momentumRidge', 'ridge') to fall back
%                                    to that method's result instead,
%                                    dispatched through the SAME method
%                                    table snrEstimateImpl itself uses
%                                    (dispatchSnrMethod.m) -- not a bespoke
%                                    reimplementation, and with that
%                                    method's own default parameters (kept
%                                    simple; no separate fallback-specific
%                                    parameter set). 'spectrogram' is a
%                                    reasonable choice: it assumes the
%                                    whole window is the call, the same
%                                    assumption a fixed-box detector like
%                                    Koogu already made, so falling back to
%                                    it is "no refinement" rather than a
%                                    wrong one.
%
% OUTPUTS
%   rmsSignal   Mean power at the tracked ridge (linear), over the
%               retained run (see methodData.retainedMask) -- or, on
%               dropout with a fallbackMode set, whatever that method
%               reports; NaN if fallbackMode is left off (default).
%   rmsNoise    Mean off-ridge noise power from noiseAudio (linear),
%               same convention as snrRidge/snrMomentumRidge
%   noiseVar    Variance of off-ridge noise power across noiseAudio slices
%   methodData  Struct with fields:
%                 .method            'kalmanRidge'
%                 .ridgeFreq         Tracked frequency per slice (Hz),
%                                    NaN where inferred ABSENT
%                 .presentMask       RAW tracker output (diagnostic only)
%                 .retainedMask      frames actually used for rmsSignal
%                 .t0, .tEnd, .fLow, .fHigh   Bounds (whole-window/whole-
%                                    band bounds if a fallback method has
%                                    no bounds concept of its own, e.g.
%                                    'spectrogram')
%                 .logLik            Kalman tracker's accumulated
%                                    log-likelihood (meaningful even on
%                                    dropout -- more negative = more
%                                    confidently "no call here")
%                 .dropoutTriggered  true if viterbiKalmanPresenceTrack
%                                    found no PRESENT run at all -- COUNT
%                                    /AUDIT this in the CDE pipeline rather
%                                    than treating it as a normal detection
%                 .fallbackMode      which fallback was used (only
%                                    meaningful if dropoutTriggered)
%                 .fallbackMethodData  the fallback method's own
%                                    methodData, present only when a
%                                    fallback actually fired
%                 .sliceSnrdB, .sigSlicePowers, .noiseSlicePowers,
%                 .paramsUsed        as in snrMomentumRidge
%
% See also viterbiKalmanPresenceTrack, snrMomentumRidge, dispatchSnrMethod,
% snrEstimate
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
    params.fallbackMode = '';   % off by default -- opt in explicitly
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
    'meanAbsentDuration_frames', params.meanAbsentDuration_frames, ...
    'noiseS', noisePsd, 'noiseF', sF);   % noisePsd shares sF's axis (same nfft/sampleRate) --
                                          % a genuinely separate recording, not this window itself,
                                          % so it can't be contaminated by a high-duty-cycle call.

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
    %% Dropout: no PRESENT run found at all. params.fallbackMode is OFF
    % ('') by default -- dropout is a real, calibrated "no call here"
    % signal (see sweep_snrBreakdown.m), and NaN is preferable to a
    % confident guess unless the caller explicitly opts into a fallback.
    retainedMask = false(1, nSlices);
    sigSlicePowers = nan(nSlices, 1);

    if isempty(params.fallbackMode)
        rmsSignal = nan;

    else
        % Generic fallback: params.fallbackMode names any OTHER snrType
        % (e.g. 'spectrogram', 'momentumRidge', 'ridge'), dispatched
        % through the SAME method table snrEstimateImpl itself uses --
        % not a bespoke reimplementation. Default params for that method
        % (empty ridgeParams) -- keep it simple, no separate
        % fallback-specific parameter set to maintain.
        [rmsSignal, ~, ~, fallbackMethodData] = dispatchSnrMethod( ...
            sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, ...
            metadata, params.fallbackMode, struct());

        % Not every method's methodData carries t0/tEnd/fLow/fHigh (e.g.
        % 'spectrogram' doesn't produce bounds at all, by design -- it
        % assumes the whole window). Fall back to whole-window/whole-band
        % bounds in that case, which is the correct read for those methods.
        if isfield(fallbackMethodData, 't0')
            bounds.t0 = fallbackMethodData.t0;
            bounds.tEnd = fallbackMethodData.tEnd;
            bounds.fLow = fallbackMethodData.fLow;
            bounds.fHigh = fallbackMethodData.fHigh;
        else
            bounds.t0 = sT(1);
            bounds.tEnd = sT(end);
            bounds.fLow = freq(1);
            bounds.fHigh = freq(2);
        end
        if isfield(fallbackMethodData, 'sigSlicePowers')
            sigSlicePowers = fallbackMethodData.sigSlicePowers;
        end
        if isfield(fallbackMethodData, 'retainedMask')
            retainedMask = fallbackMethodData.retainedMask;
        else
            retainedMask = true(1, nSlices);   % whole-window methods: everything "retained"
        end
        if isfield(fallbackMethodData, 'ridgeFreq')
            ridgeFreq = fallbackMethodData.ridgeFreq;
        end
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
    if isempty(params.fallbackMode)
        warning('snrKalmanRidge:dropout', ...
            ['No call detected at trackable confidence (logLik=%.2g) -- returning NaN. ' ...
            'Count/audit this in the CDE pipeline. Set params.ridgeParams.fallbackMode to ' ...
            'another snrType (e.g. ''spectrogram'') to get a value instead of NaN.'], logLik);
    else
        warning('snrKalmanRidge:dropout', ...
            ['No call detected at trackable confidence (logLik=%.2g) -- falling back ' ...
            'to fallbackMode=''%s''. Count/audit this in the CDE pipeline rather than ' ...
            'treating it as a normal detection.'], logLik, params.fallbackMode);
    end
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
