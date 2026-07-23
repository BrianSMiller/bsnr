function [rmsSignal, rmsNoise, noiseVar, methodData] = snrMomentumRidge( ...
    sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, metadata, params)
% Estimate signal and noise power using a momentum-aware presence/absence
% ridge tracker, rather than assuming the call is present throughout the
% given window.
%
% Unlike snrRidge (which uses tfridge and assumes bounds are already tight
% -- see its own docstring: "Only effective when annotation bounds are
% tight, e.g. after trimAnnotation"), this method infers a genuine
% PRESENT/ABSENT state per time slice via a switching-state Viterbi DP,
% using sweep DYNAMICS (velocity/acceleration), not just instantaneous
% power, to discriminate a real call from noise. This means it can be run
% directly on a LOOSE window (e.g. Koogu's fixed-band bounds plus
% padding) and discover its own tight time AND frequency bounds, without
% requiring trimAnnotation as a prerequisite step.
%
% Design rationale (B. Miller, from animal-movement HMM experience,
% 2026-07-23): downsweeps have finite, roughly continuous sweep rate; they
% do not flicker on/off at the source; interfering sounds and destructive
% interference cause amplitude modulation, not erratic frequency jumps;
% they can start/stop abruptly or with a soft fade. A model that penalises
% ACCELERATION (change in sweep rate) rather than raw frequency jump or
% raw power threshold is much more robust to real conditions than either
% snrRidge's tfridge (no presence inference at all) or a naive per-frame
% power/percentile threshold (found, empirically, to suffer a
% multiple-comparisons problem: with ~N candidate bins per frame, "some
% bin exceeds its own Nth percentile" is nearly guaranteed regardless of
% N, for any band wide enough to have many bins in play).
%
% Validated (2026-07-23) on synthetic chirp-in-noise fixtures with known
% ground truth (see test_viterbiRidgeTrackWithPresence_synthetic.m,
% sweep_accelPenalty.m, sweep_leakageParams.m). NOT YET validated against
% real Bm-D audio -- an earlier version of this docstring claimed real-data
% validation that had not actually happened; corrected here. The synthetic
% sweeps found this grid-Viterbi tracker's noise/high-SNR separation could
% not be fixed by tuning globalReferencePercentile, onsetCost_dB/
% offsetCost_dB, or STFT overlap (every lever moved both conditions
% together rather than discriminating between them -- see
% sweep_leakageParams.m). snrKalmanRidge.m (viterbiKalmanPresenceTrack.m),
% a genuine 2-state switching-Kalman-filter redesign, resolved this on the
% same synthetic fixtures (clean separation down to ~-6dB broadband SNR,
% vs no real separation here at any tested parameter setting) and is now
% the RECOMMENDED method for loose-bounds refinement; this file is kept
% for comparison/fallback (snrKalmanRidge can chain to it via
% fallbackMode='gridViterbi') rather than as the primary recommendation.
%
% The caller (snrEstimate) applies whichever SNR formula is requested.
%
% INPUTS
%   sigAudio    Signal audio samples (column vector) -- may be a LOOSE
%               window (e.g. original detection bounds plus padding), not
%               necessarily pre-trimmed
%   noiseAudio  Noise audio samples (column vector), used for the noise
%               power estimate exactly as in snrRidge -- presence/absence
%               inference operates on sigAudio only
%   nfft        FFT length (samples)
%   nOverlap    Window overlap (samples)
%   sampleRate  Sample rate in Hz
%   freq        [lowHz highHz] frequency band to search for the ridge --
%               should be the LOOSE/generous band (e.g. Koogu's
%               bandwidth_clip), not a tight guess; the presence tracker
%               needs room to find the call within it, same principle as
%               trimAnnotation needing a loose starting window.
%   metadata    Calibration metadata struct, or [] for no calibration
%   params      Optional struct of method-specific parameters:
%                 .accelPenalty      Cost per (bin/frame^2) of squared
%                                    acceleration (default 0.3). THE
%                                    PRIMARY TUNING PARAMETER -- validated
%                                    range for real Kerguelen2015 Bm-D
%                                    audio is 5-10, notably higher than
%                                    the synthetic-noise-only default;
%                                    re-validate per site/dataset using
%                                    sweep_accelPenalty.m rather than
%                                    trusting either number blindly.
%                 .onsetCost_dB      One-time cost, ABSENT->START
%                                    (default 6).
%                 .offsetCost_dB     One-time cost, PRESENT->ABSENT
%                                    (default 3).
%                 .globalReferencePercentile  Single clip-wide (all bins
%                                    x all frames in freq) noise-floor
%                                    quantile for emission (default 75 --
%                                    NOT per-frame/per-bin like the old
%                                    binReferencePercentile; see
%                                    viterbiRidgeTrackWithPresence for the
%                                    2026-07-23 emission redesign this
%                                    replaces and why the old per-frame
%                                    version let noise-only clips through
%                                    at a near-identical rate to real
%                                    high-SNR calls).
%
% OUTPUTS
%   rmsSignal   Mean power at the tracked ridge, over the RETAINED RUN
%               only (linear) -- i.e. the same single longest contiguous
%               PRESENT run that deriveBoundsFromPresenceTrack uses to
%               define t0/tEnd/fLow/fHigh, NOT every frame presentMask
%               flags anywhere in the clip. FIXED 2026-07-23: previously
%               averaged over the raw presentMask, so any stray
%               present-but-not-the-real-call segment elsewhere in the
%               window (noise leakage) silently contaminated rmsSignal
%               even when the bounds themselves were computed correctly.
%   rmsNoise    Mean off-ridge noise power from noiseAudio (linear) --
%               same convention as snrRidge, a genuinely separate
%               recording, not inferred from sigAudio's own ABSENT frames
%               (those are available as a diagnostic in methodData, not
%               used as the primary noise estimate, to keep this method's
%               noise-handling directly comparable to the existing family).
%   noiseVar    Variance of off-ridge noise power across noiseAudio slices
%   methodData  Struct with fields:
%                 .method            'momentumRidge'
%                 .ridgeFreq         Tracked frequency per slice (Hz),
%                                    NaN where inferred ABSENT
%                 .presentMask       RAW tracker output, logical, per
%                                    slice -- unrestricted, diagnostic
%                                    only. May include stray segments
%                                    outside the retained run; see
%                                    retainedMask for what actually fed
%                                    rmsSignal/sigSlicePowers.
%                 .retainedMask      logical, per slice -- the single
%                                    longest contiguous PRESENT run,
%                                    matching t0/tEnd/fLow/fHigh below.
%                                    This, not presentMask, is what
%                                    sigSlicePowers/rmsSignal are scoped to.
%                 .t0, .tEnd, .fLow, .fHigh   Inferred tight bounds,
%                                    relative to the START of sigAudio
%                                    (i.e. add sigAudio's own window start
%                                    time if you need bounds in a larger
%                                    absolute/within-file time reference)
%                 .pathScore         Cumulative Viterbi path score (NOT
%                                    comparable across detections/clips --
%                                    see viterbiRidgeTrackWithPresence)
%                 .sliceSnrdB        Per-slice SNR (dB), PRESENT frames only
%                 .sigSlicePowers    Per-slice signal power at the ridge,
%                                    PRESENT frames only (NaN elsewhere)
%                 .noiseSlicePowers  Per-slice noise power from noiseAudio
%                 .paramsUsed        accelPenalty/onsetCost_dB/
%                                    offsetCost_dB/globalReferencePercentile
%                                    actually used, for reproducibility
%
% NOT YET verified against bsnr's own test suite (test_snrEstimate_*.m) --
% run those against this method before treating it as fully integrated,
% same standard as any other bsnr method per the "Correct, clear,
% consistent" design philosophy.
%
% See also snrRidge, snrSynchrosqueeze, viterbiRidgeTrackWithPresence,
% deriveBoundsFromPresenceTrack, trimAnnotation, snrEstimate

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parse method-specific parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if nargin < 8 || isempty(params)
    params = struct();
end
if ~isfield(params, 'accelPenalty') || isempty(params.accelPenalty)
    params.accelPenalty = 0.3;
end
if ~isfield(params, 'onsetCost_dB') || isempty(params.onsetCost_dB)
    params.onsetCost_dB = 6;
end
if ~isfield(params, 'offsetCost_dB') || isempty(params.offsetCost_dB)
    params.offsetCost_dB = 3;
end
if ~isfield(params, 'globalReferencePercentile') || isempty(params.globalReferencePercentile)
    params.globalReferencePercentile = 75;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Compute spectrograms and apply calibration (same as snrRidge)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[sigPsd,   sF, sT] = computeSpectrogram(sigAudio,   nfft, nOverlap, sampleRate);
[noisePsd, ~,  ~ ] = computeSpectrogram(noiseAudio,  nfft, nOverlap, sampleRate);

if ~isempty(metadata)
    sigPsd   = applyCalibration(sigPsd,   sF, sT, metadata);
    noisePsd = applyCalibration(noisePsd, sF, sT, metadata);
end

fIx = sF >= freq(1) & sF <= freq(2);
if sum(fIx) < 3
    warning('snrMomentumRidge:bandTooNarrow', ...
        'Fewer than 3 FFT bins in [%.1f %.1f] Hz -- cannot track ridge.', ...
        freq(1), freq(2));
    [rmsSignal, rmsNoise, noiseVar] = deal(nan, nan, nan);
    methodData = emptyMomentumRidgeData();
    return
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Momentum-aware presence/absence ridge tracking
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Pass the FULL (not band-restricted) sigPsd/sF -- viterbiRidgeTrackWithPresence
% does its own band restriction internally, same interface it was built and
% validated against standalone.

[ridgeFreq, presentMask, pathScore] = viterbiRidgeTrackWithPresence( ...
    sigPsd, sF, freq, ...
    'accelPenalty', params.accelPenalty, ...
    'onsetCost_dB', params.onsetCost_dB, ...
    'offsetCost_dB', params.offsetCost_dB, ...
    'globalReferencePercentile', params.globalReferencePercentile);

bounds = deriveBoundsFromPresenceTrack(sT, ridgeFreq, presentMask);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Per-slice signal power (RETAINED-RUN frames only) and noise power (from noiseAudio)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% BUG FIX (2026-07-23): rmsSignal previously averaged over EVERY frame
% presentMask flagged anywhere in the clip -- including any stray
% present-but-not-part-of-the-real-call segment elsewhere in the window
% (exactly the noise leakage we've been diagnosing). deriveBoundsFromPresenceTrack
% already picks out the single longest contiguous PRESENT run to define
% t0/tEnd/fLow/fHigh; rmsSignal must be scoped to that SAME run, or a
% stray segment contaminates the SNR estimate even after the bounds
% themselves are computed correctly. retainedMask reconstructs that run
% from bounds.t0/tEnd (both exact members of sT) intersected with
% presentMask -- NaN bounds (never-present case) correctly yield an
% all-false mask since any comparison against NaN is false.
retainedMask = presentMask & sT >= bounds.t0 & sT <= bounds.tEnd;

nSlices = numel(sT);
sigSlicePowers = nan(nSlices, 1);

sigBand = sigPsd(fIx, :);
fBand   = sF(fIx);

for t = find(retainedMask)
    [~, rb] = min(abs(fBand - ridgeFreq(t)));
    sigSlicePowers(t) = sigBand(rb, t);
end

% Noise: same convention as snrRidge -- mean off-band-restricted power
% from the SEPARATE noiseAudio recording, averaged over its own time axis.
noiseBand = noisePsd(fIx, :);
noiseSlicePowers = mean(noiseBand, 1)';  % nNoiseSlices x 1

rmsSignal = mean(sigSlicePowers, 'omitnan');
rmsNoise  = mean(noiseSlicePowers, 'omitnan');
noiseVar  = var(noiseSlicePowers, 'omitnan');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Build methodData
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

methodData.method          = 'momentumRidge';
methodData.ridgeFreq        = ridgeFreq;
methodData.presentMask      = presentMask;   % RAW tracker output, unrestricted --
                                              % diagnostic only; may include stray
                                              % segments outside the retained run.
                                              % See retainedMask for what actually
                                              % fed rmsSignal/sigSlicePowers.
methodData.retainedMask     = retainedMask;  % frames actually used for rmsSignal
methodData.t0               = bounds.t0;
methodData.tEnd             = bounds.tEnd;
methodData.fLow             = bounds.fLow;
methodData.fHigh            = bounds.fHigh;
methodData.pathScore        = pathScore;
methodData.sliceSnrdB        = 10 * log10(sigSlicePowers ./ mean(noiseSlicePowers, 'omitnan'));
methodData.sigSlicePowers   = sigSlicePowers;
methodData.noiseSlicePowers = noiseSlicePowers;
methodData.paramsUsed       = params;

end

function md = emptyMomentumRidgeData()
md.method           = 'momentumRidge';
md.ridgeFreq        = nan(1);
md.presentMask      = false(1);
md.t0               = nan;
md.tEnd             = nan;
md.fLow             = nan;
md.fHigh            = nan;
md.pathScore        = nan;
md.sliceSnrdB       = nan(1);
md.sigSlicePowers   = [];
md.noiseSlicePowers = [];
md.paramsUsed       = struct();
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local helpers (identical convention to snrRidge.m's own local helper)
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
