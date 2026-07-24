function [freqTrack, presentMask, logLik, diagInfo] = viterbiKalmanPresenceTrack(S, F, searchBand_Hz, varargin)
% viterbiKalmanPresenceTrack  Presence-aware ridge tracker built as a
% genuine 2-STATE SWITCHING KALMAN FILTER, not a discretized Viterbi grid
% over every (previous bin, current bin) pair.
%
% NOISE-COLOUR WHITENING (2026-07-24): first real-data test (Casey2019
% D-calls) surfaced a bias entirely absent from the synthetic (white-
% noise) validation -- real ocean ambient noise is pink/brown, so peak-
% picking and the noise-floor reference were both systematically biased
% toward the low-frequency end of the search band regardless of where the
% actual call was (confirmed: median power per bin fell ~10-12 dB across
% a single loose [30 115] Hz window in the pathological case that
% surfaced this). Fixed by whitening each bin against its OWN reference
% level computed ACROSS TIME before anything else happens (see 'Per-bin
% (across-time) noise-colour correction' below) -- NOT yet re-validated
% against the synthetic fixtures or further real detections; this is a
% same-day fix for a same-day finding, treat with matching caution.
%
% WHY THIS EXISTS (2026-07-23): sweep_leakageParams.m showed that
% globalReferencePercentile, onsetCost_dB/offsetCost_dB, and overlapPrc
% ALL fail to separate noise-only from high-SNR fracFramesPresent --
% every lever just moves a shared bar up or down for BOTH conditions
% together, rather than discriminating between them. That's the
% signature of a structural problem, not a tuning problem: in
% viterbiRidgeTrackWithPresence's PAIR(i,j) state space, a transition
% from PAIR(i,j) to PAIR(j,k) IS a nearly-constant-velocity (NCV) motion
% model (the quadratic acceleration cost is, up to a constant, the log of
% a Gaussian on acceleration), and NCV models have a well-known property:
% a perfectly constant velocity costs exactly ZERO forever, however long
% it runs. Combined with a per-frame emission that was never a properly
% calibrated likelihood ratio (first per-frame-relative, then a
% clip-wide percentile -- neither has E[emission | noise] < 0), a
% sustained "present" run in pure noise was never actually required to
% earn its keep; it just had to exist somewhere in an ~80-bin search
% space, which it always does by chance.
%
% This rewrite is built around your animal-movement framing directly:
% "location" -> frequency bin, "step" -> delta-frequency between frames,
% "movement persistence" -> how strongly velocity is autocorrelated
% frame-to-frame (a real sweep: persistent, close to constant velocity;
% noise's best-looking bin each frame: close to an independent draw).
% Concretely:
%
%   - TWO discrete modes only: ABSENT, PRESENT (a real 2-state HMM, not
%     nBins^2 states). Transition probabilities are parameterised by
%     INTERPRETABLE expected dwell times (meanPresentDuration_frames,
%     meanAbsentDuration_frames), not arbitrary dB costs.
%   - Within PRESENT, a genuine 2-D continuous latent state
%     x = [freqBin; velocityBin] evolves as a linear-Gaussian
%     "persistent random walk": freq_t = freq_{t-1} + vel_{t-1};
%     vel_t = vel_{t-1} + w_t, w_t ~ N(0, processNoiseVel_bins2). This
%     IS the momentum/acceleration idea, just expressed as a proper
%     Kalman filter instead of a hand-rolled quadratic DP cost -- the
%     filter's own sufficient statistics (mean, covariance) replace the
%     PAIR(i,j) bookkeeping entirely, so there is no O(nBins^2) grid.
%   - Emission is a genuine LOG-LIKELIHOOD RATIO, not a threshold.
%     ABSENT's log-likelihood models the frame's peak power under a pure
%     noise null; PRESENT's combines (a) the Kalman innovation
%     likelihood (does the observed peak sit where the filter predicted
%     it would?) with (b) how much that peak's power exceeds the noise
%     null. Critically, the noise null is EXTREME-VALUE CORRECTED for
%     having picked the max over nBins candidate bins per frame (see
%     'Peak selection and extreme-value correction' below) -- this is
%     exactly the multiple-comparisons problem flagged in the very first
%     version of this tracker's design notes, and it matters here because
%     under a true noise null, this construction gives E[emission] < 0,
%     so a sustained but unjustified PRESENT run actively LOSES score
%     over time rather than riding for free. That is the actual mechanism
%     the sweep showed missing, not any of the three swept parameters.
%
% Peak selection and extreme-value correction
% --------------------------------------------
% Each frame's "measurement" is simply its loudest bin in searchBand_Hz
% (peakPower(t), peakBinIdx(t)) -- a classic "detect, then track" design
% (find candidate peaks, then Kalman-filter the sequence), much cheaper
% than scoring every bin every frame. But the max of nBins iid noise
% draws is NOT the same distribution as one single noise draw: for
% roughly-exponential periodogram power under a noise null, the expected
% max over nBins bins grows like globalRef*(log(nBins) + gamma) (gamma =
% Euler-Mascheroni const, ~0.5772), purely from selection, with zero real
% signal. Not correcting for this would silently let peak-picking itself
% manufacture "evidence" for PRESENT in pure noise -- the same failure
% mode as the original per-frame-relative and per-clip-percentile
% emissions, just relocated into the peak-picking step instead of the
% normalisation step. The correction below subtracts this expected bias
% before comparing peak power to the noise floor.
%
% USAGE:
%   [freqTrack, presentMask] = viterbiKalmanPresenceTrack(S, F, [40 100])
%
% INPUT
%   S              power spectrogram, freq bins x time frames
%   F              frequency vector (Hz)
%   searchBand_Hz  [fLo fHi]
%
% OPTIONAL NAME-VALUE ARGUMENTS (all frame-index/bin units, matching the
% rest of this codebase's convention -- no dt/frame-rate is passed in)
%   'globalReferencePercentile' - default 75. Same role as in
%       viterbiRidgeTrackWithPresence: single clip-wide (bin x frame)
%       quantile used as the noise-floor scale for the null model.
%   'processNoiseVel_bins2' - default 0.05. Variance of the per-frame
%       velocity innovation (bins^2/frame^2) -- the "how persistent is
%       the sweep rate" parameter. Lower = smoother/straighter sweeps
%       required; higher = tracker tolerates more legitimately variable
%       sweep rate. Directly analogous to 1/accelPenalty in the old
%       tracker, but now a real process-noise variance, not an ad hoc cost.
%   'measNoiseFreq_bins2' - default 1. Variance of the per-frame peak-bin
%       "measurement" around the true ridge frequency (bins^2).
%   'meanPresentDuration_frames' - default 20. Expected call duration in
%       frames -- sets the PRESENT->ABSENT transition probability
%       (1/this value). Replaces offsetCost_dB with something with a
%       direct physical interpretation.
%   'meanAbsentDuration_frames' - default 5. Expected gap duration in
%       frames before a call starts -- sets ABSENT->PRESENT transition
%       probability. Replaces onsetCost_dB.
%   'velocityBound_binsPerFrame' - default Inf (no bound). Hard cap on
%       |velocity| -- rejects implausible sweep rates outright. NOT YET
%       enforced via rejection in this first pass (only shapes behaviour
%       through processNoiseVel_bins2's implicit prior) -- flagged as a
%       follow-up, not implemented here, so this sketch doesn't overreach
%       past what's actually been validated.
%   'noiseS', 'noiseF' - default [] (not given). A genuinely SEPARATE
%       power spectrogram (and its frequency axis) to use for the
%       whitening reference (binRef) instead of the signal window itself
%       -- e.g. snrKalmanRidge's own noiseAudio-derived spectrogram, a
%       real before/after recording. STRONGLY RECOMMENDED whenever a
%       genuine noise-only recording is available: without it, a call
%       filling a large fraction of the window contaminates its own
%       whitening reference (see 'SECOND BUG' below) -- fine for callers
%       whose window already has ample low-duty-cycle noise padding
%       built in, not safe in general. noiseF must share the same
%       frequency axis as F (e.g. same nfft/sampleRate).
%
% OUTPUT
%   freqTrack    1 x nFrames, tracked frequency (Hz) where PRESENT, NaN
%                where ABSENT
%   presentMask  1 x nFrames, logical (MAP mode sequence from the 2-state
%                Viterbi)
%   logLik       scalar, total accumulated log-likelihood of the winning
%                mode sequence (comparable in spirit to pathScore, but
%                now an actual log-probability, not an arbitrary DP score)
%   diagInfo     struct: peakFreqHz, peakPower (RAW/physical units),
%                peakPowerWhitened (dimensionless, colour-corrected --
%                what's actually compared internally), binRef (per-bin
%                noise-colour reference, nBins x 1), noiseFloorRef,
%                velocityBinsPerFrame (NaN where ABSENT), for inspection/
%                plotting (pass peakFreqHz/peakPower to a scatter over
%                plotRidgeTrack's 'raw' displayMode -- this tracker
%                doesn't produce a full emission MATRIX the way the grid
%                Viterbi does, since it never scores every bin, only the
%                per-frame peak).
%
% STATUS: first-draft prototype (2026-07-23), NOT wired into
% snrEstimateImpl/snrMomentumRidge -- built for side-by-side comparison
% against viterbiRidgeTrackWithPresence on the SAME synthetic fixture
% (see compareTrackers_synthetic.m) before any decision to adopt it.
% Same standard as everything else in this project: validate empirically
% before treating it as more than a sketch.
%
% B. Miller, AAD, 2026 (movement-persistence framing), drafted with Claude

p = inputParser;
addParameter(p, 'globalReferencePercentile', 75, @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 100);
addParameter(p, 'processNoiseVel_bins2', 0.05, @(x) isnumeric(x) && isscalar(x) && x >= 0);
addParameter(p, 'measNoiseFreq_bins2', 1, @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'meanPresentDuration_frames', 20, @(x) isnumeric(x) && isscalar(x) && x > 1);
addParameter(p, 'meanAbsentDuration_frames', 5, @(x) isnumeric(x) && isscalar(x) && x > 1);
addParameter(p, 'velocityBound_binsPerFrame', Inf, @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'noiseS', [], @(x) isnumeric(x));
addParameter(p, 'noiseF', [], @(x) isnumeric(x));
parse(p, varargin{:});
opt = p.Results;

bandMask = F >= searchBand_Hz(1) & F <= searchBand_Hz(2);
Fband = F(bandMask);
nBins = numel(Fband);
nFrames = size(S, 2);

if nBins < 2
    error('viterbiKalmanPresenceTrack:tooFewBins', ...
        'Only %d frequency bin(s) in searchBand_Hz -- band too narrow.', nBins);
end

Sband = S(bandMask, :);

%% Per-bin (across-time) noise-colour correction ("whitening")
% Real ocean noise is typically pink/brown -- power falls with frequency,
% independent of any call. Confirmed empirically (Casey2019 D-call pilot,
% 2026-07-24): median power per bin fell ~10-12 dB across a single loose
% [30 115] Hz window, comparable in scale to the SNR differences between
% tracker methods -- enough to systematically bias peak-picking toward
% low frequencies regardless of where the real call actually is.
%
% Corrected by dividing EACH BIN by its own reference level computed
% ACROSS TIME (median/percentile over frames, for that bin only) -- this
% is standard spectral whitening. NOTE the direction matters: this is
% per-bin-across-time, structurally different from the ORIGINAL
% multiple-comparisons bug (which normalised per-FRAME-across-BINS and
% caused emission to spike above threshold by chance in every frame --
% see the emission redesign notes in viterbiRidgeTrackWithPresence.m).
% Whitening across time for a fixed bin doesn't reintroduce that problem:
% each bin's own long-run noise level is a legitimate, stable reference,
% not a quantity that fluctuates once per comparison.
%
% SECOND BUG, found same day (2026-07-24) via a plain deterministic unit
% test (a 100%-duty-cycle stationary tone) as well as real high-duty-
% cycle D-calls (rows 3/4, ~78-96% of the loose window): if binRef is
% computed from Sband itself, and the real call occupies a large enough
% fraction of THIS SAME window, the "noise" reference for that bin is
% computed substantially FROM the call, not from actual noise --
% whitening then suppresses the call's own advantage exactly where it's
% strongest, up to full dropout on a 100%-duty-cycle case. Fixed by
% preferring a genuinely SEPARATE noise spectrogram (noiseS/noiseF, e.g.
% snrKalmanRidge's own noiseAudio-derived spectrogram, a real before/
% after recording) for binRef when provided, so the reference can't be
% contaminated by the call no matter how much of the window it fills.
% Falls back to the old Sband-based reference (with a warning) if no
% separate noise spectrogram is given -- fine for callers whose own
% window already has ample low-duty-cycle noise padding built in (e.g.
% the synthetic sweep scripts), but NOT safe in general.
if ~isempty(opt.noiseS)
    noiseBandMask = opt.noiseF >= searchBand_Hz(1) & opt.noiseF <= searchBand_Hz(2);
    noiseSband = opt.noiseS(noiseBandMask, :);
    if size(noiseSband, 1) ~= nBins
        error('viterbiKalmanPresenceTrack:noiseBandMismatch', ...
            ['noiseS/noiseF produced %d band bins but S/F produced %d -- ' ...
            'they must share the same frequency axis (e.g. same nfft/sampleRate).'], ...
            size(noiseSband, 1), nBins);
    end
    binRef = prctile(noiseSband, opt.globalReferencePercentile, 2);   % nBins x 1, from REAL noise only
else
    warning('viterbiKalmanPresenceTrack:noSeparateNoiseReference', ...
        ['No noiseS/noiseF given -- whitening reference computed from the ' ...
        'signal window itself, which a high-duty-cycle call can contaminate. ' ...
        'Pass a genuinely separate noise spectrogram when available (see snrKalmanRidge).']);
    binRef = prctile(Sband, opt.globalReferencePercentile, 2);   % nBins x 1 -- old, contamination-prone fallback
end
SbandWhite = Sband ./ binRef;   % nBins x nFrames, dimensionless, colour-corrected

%% Noise-floor reference (same role as viterbiRidgeTrackWithPresence),
% now computed on the WHITENED cube so it isn't itself colour-biased
globalRef = prctile(SbandWhite(:), opt.globalReferencePercentile);

%% Peak-pick each frame in WHITENED space: this is our "step" sequence
[peakPowerWhite, peakBinIdx] = max(SbandWhite, [], 1);   % 1 x nFrames each
peakFreqHz = Fband(peakBinIdx);
peakPower  = peakPowerWhite;   % kept as 'peakPower' for the rest of this
                                % function's logic -- whitened, not raw.
                                % Raw power at the selected bin (physical
                                % units, for diagInfo/plotting) is
                                % recovered separately below.
peakPowerRaw = Sband(sub2ind(size(Sband), peakBinIdx, 1:nFrames));

%% Extreme-value correction for peak-of-nBins selection bias (see docstring)
% Under a pure noise null (power ~ roughly Exponential(globalRef) per
% bin), E[max over nBins iid draws] ~ globalRef*(log(nBins) + gamma).
% Subtracting this makes "excess power" comparable to zero in expectation
% under the null, rather than positively biased purely by how many bins
% were searched.
EULER_GAMMA = 0.5772156649;
expectedNullMaxBias = globalRef * (log(nBins) + EULER_GAMMA);
excessPower = peakPower - expectedNullMaxBias;   % ~0 in expectation under pure noise, >0 under real signal

%% Null (ABSENT) log-likelihood: peak power under the bias-corrected
% noise-only null, in units of the noise scale (globalRef acts as the
% natural normaliser, keeping this roughly scale-free across clips).
logL_absent = -excessPower / globalRef;   % NEGATIVE in expectation under true noise -- the key property
                                           % the old percentile/cost emissions never had.

%% Transition log-probabilities from interpretable dwell times
logPstayPresent    = log(1 - 1/opt.meanPresentDuration_frames);
logPresentToAbsent = log(1/opt.meanPresentDuration_frames);
logPstayAbsent     = log(1 - 1/opt.meanAbsentDuration_frames);
logAbsentToPresent = log(1/opt.meanAbsentDuration_frames);

%% Forward pass: 2-state Viterbi, with a Kalman filter's (mean, cov)
% carried as the PRESENT node's sufficient statistic -- no per-predecessor
% grid needed, since (mean, cov) already summarises all prior history.
A = [1 1; 0 1];              % freq_t = freq_{t-1} + vel_{t-1}; vel_t = vel_{t-1} (+ noise)
Q = [1e-6 0; 0 opt.processNoiseVel_bins2];  % tiny eps on freq row for numerical PD-ness
H = [1 0];
R = opt.measNoiseFreq_bins2;

scoreAbsent  = nan(1, nFrames);
scorePresent = nan(1, nFrames);
backAbsent   = nan(1, nFrames);   % 0 = from ABSENT, 1 = from PRESENT
backPresent  = nan(1, nFrames);   % 0 = fresh start (from ABSENT), 1 = continuing (from PRESENT)
kfMean = nan(2, nFrames);         % [freqBin; velBin], PRESENT node's state, NaN where not applicable
kfCov  = nan(2, 2, nFrames);

% Frame 1: ABSENT is free; PRESENT is a fresh start (position-only, no velocity prior)
scoreAbsent(1)  = logL_absent(1);
[logL_fresh1, xFresh1, PFresh1] = freshStartLikelihood(peakBinIdx(1), R);
scorePresent(1) = logAbsentToPresent + logL_fresh1;  % entering PRESENT costs the transition, same convention as ABSENT<->PRESENT elsewhere
kfMean(:,1) = xFresh1;
kfCov(:,:,1) = PFresh1;
backPresent(1) = 0;
backAbsent(1) = 0;

for t = 2:nFrames
    %% ABSENT at t: from ABSENT (stay) or PRESENT (offset)
    candAbsent = [scoreAbsent(t-1) + logPstayAbsent, scorePresent(t-1) + logPresentToAbsent];
    [bestAbsent, whichAbsent] = max(candAbsent);
    scoreAbsent(t) = bestAbsent + logL_absent(t);
    backAbsent(t) = whichAbsent - 1;   % 0 or 1

    %% PRESENT at t: two candidate predecessors, each with its own KF outcome
    % Option 1: continuing an existing PRESENT run -- KF predict + update
    if ~isnan(kfMean(1, t-1))
        xPrev = kfMean(:, t-1);
        PPrev = kfCov(:, :, t-1);
        xPred = A * xPrev;
        PPred = A * PPrev * A' + Q;
        z = peakBinIdx(t);
        yInnov = z - H * xPred;
        Sinnov = H * PPred * H' + R;
        K = PPred * H' / Sinnov;
        xUpd_cont = xPred + K * yInnov;
        PUpd_cont = (eye(2) - K * H) * PPred;
        logL_cont = -0.5*log(2*pi*Sinnov) - 0.5*(yInnov^2)/Sinnov;
        scoreContinuing = scorePresent(t-1) + logPstayPresent + logL_cont;
    else
        scoreContinuing = -inf;
        xUpd_cont = [nan; nan]; PUpd_cont = nan(2);
    end

    % Option 2: fresh start from ABSENT -- position-only, no velocity prior yet
    [logL_fresh, xUpd_fresh, PUpd_fresh] = freshStartLikelihood(peakBinIdx(t), R);
    scoreFresh = scoreAbsent(t-1) + logAbsentToPresent + logL_fresh;

    if scoreContinuing >= scoreFresh
        scorePresent(t) = scoreContinuing;
        kfMean(:, t) = xUpd_cont;
        kfCov(:, :, t) = PUpd_cont;
        backPresent(t) = 1;
    else
        scorePresent(t) = scoreFresh;
        kfMean(:, t) = xUpd_fresh;
        kfCov(:, :, t) = PUpd_fresh;
        backPresent(t) = 0;
    end
end

%% Backtrack (2-state Viterbi: 1=ABSENT, 2=PRESENT)
stateSeq = zeros(1, nFrames);
if scoreAbsent(end) >= scorePresent(end)
    stateSeq(end) = 1;
else
    stateSeq(end) = 2;
end
for t = nFrames:-1:2
    if stateSeq(t) == 1
        stateSeq(t-1) = backAbsent(t) + 1;   % backAbsent stores 0/1 -> ABSENT/PRESENT
    else
        stateSeq(t-1) = backPresent(t) + 1;  % backPresent stores 0/1 -> ABSENT/PRESENT
    end
end
logLik = max(scoreAbsent(end), scorePresent(end));

%% Decode
presentMask = (stateSeq == 2);
freqTrack = nan(1, nFrames);
velocityBinsPerFrame = nan(1, nFrames);
freqTrack(presentMask) = peakFreqHz(presentMask);   % report the (KF-consistent) peak freq where PRESENT
velocityBinsPerFrame(presentMask) = kfMean(2, presentMask);

diagInfo.peakFreqHz = peakFreqHz;
diagInfo.peakPower = peakPowerRaw;        % RAW power (physical units) at the selected bin
diagInfo.peakPowerWhitened = peakPower;   % whitened (dimensionless) value actually used internally
diagInfo.binRef = binRef;                 % per-bin noise-colour reference (nBins x 1), for inspection
diagInfo.noiseFloorRef = globalRef;
diagInfo.velocityBinsPerFrame = velocityBinsPerFrame;

end

function [logL, xUpd, PUpd] = freshStartLikelihood(peakBin, R)
% A fresh PRESENT entry has no velocity prior yet (mirrors the old
% tracker's START(j) state) -- the "measurement" is just accepted as the
% initial position with its own measurement noise; no motion-consistency
% likelihood applies since there's no prior prediction to compare against.
xUpd = [peakBin; 0];
PUpd = diag([R, 1e4]);
logL = -0.5*log(2*pi*R);  % flat contribution -- position itself isn't "surprising" on a fresh start
end
