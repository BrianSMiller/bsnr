function [freqTrack, presentMask, pathScore, emissionPresent_dB, Fband] = viterbiRidgeTrackWithPresence(S, F, searchBand_Hz, varargin)
% viterbiRidgeTrackWithPresence  Track a frequency ridge WITH a genuine
% latent presence/absence state, using a MOMENTUM-AWARE state space so
% that dynamics (sweep velocity/acceleration), not just instantaneous
% power, discriminate a real call from noise.
%
% MAJOR REDESIGN (2026-07-23), based on B. Miller's animal-movement HMM
% experience: the previous version (emission/peakiness only, with a
% simple |frequency jump| penalty) had no notion of momentum. It could
% not distinguish "frequency changing smoothly at a consistent rate" (a
% real sweep) from "frequency jittering around within a small range"
% (noise) -- both look similarly cheap under a plain jump penalty, since
% a small random jump costs about the same as a small directed one. It
% also could not handle amplitude-modulated calls (real downsweeps that
% briefly fade due to destructive interference, per point 3/4 of Miller's
% framing) gracefully, since a purely emission-based test has no way to
% "coast" through a quiet frame using momentum from surrounding frames.
%
% KEY DESIGN PRINCIPLE (Miller): sweeps have finite, roughly continuous
% slope; they don't flicker on/off at the source; interfering sounds
% cause amplitude modulation, not erratic frequency jumps. So the model
% should penalise ACCELERATION (change in sweep rate) heavily, and be
% relatively forgiving of amplitude dips as long as the frequency
% trajectory keeps behaving physically.
%
% STATE SPACE (per frame):
%   ABSENT       -- no call
%   START(j)     -- call just began, current freq bin j, NO velocity
%                   established yet (need >=2 consecutive present frames
%                   before velocity is even defined)
%   PAIR(i,j)    -- present, previous freq bin i, current freq bin j --
%                   velocity is implicit as (j - i). A transition from
%                   PAIR(i,j) to PAIR(j,k) is penalised by ACCELERATION:
%                   ((k-j) - (j-i))^2, i.e. how much the implied sweep
%                   rate changed, NOT by the raw jump (k-j) alone.
%
% EMISSION REDESIGN (2026-07-23, second pass): the original emission
% (per-bin percentile, then per-FRAME mean-centred) had no absolute
% reference to actual noise power at all -- by construction, roughly
% half the bins in every single frame were positive, present or not,
% since each frame was centred on its own mean. That meant onsetCost_dB
% was being compared against a quantity engineered to spike above
% threshold by chance in any wide-enough band, in any frame -- the exact
% multiple-comparisons failure mode this whole momentum design was meant
% to avoid, just relocated into the emission term instead of the
% transition term. Empirically (see test_viterbiRidgeTrackWithPresence_
% synthetic.m), this let the tracker ride a free, constant-velocity path
% (accel=0 forever, since velocity never changes) through pure noise --
% fracFramesPresent for a noise-only clip was ~0.88, barely below the
% ~0.93 for a real high-SNR sweep. Constant velocity, including v=0, is
% NOT evidence of a real call on its own; only sustained genuine emission
% above an absolute noise floor is.
%
% Fix: emissionPresent_dB is now dB ABOVE A SINGLE reference power taken
% from across the WHOLE clip (all bins x all frames in searchBand_Hz),
% not per-frame, not per-bin. A real FM sweep occupies only a small
% fraction of this 2-D (bin, frame) area -- at any instant it sits in
% ~1 of nBins bins -- so as long as the band has more than a handful of
% bins, even a generous quantile (see globalReferencePercentile) safely
% estimates the ambient noise floor without needing a separate noise
% clip that might itself contain leaked signal. This gives onsetCost_dB
% and the accumulated emission along a path something real to be
% compared against, instead of a per-frame-relative quantity that spikes
% above threshold by construction.
%
% This does NOT replace the acceleration penalty -- it complements it.
% The acceleration penalty grounds the TRANSITION structure in the
% physical dynamics of a sweep (finite, roughly continuous slope); the
% global noise floor grounds the EMISSION in the actual noise level of
% this clip. Neither alone is sufficient: acceleration alone lets a
% free-riding constant-velocity noise path through (the bug this fixes);
% emission alone (any per-frame/per-bin threshold) reintroduces the
% multiple-comparisons problem this design exists to avoid.
%
% USAGE:
%   [freqTrack, presentMask] = viterbiRidgeTrackWithPresence(S, F, [40 100])
%   [...] = viterbiRidgeTrackWithPresence(..., 'accelPenalty', 0.5)
%
% INPUT
%   S              power spectrogram, freq bins x time frames
%   F              frequency vector (Hz)
%   searchBand_Hz  [fLo fHi]
%
% OPTIONAL NAME-VALUE ARGUMENTS
%   'globalReferencePercentile' - default 75. Single scalar quantile of
%       Sband(:) (ALL bins x ALL frames in searchBand_Hz, not per-frame,
%       not per-bin) used as the noise-floor reference for emission. 75
%       (upper quartile) assumes the call occupies well under a quarter
%       of the (bin, frame) area -- true whenever nBins is more than a
%       handful, since the call sits in ~1 bin per frame regardless of
%       how many frames it spans. If searchBand_Hz is narrow (few bins),
%       lower this towards 50 (median), since the call's bin-occupancy
%       fraction of the total area grows as nBins shrinks. Raise it
%       (e.g. towards 90) for very narrowband, low-duty-cycle calls in a
%       wide search band, to push the floor up closer to true ambient
%       noise and reject more spurious noise peaks. Replaces the old
%       'binReferencePercentile', which normalised per-bin then
%       per-frame and had no absolute noise reference at all.
%   'accelPenalty' - default 0.3. Cost per (bin/frame^2) of squared
%       acceleration. Controls how strictly the tracked trajectory must
%       behave like a real sweep (smoothly varying slope) once emission
%       has already identified where real signal power is; raise it to
%       demand smoother, more physically plausible sweeps, lower it if
%       real calls with legitimately variable sweep rate are being
%       rejected as "too jumpy." Does NOT by itself reject a sustained
%       constant-velocity path with no real emission behind it -- that
%       is the global noise floor's job, not this parameter's.
%   'onsetCost_dB' - default 6. One-time cost, ABSENT->START.
%   'offsetCost_dB' - default 3. One-time cost, (START or PAIR)->ABSENT.
%
% OUTPUT
%   freqTrack    1 x nFrames, tracked frequency (Hz) where PRESENT
%                (START or PAIR), NaN where ABSENT
%   presentMask  1 x nFrames, logical
%   pathScore    scalar, cumulative score (not comparable across clips)
%   emissionPresent_dB  nBins x nFrames, dB above the single clip-wide
%                noise-floor reference -- pass this (and Fband) to
%                plotRidgeTrack to see what the algorithm is actually
%                looking at, rather than the raw spectrogram.
%   Fband        the frequency axis (Hz) matching emissionPresent_dB's
%                rows (i.e. F restricted to searchBand_Hz) -- needed to
%                plot the emission matrix with correct frequency labels.
%
% RE-VALIDATE against test_viterbiRidgeTrackWithPresence_synthetic.m and
% sweep_accelPenalty.m after this change -- the emission redesign should
% substantially cut noiseOnly_fracPresent across the accelPenalty sweep
% (it was previously ~0.86-0.93 in ALL conditions, i.e. barely
% discriminating noise from signal at all); if it doesn't move, the
% noise-floor fix didn't address the actual leak and the transition
% structure needs another look, not just this emission change.
%
% Still not yet re-validated against real Kerguelen2015 Bm-D audio after
% this emission redesign -- accelPenalty's real-data range (5-10, per
% snrMomentumRidge.m) was tuned against the OLD emission and may need
% re-tuning now that emission has an absolute reference.
%
% B. Miller, AAD, 2026 (state-space/momentum design + global noise-floor
% emission fix), drafted with Claude

p = inputParser;
addParameter(p, 'globalReferencePercentile', 75, @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 100);
addParameter(p, 'accelPenalty', 0.3, @(x) isnumeric(x) && isscalar(x) && x >= 0);
addParameter(p, 'onsetCost_dB', 6, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'offsetCost_dB', 3, @(x) isnumeric(x) && isscalar(x));
parse(p, varargin{:});
opt = p.Results;

bandMask = F >= searchBand_Hz(1) & F <= searchBand_Hz(2);
Fband = F(bandMask);
nBins = numel(Fband);
nFrames = size(S, 2);

if nBins < 2
    error('viterbiRidgeTrackWithPresence:tooFewBins', ...
        'Only %d frequency bin(s) in searchBand_Hz -- band too narrow.', nBins);
end

Sband = S(bandMask, :);

%% Emission: dB above a SINGLE clip-wide noise-floor reference
% One scalar reference from the whole (bin, frame) population in
% searchBand_Hz -- NOT per-frame, NOT per-bin. A real sweep occupies
% only ~1 of nBins bins at any instant, so this quantile is a genuine
% estimate of ambient noise level as long as nBins isn't tiny (see
% globalReferencePercentile docs above for how to adjust for narrow
% bands). Unlike the old per-frame-mean-centred version, a true
% noise-only clip should now sit at or below ~0 dB almost everywhere,
% not spike above threshold in roughly half of every frame by
% construction.
globalRef = prctile(Sband(:), opt.globalReferencePercentile);
emissionPresent_dB = 10*log10(Sband + eps) - 10*log10(globalRef + eps);  % nBins x nFrames

%% State indexing
% 1 = ABSENT
% 2..(nBins+1) = START(j), j = state - 1
% (nBins+2)..(nBins+1+nBins^2) = PAIR(i,j), linear index = nBins+1+(i-1)*nBins+j
ABSENT = 1;
startIdx  = @(j) 1 + j;
pairIdx   = @(i, j) nBins + 1 + (i-1)*nBins + j;
nStates = nBins + 1 + nBins^2;

score = -inf(nStates, nFrames);
backptr = zeros(nStates, nFrames);

%% Frame 1: only ABSENT and START reachable (no pairs possible yet)
score(ABSENT, 1) = 0;
for j = 1:nBins
    score(startIdx(j), 1) = emissionPresent_dB(j, 1) - opt.onsetCost_dB;
    backptr(startIdx(j), 1) = ABSENT;  % frame 1 has no real predecessor
end

%% Frames 2..nFrames
for t = 2:nFrames
    prevScoreAbsent = score(ABSENT, t-1);
    prevScoreStart  = score(2:(nBins+1), t-1);                          % nBins x 1
    prevScorePair   = reshape(score((nBins+2):end, t-1), nBins, nBins).';  % prevScorePair(i,j) -- .' fixes reshape's column-major vs our i-slow/j-fast linear encoding

    % --- ABSENT at t: from ABSENT (free), or from any START/PAIR (pay offset cost) ---
    [bestFromStart, bestFromStartIdx] = max(prevScoreStart);
    [bestFromPairFlat, bestFromPairIdx] = max(prevScorePair(:));
    candidates = [prevScoreAbsent, bestFromStart - opt.offsetCost_dB, bestFromPairFlat - opt.offsetCost_dB];
    [score(ABSENT, t), which] = max(candidates);
    switch which
        case 1, backptr(ABSENT, t) = ABSENT;
        case 2, backptr(ABSENT, t) = startIdx(bestFromStartIdx);
        case 3
            [bi, bj] = ind2sub([nBins, nBins], bestFromPairIdx);
            backptr(ABSENT, t) = pairIdx(bi, bj);
    end

    % --- START(k) at t: only reachable from ABSENT at t-1 (fresh start) ---
    for k = 1:nBins
        score(startIdx(k), t) = prevScoreAbsent - opt.onsetCost_dB + emissionPresent_dB(k, t);
        backptr(startIdx(k), t) = ABSENT;
    end

    % --- PAIR(j,k) at t: from PAIR(i,j) [momentum-penalised] or START(j) [free, first velocity] ---
    for j = 1:nBins
        % Option B: from START(j) at t-1 -- establishes initial velocity (k-j) for free
        optionB = prevScoreStart(j);

        % Option A: from PAIR(i,j) at t-1 for the best i, for each candidate k
        % accel = (k-j) - (j-i), penalised quadratically
        rowScores = prevScorePair(:, j);  % nBins x 1, indexed by i
        for k = 1:nBins
            targetVel = k - j;
            impliedVel = j - (1:nBins)';  % velocity if predecessor was i, for all i
            accel = targetVel - impliedVel;
            optionAcandidates = rowScores - opt.accelPenalty * accel.^2;
            [optionA, bestI] = max(optionAcandidates);

            if optionA >= optionB
                score(pairIdx(j, k), t) = emissionPresent_dB(k, t) + optionA;
                backptr(pairIdx(j, k), t) = pairIdx(bestI, j);
            else
                score(pairIdx(j, k), t) = emissionPresent_dB(k, t) + optionB;
                backptr(pairIdx(j, k), t) = startIdx(j);
            end
        end
    end
end

%% Backtrack
[~, lastState] = max(score(:, end));
stateSeq = zeros(1, nFrames);
stateSeq(end) = lastState;
for t = nFrames:-1:2
    stateSeq(t-1) = backptr(stateSeq(t), t);
end
pathScore = max(score(:, end));

%% Decode state sequence -> freqTrack, presentMask
freqTrack = nan(1, nFrames);
presentMask = false(1, nFrames);
for t = 1:nFrames
    s = stateSeq(t);
    if s == ABSENT
        continue
    elseif s <= nBins + 1
        j = s - 1;
        freqTrack(t) = Fband(j);
        presentMask(t) = true;
    else
        idx = s - (nBins + 1);
        i = ceil(idx / nBins); %#ok<NASGU> % previous bin, not needed for output
        j = idx - (i-1)*nBins;  % current bin
        freqTrack(t) = Fband(j);
        presentMask(t) = true;
    end
end

end
