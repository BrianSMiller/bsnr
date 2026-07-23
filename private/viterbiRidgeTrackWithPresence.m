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
% Emission (how much a bin stands out from its own frame's average, after
% per-bin structural normalisation) is UNCHANGED from the earlier fix --
% that part was correct; this redesign only changes the TRANSITION
% structure, adding momentum on top of the existing emission model.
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
%   'binReferencePercentile' - default 50 (median). Per-bin structural
%       normalisation only -- not the presence signal itself.
%   'accelPenalty' - default 0.3. Cost per (bin/frame^2) of squared
%       acceleration. This is now the PRIMARY control on noise rejection
%       -- raise it to demand smoother, more physically plausible sweeps;
%       lower it if real calls with legitimately variable sweep rate are
%       being rejected as "too jumpy." Replaces maxJumpHzPerFrame/
%       jumpPenaltyShape from the previous version -- raw jump magnitude
%       is no longer penalised directly, only CHANGE in the implied rate.
%   'onsetCost_dB' - default 6. One-time cost, ABSENT->START.
%   'offsetCost_dB' - default 3. One-time cost, (START or PAIR)->ABSENT.
%
% OUTPUT
%   freqTrack    1 x nFrames, tracked frequency (Hz) where PRESENT
%                (START or PAIR), NaN where ABSENT
%   presentMask  1 x nFrames, logical
%   pathScore    scalar, cumulative score (not comparable across clips)
%   emissionPresent_dB  nBins x nFrames, the actual within-frame
%                peakiness matrix the tracker scores against -- pass this
%                (and Fband) to plotRidgeTrack to see what the algorithm
%                is actually looking at, rather than the raw spectrogram.
%   Fband        the frequency axis (Hz) matching emissionPresent_dB's
%                rows (i.e. F restricted to searchBand_Hz) -- needed to
%                plot the emission matrix with correct frequency labels.
%
% NOT YET RUN against real or synthetic data -- this is a genuine
% structural redesign, not a parameter change, and the pair-state
% bookkeeping (index encoding/decoding, backtracking through three state
% tiers) is exactly the kind of thing that risks an off-by-one bug
% without execution to check against. Re-run
% test_viterbiRidgeTrackWithPresence_synthetic.m (unchanged -- same
% input/output interface) as the first check, before anything else.
%
% B. Miller, AAD, 2026 (state-space/momentum design), drafted with Claude

p = inputParser;
addParameter(p, 'binReferencePercentile', 50, @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 100);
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

%% Emission: within-frame peakiness (unchanged from the earlier fix)
binRef = prctile(Sband, opt.binReferencePercentile, 2);
normPower_dB = 10*log10(Sband + eps) - 10*log10(binRef + eps);
frameMean_dB = mean(normPower_dB, 1);
emissionPresent_dB = normPower_dB - frameMean_dB;  % nBins x nFrames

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
