function bounds = deriveBoundsFromPresenceTrack(T, freqTrack, presentMask, varargin)
% deriveBoundsFromPresenceTrack  Derive t0/tEnd/fLow/fHigh from
% viterbiRidgeTrackWithPresence's output. Unlike the old (removed)
% deriveTightBounds, this is legitimate: presentMask is a genuinely
% inferred latent state (from the switching-state model), not a post-hoc
% threshold applied to a track that was structurally forced to span the
% whole window regardless of whether a call was really there.
%
% USAGE:
%   bounds = deriveBoundsFromPresenceTrack(T, freqTrack, presentMask)
%   bounds = deriveBoundsFromPresenceTrack(..., 'takeLongestRun', true)
%
% INPUT
%   T            time vector (s), from computeSpectrogramWindow
%   freqTrack    from viterbiRidgeTrackWithPresence (NaN where absent)
%   presentMask  from viterbiRidgeTrackWithPresence
%
% OPTIONAL NAME-VALUE ARGUMENTS
%   'takeLongestRun' - default true. If the inferred state switches
%       PRESENT->ABSENT->PRESENT within the window (e.g. two separate
%       calls, or a genuine mid-call dropout the onset/offset costs
%       didn't bridge), take only the longest contiguous PRESENT run
%       rather than spanning from the first present frame to the last.
%       Set false to instead span first-to-last present frame regardless
%       of gaps -- only sensible if you specifically expect one call with
%       tolerable internal dropouts, not multiple distinct calls in view.
%   'percentiles' - [low high] for fLow/fHigh, default [5 95]
%
% OUTPUT
%   bounds  struct: t0, tEnd, fLow, fHigh, nFramesPresent, nFramesTotal
%
% B. Miller, AAD, 2026

p = inputParser;
addParameter(p, 'takeLongestRun', true, @islogical);
addParameter(p, 'percentiles', [5 95], @(x) numel(x) == 2);
parse(p, varargin{:});
opt = p.Results;

if ~any(presentMask)
    warning('deriveBoundsFromPresenceTrack:neverPresent', ...
        'Model inferred ABSENT for every frame in this window -- no call detected here at all. Returning NaN bounds; check onsetCost_dB (may be too high) or whether this detection is a false positive.');
    bounds = struct('t0', NaN, 'tEnd', NaN, 'fLow', NaN, 'fHigh', NaN, ...
        'nFramesPresent', 0, 'nFramesTotal', numel(presentMask));
    return
end

if opt.takeLongestRun
    runs = diff([0, presentMask, 0]);
    runStarts = find(runs == 1);
    runEnds = find(runs == -1) - 1;
    runLengths = runEnds - runStarts + 1;
    [~, longestIdx] = max(runLengths);
    retainedFrames = runStarts(longestIdx):runEnds(longestIdx);
else
    retainedFrames = find(presentMask, 1, 'first'):find(presentMask, 1, 'last');
end

if numel(retainedFrames) < 2
    % A single retained frame gives t0==tEnd and fLow==fHigh by
    % construction (T(k):T(k) is one point; prctile of one value at any
    % percentile returns that value) -- zero duration and zero bandwidth,
    % not a genuine measurement. Both are perfectly finite, so callers
    % checking isfinite(t0)/isfinite(tEnd) alone (as snrEstimateImpl does
    % when deciding boundsRefined) would silently accept this as a
    % trustworthy result. Route it through the same NaN-bounds path as
    % the never-present case instead, so it's correctly treated as no
    % detection rather than a degenerate one.
    warning('deriveBoundsFromPresenceTrack:degenerateRun', ...
        ['Longest inferred PRESENT run is only %d frame(s) -- t0==tEnd and ' ...
         'fLow==fHigh would result by construction (zero duration/bandwidth), ' ...
         'not a genuine measurable call. Treating as no-detection, same as ' ...
         'the never-present case, rather than returning degenerate-but-finite ' ...
         'bounds that pass isfinite() checks downstream. Check onsetCost_dB/ ' ...
         'meanPresentDuration_frames if this happens often.'], ...
        numel(retainedFrames));
    bounds = struct('t0', NaN, 'tEnd', NaN, 'fLow', NaN, 'fHigh', NaN, ...
        'nFramesPresent', sum(presentMask), 'nFramesTotal', numel(presentMask));
    return
end

bounds.t0 = T(retainedFrames(1));
bounds.tEnd = T(retainedFrames(end));
bounds.fLow = prctile(freqTrack(retainedFrames), opt.percentiles(1));
bounds.fHigh = prctile(freqTrack(retainedFrames), opt.percentiles(2));
bounds.nFramesPresent = sum(presentMask);
bounds.nFramesTotal = numel(presentMask);

end
