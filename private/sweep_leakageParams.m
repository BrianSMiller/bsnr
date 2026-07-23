%% Diagnose WHICH mechanism drives noise-only presence leakage
% sweep_accelPenalty.m already showed that accelPenalty alone barely
% moves noiseOnly_fracPresent, and the 2026-07-23 global-noise-floor
% emission fix (viterbiRidgeTrackWithPresence.m) only took it from ~0.88
% to ~0.83 -- nowhere near the discrimination a working detector needs.
%
% Three DIFFERENT candidate mechanisms could each independently sustain
% spurious "present" runs in pure noise, and this script varies each one
% separately (not jointly -- see rationale below) against noiseOnly's
% fracFramesPresent, so we know which lever actually matters before
% tuning (or redesigning) further:
%
%   1. globalReferencePercentile -- does pushing the noise-floor
%      reference higher (fewer cells count as "above floor" at all)
%      meaningfully cut leakage, or is 75 already high enough that this
%      isn't the bottleneck?
%   2. onsetCost_dB / offsetCost_dB -- are these one-time costs simply
%      too cheap relative to how much cumulative emission a run of
%      merely-above-floor noise frames can rack up? (raising both
%      together, since a real call still needs to pay both once)
%   3. overlapPrc (STFT window overlap) -- neighbouring frames sharing
%      most of their samples means noise power is temporally CORRELATED
%      frame-to-frame, independent of any threshold or cost -- lower
%      overlap gives more independent noise draws per unit time, which
%      may on its own shorten how long a spurious "smooth" run can look
%      by chance, regardless of accelPenalty/emission tuning.
%
% Varying these ONE AT A TIME (not a full factorial) is deliberate: the
% goal here is attribution (which mechanism, if any, is the dominant
% lever) before spending effort tuning or combining them. A joint sweep
% would take longer to run and be harder to read for "which one mattered"
% -- do that as a follow-up only once we know which parameter(s) are
% worth combining.

BASELINE = struct('globalReferencePercentile', 75, 'onsetCost_dB', 6, ...
    'offsetCost_dB', 3, 'overlapPrc', 85, 'accelPenalty', 10);

sweeps = struct( ...
    'globalReferencePercentile', [50 60 70 75 80 90 95 99], ...
    'onsetCost_dB_and_offsetCost_dB', [3 6 10 15 20 30], ...  % scales both together, offset held at half of onset
    'overlapPrc', [0 25 50 75 85 90] ...
);

results = table();

for fieldName = fieldnames(sweeps)'
    sweepName = fieldName{1};
    sweepValues = sweeps.(sweepName);

    for v = 1:numel(sweepValues)
        val = sweepValues(v);
        params = BASELINE;
        switch sweepName
            case 'globalReferencePercentile'
                params.globalReferencePercentile = val;
            case 'onsetCost_dB_and_offsetCost_dB'
                params.onsetCost_dB = val;
                params.offsetCost_dB = val / 2;
            case 'overlapPrc'
                params.overlapPrc = val;
        end

        trackerArgs = {'accelPenalty', params.accelPenalty, ...
            'onsetCost_dB', params.onsetCost_dB, ...
            'offsetCost_dB', params.offsetCost_dB, ...
            'globalReferencePercentile', params.globalReferencePercentile};

        % Noise-only leakage (the thing we're trying to kill)
        rNoise = runSyntheticRidgeTest(0.0, 'overlapPrc', params.overlapPrc, trackerArgs{:});

        % High-SNR real-signal cost (make sure we're not just suppressing
        % everything, including real calls -- a "fix" that also tanks
        % High SNR's fracFramesPresent isn't a fix, it's just a stricter
        % blanket threshold)
        rHigh = runSyntheticRidgeTest(3.0, 'overlapPrc', params.overlapPrc, trackerArgs{:});

        results = [results; table({sweepName}, val, ...
            rNoise.fracFramesPresent, rHigh.fracFramesPresent, ...
            rHigh.fracFramesPresent - rNoise.fracFramesPresent, ...
            'VariableNames', {'sweptParam', 'value', ...
            'noiseOnly_fracPresent', 'highSNR_fracPresent', 'separation'})]; %#ok<AGROW>
    end
end

fprintf('\n=== Leakage attribution sweep (baseline: %s) ===\n', ...
    strjoin(cellfun(@(f) sprintf('%s=%g', f, BASELINE.(f)), fieldnames(BASELINE), 'uni', 0), ', '));
disp(results);

fprintf(['\nFor each sweptParam, look at whether noiseOnly_fracPresent drops\n' ...
    'toward 0 while separation (highSNR - noiseOnly) grows toward 1 -- that''s\n' ...
    'the signature of an actual fix. If noiseOnly_fracPresent barely moves\n' ...
    'across a parameter''s whole range, that parameter is NOT the bottleneck,\n' ...
    'regardless of what it does in principle -- move on to the next candidate\n' ...
    'rather than continuing to tune it. If EVERY parameter here fails to\n' ...
    'separate the two conditions, that is itself an informative result: it\n' ...
    'points at something structural in the state-space/transition design\n' ...
    'itself (e.g. a sustained constant-velocity run being free regardless of\n' ...
    'emission strength), not at any one parameter being mistuned.\n']);
