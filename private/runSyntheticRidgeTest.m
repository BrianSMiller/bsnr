function result = runSyntheticRidgeTest(sweepAmplitude, varargin)
% runSyntheticRidgeTest  Build a known synthetic chirp-in-noise fixture,
% run it through viterbiRidgeTrackWithPresence (the grid-Viterbi
% momentum tracker) then deriveBoundsFromPresenceTrack, and return
% everything needed to either inspect one run in detail or tabulate
% results across a parameter sweep.
%
% Fixture-building itself lives in buildSyntheticSweepFixture.m (shared
% with viterbiKalmanPresenceTrack's own comparison script,
% compareTrackers_synthetic.m) -- this function is now just that fixture
% plus this ONE tracker's own call and packaging.
%
% USAGE:
%   result = runSyntheticRidgeTest(1.0)  % moderate SNR, all other defaults
%   result = runSyntheticRidgeTest(1.0, 'accelPenalty', 0.5)
%
% INPUT
%   sweepAmplitude - scales the embedded chirp relative to fixed noiseRMS=1.0
%                    (0 = noise only, matching test script's conditions)
%
% OPTIONAL NAME-VALUE ARGUMENTS
%   'fs', 'f0', 'f1', 'callDur_s', 'pad_s', 'searchBand', 'winLen_s',
%   'overlapPrc' - fixture parameters, passed through to
%       buildSyntheticSweepFixture.m
%   Any other name-value pair is passed through to
%       viterbiRidgeTrackWithPresence (e.g. 'accelPenalty', 'onsetCost_dB')
%
% OUTPUT
%   result  struct with fields:
%     trueT0, trueTEnd, trueFLow, trueFHigh   -- known ground truth
%     bounds                                   -- from deriveBoundsFromPresenceTrack
%     fracFramesPresent
%     freqTrack, presentMask, pathScore
%     emissionPresent_dB, Fband, S, F, T       -- for optional plotting
%
% B. Miller, AAD, 2026

p = inputParser;
p.KeepUnmatched = true;  % pass anything unrecognised through to the tracker
addParameter(p, 'fs', 250);
addParameter(p, 'f0', 100);
addParameter(p, 'f1', 50);
addParameter(p, 'callDur_s', 3);
addParameter(p, 'pad_s', 3);
addParameter(p, 'searchBand', [30 110]);
addParameter(p, 'winLen_s', 0.5);
addParameter(p, 'overlapPrc', 85);
parse(p, varargin{:});
opt = p.Results;
trackerParams = [fieldnames(p.Unmatched), struct2cell(p.Unmatched)]';
trackerParams = trackerParams(:)';

fixture = buildSyntheticSweepFixture(sweepAmplitude, ...
    'fs', opt.fs, 'f0', opt.f0, 'f1', opt.f1, 'callDur_s', opt.callDur_s, ...
    'pad_s', opt.pad_s, 'searchBand', opt.searchBand, ...
    'winLen_s', opt.winLen_s, 'overlapPrc', opt.overlapPrc);

[freqTrack, presentMask, pathScore, emissionPresent_dB, Fband] = ...
    viterbiRidgeTrackWithPresence(fixture.S, fixture.F, fixture.searchBand, trackerParams{:});

bounds = deriveBoundsFromPresenceTrack(fixture.T, freqTrack, presentMask);

%% Package result
result.trueT0 = fixture.trueT0;
result.trueTEnd = fixture.trueTEnd;
result.trueFLow = fixture.trueFLow;
result.trueFHigh = fixture.trueFHigh;
result.bounds = bounds;
result.fracFramesPresent = sum(presentMask) / numel(presentMask);
result.freqTrack = freqTrack;
result.presentMask = presentMask;
result.pathScore = pathScore;
result.emissionPresent_dB = emissionPresent_dB;
result.Fband = Fband;
result.S = fixture.S;
result.F = fixture.F;
result.T = fixture.T;

end
