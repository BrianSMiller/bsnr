function result = runSyntheticRidgeTest(sweepAmplitude, varargin)
% runSyntheticRidgeTest  Build a known synthetic chirp-in-noise fixture,
% run it through the REAL pipeline (computeSpectrogramWindow's actual
% audioread path, then viterbiRidgeTrackWithPresence, then
% deriveBoundsFromPresenceTrack), and return everything needed to either
% inspect one run in detail or tabulate results across a parameter sweep.
%
% Extracted from test_viterbiRidgeTrackWithPresence_synthetic.m so the
% fixture-building logic has ONE source of truth, used by both the
% single-condition test and any systematic sweep (e.g. over accelPenalty)
% -- duplicating this across scripts would drift out of sync exactly like
% the earlier gradcam_trim/rCNN loaders would have if not shared.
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
%   'fs', 'f0', 'f1', 'callDur_s', 'pad_s', 'searchBand' - fixture
%       parameters, defaults match test_viterbiRidgeTrackWithPresence_synthetic.m
%   'winLen_s', 'overlapPrc' - passed through to computeSpectrogramWindow
%       (defaults 0.5, 85 -- computeSpectrogramWindow's own defaults).
%       Higher overlapPrc means more temporally-correlated noise between
%       neighbouring frames, which can itself sustain spuriously smooth
%       "present" runs independent of any emission/acceleration tuning --
%       vary this to check whether STFT overlap is a leakage driver in
%       its own right, not just accelPenalty/globalReferencePercentile.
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

trueT0 = opt.pad_s;
trueTEnd = opt.pad_s + opt.callDur_s;
trueFLow = min(opt.f0, opt.f1);
trueFHigh = max(opt.f0, opt.f1);

%% Build synthetic audio: [noise, sweep, noise]
t = (0:1/opt.fs:opt.callDur_s)';
sweep = sweepAmplitude * chirp(t, opt.f0, opt.callDur_s, opt.f1);

noiseRMS = 1.0;
padSamples = round(opt.pad_s * opt.fs);
noiseBefore = noiseRMS * randn(padSamples, 1);
noiseAfter = noiseRMS * randn(padSamples, 1);
sweepNoise = noiseRMS * randn(length(sweep), 1);

audioData = [noiseBefore; sweep + sweepNoise; noiseAfter];

%% Write to a real temp wav file (same convention as bsnr_gallery's audioToFixture)
tmpDir = tempname();
mkdir(tmpDir);
wavPath = fullfile(tmpDir, 'synthetic_test.wav');
peak = max(abs(audioData));
if peak > 0
    audioData = audioData * (0.9 / peak);
end
audiowrite(wavPath, audioData, opt.fs);

%% Run the actual pipeline
loosePadding = 2;
[S, F, T] = computeSpectrogramWindow(wavPath, trueT0 - loosePadding, trueTEnd + loosePadding, ...
    'padding_s', 0, 'winLen_s', opt.winLen_s, 'overlapPrc', opt.overlapPrc);

[freqTrack, presentMask, pathScore, emissionPresent_dB, Fband] = ...
    viterbiRidgeTrackWithPresence(S, F, opt.searchBand, trackerParams{:});

bounds = deriveBoundsFromPresenceTrack(T, freqTrack, presentMask);

rmdir(tmpDir, 's');

%% Package result
result.trueT0 = trueT0;
result.trueTEnd = trueTEnd;
result.trueFLow = trueFLow;
result.trueFHigh = trueFHigh;
result.bounds = bounds;
result.fracFramesPresent = sum(presentMask) / numel(presentMask);
result.freqTrack = freqTrack;
result.presentMask = presentMask;
result.pathScore = pathScore;
result.emissionPresent_dB = emissionPresent_dB;
result.Fband = Fband;
result.S = S;
result.F = F;
result.T = T;

end
