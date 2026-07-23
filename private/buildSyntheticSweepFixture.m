function fixture = buildSyntheticSweepFixture(sweepAmplitude, varargin)
% buildSyntheticSweepFixture  Build a known synthetic chirp-in-noise
% fixture and run it through the REAL computeSpectrogramWindow audioread
% path, returning the resulting spectrogram plus ground truth.
%
% EXTRACTED (2026-07-23) from runSyntheticRidgeTest.m so the fixture
% itself has ONE source of truth shared by BOTH tracker architectures
% (viterbiRidgeTrackWithPresence's grid Viterbi and
% viterbiKalmanPresenceTrack's switching Kalman filter) -- letting
% runSyntheticRidgeTest.m duplicate this for a second tracker would risk
% exactly the drift its own docstring already warns against.
%
% USAGE:
%   fixture = buildSyntheticSweepFixture(1.0)  % moderate SNR, defaults
%   fixture = buildSyntheticSweepFixture(0.0, 'searchBand', [40 100])  % noise only
%
% INPUT
%   sweepAmplitude - scales the embedded chirp relative to fixed noiseRMS=1.0
%                    (0 = noise only)
%
% OPTIONAL NAME-VALUE ARGUMENTS
%   'fs', 'f0', 'f1', 'callDur_s', 'pad_s', 'searchBand', 'winLen_s',
%   'overlapPrc' -- fixture/spectrogram parameters, same defaults as
%   runSyntheticRidgeTest.m previously had inline.
%
% OUTPUT
%   fixture  struct: trueT0, trueTEnd, trueFLow, trueFHigh, searchBand,
%            S, F, T
%
% B. Miller, AAD, 2026

p = inputParser;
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

rmdir(tmpDir, 's');

fixture.trueT0 = trueT0;
fixture.trueTEnd = trueTEnd;
fixture.trueFLow = trueFLow;
fixture.trueFHigh = trueFHigh;
fixture.searchBand = opt.searchBand;
fixture.S = S;
fixture.F = F;
fixture.T = T;

end
