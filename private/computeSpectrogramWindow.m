function [S, F, T] = computeSpectrogramWindow(wavPath, t0, tEnd, varargin)
% computeSpectrogramWindow  Extract a spectrogram covering a detection's
% loose bounds PLUS padding.
%
% REVISED AGAIN (2026-07-23): generous padding is legitimate once again,
% but only when paired with viterbiRidgeTrackWithPresence (the switching
% ABSENT/PRESENT tracker) rather than plain viterbiRidgeTrack. The plain
% tracker cannot say "no call here", so padding just gave it more room to
% wander into noise. The presence-aware tracker CAN say "no call here",
% so padding now serves its original intended purpose: giving the model
% enough context to correctly infer where the real call starts and ends
% within a loose window.
%
% USAGE:
%   [S, F, T] = computeSpectrogramWindow(wavPath, t0, tEnd)
%   [S, F, T] = computeSpectrogramWindow(..., 'padding_s', 2)
%
% INPUT
%   wavPath    full path to wav file
%   t0, tEnd   loose detection bounds (seconds, within-file offset) --
%              e.g. Koogu's original fixed-band bounds, NOT necessarily
%              pre-trimmed by trimAnnotation for this use case.
%
% OPTIONAL NAME-VALUE ARGUMENTS
%   padding_s   seconds added to BOTH sides of [t0, tEnd] (default 2 --
%       gives the presence-aware tracker room to find the true edges;
%       tune based on whether real calls are getting cut off at the
%       window edge, which would mean padding is too small)
%   winLen_s    STFT window length, seconds (default 0.5)
%   overlapPrc  STFT window overlap, percent (default 85)
%
% OUTPUT
%   S  power spectrogram, freq bins x time frames
%   F  frequency vector (Hz)
%   T  REAL time vector (s), same within-file offset convention as t0/tEnd
%
% B. Miller, AAD, 2026

p = inputParser;
addParameter(p, 'padding_s', 2, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'winLen_s', 0.5, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'overlapPrc', 85, @(x) isnumeric(x) && isscalar(x));
parse(p, varargin{:});
opt = p.Results;

info = audioinfo(wavPath);
fs = info.SampleRate;

winStart_s = max(0, t0 - opt.padding_s);
winEnd_s = min(info.Duration, tEnd + opt.padding_s);

startSample = round(winStart_s * fs) + 1;
endSample = round(winEnd_s * fs);
audio = audioread(wavPath, [startSample, endSample]);

winLen_samp = round(opt.winLen_s * fs);
overlap_samp = round(winLen_samp * opt.overlapPrc / 100);
[Sc, F, Tframes] = spectrogram(audio, hamming(winLen_samp), overlap_samp, winLen_samp, fs);

S = abs(Sc).^2;
T = Tframes(:)' + winStart_s;

end
