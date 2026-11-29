function [f, t, S] = templateSpectrogram(x, fs, nperseg, hop)
% Spectrogram matching callign's (callign/spectro.py), noise floor removed.
%
% scipy.signal.spectrogram with its defaults, then 10*log10 and floor
% removal: periodic Hann window, each segment's mean removed before the
% FFT, one-sided power spectral density, nfft = nperseg, frame times at
% frame centres (the first at nperseg/2/fs). Then each frequency's median
% over the clip is subtracted and negatives are set to zero.
%
% MATLAB's spectrogram differs on two of these (symmetric window, no mean
% removal), and either moves the lags, so the frames are made here.
%
% OUTPUTS
%   f  frequencies (Hz), column
%   t  frame centre times (s from the first sample), row
%   S  dB above each frequency's median, negatives zero (frequency x time)
%
% See also templateAnnotation

x = double(x(:));
nFrames = floor((numel(x) - nperseg) / hop) + 1;
if nFrames < 1
    error('bsnr:templateSpectrogram:short', ...
        'Clip of %d samples is shorter than one %d-sample frame.', numel(x), nperseg);
end

w   = 0.5 - 0.5 * cos(2 * pi * (0:nperseg-1)' / nperseg);   % periodic Hann
idx = (1:nperseg)' + hop * (0:nFrames-1);                   % samples x frames
F   = x(idx);
F   = (F - mean(F, 1)) .* w;

P = abs(fft(F, nperseg, 1)).^2 / (fs * sum(w.^2));          % density scaling
nKeep = floor(nperseg / 2) + 1;
P = P(1:nKeep, :);
if mod(nperseg, 2) == 0
    P(2:end-1, :) = 2 * P(2:end-1, :);                     % one-sided, Nyquist once
else
    P(2:end, :) = 2 * P(2:end, :);
end

S = 10 * log10(P + 1e-20);
S = max(S - median(S, 2), 0);
f = (0:nKeep-1)' * fs / nperseg;
t = (nperseg / 2 + hop * (0:nFrames-1)) / fs;

end
