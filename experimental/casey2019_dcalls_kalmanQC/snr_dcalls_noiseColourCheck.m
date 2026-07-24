%% Diagnostic: is there a systematic low-frequency noise bias in this clip?
% Plots median power per frequency bin across time, over the SAME loose
% window fed to the trackers -- if ocean noise is pink/brown, this should
% show a clear downward slope from low to high frequency, unrelated to
% the call. Uses the annotLoose table already built by the pilot script.

[audio, ~, fileInfo] = getAudioFromFiles(wavFolderInfo(annotLoose.soundFolder{1}), ...
    annotLoose.t0, annotLoose.tEnd, channel=annotLoose.channel);
fs = fileInfo(1).sampleRate;

nfft     = 2^nextpow2(round(0.5*fs));   % ~0.5s window, matches bsnr's typical default
nOverlap = round(nfft*0.85);
[S,F,~]  = spectrogram(audio - mean(audio), nfft, nOverlap, nfft, fs);
P_dB     = 10*log10(abs(S).^2 + eps);

fIx       = F >= annotLoose.freq(1) & F <= annotLoose.freq(2);
medPerBin = median(P_dB(fIx,:), 2);

figure('Name', 'Noise colour check');
plot(F(fIx), medPerBin, 'o-');
xlabel('Frequency (Hz)'); ylabel('Median power (dB)');
title(sprintf('Row %d: median power per bin, loose window [%.0f %.0f] Hz', ...
    PICK_ROW, annotLoose.freq(1), annotLoose.freq(2)));
grid on;

pFit = polyfit(F(fIx), medPerBin, 1);
fprintf('Noise colour slope: %.2f dB per 10 Hz across [%.0f %.0f] Hz\n', ...
    pFit(1)*10, annotLoose.freq(1), annotLoose.freq(2));
