function [rmsSignal, rmsNoise, noiseVar, methodData] = dispatchSnrMethod( ...
    sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, calibration, snrType, ridgeParams)
% dispatchSnrMethod  Route to the SNR method implementation named by
% snrType, given already-extracted signal/noise audio and spectrogram
% parameters.
%
% EXTRACTED (2026-07-24) from snrEstimateImpl.m's inline switch, so it can
% be called from two places without duplicating the method table: (1)
% snrEstimateImpl's own top-level dispatch, and (2) snrKalmanRidge's
% generic fallback (params.fallbackMode names any OTHER snrType to fall
% back to on dropout, using this same table rather than a bespoke
% hand-rolled fallback implementation).
%
% INPUT
%   sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq  -- same
%       convention as every individual snr*.m method file
%   calibration   calibration metadata struct, or [] for none
%   snrType       method name, e.g. 'spectrogram', 'ridge', 'momentumRidge'
%   ridgeParams   struct passed through to ridge/momentumRidge/
%                 kalmanRidge/synchrosqueeze (ignored by other methods)
%
% OUTPUT: same as any individual snr*.m method file
%
% B. Miller, AAD, 2026

switch snrType
    case 'spectrogram'
        [rmsSignal, rmsNoise, noiseVar, methodData] = snrSpectrogram( ...
            sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, calibration);

    case 'spectrogramSlices'
        [rmsSignal, rmsNoise, noiseVar, methodData] = snrSpectrogramSlices( ...
            sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, calibration);

    case 'quantiles'
        % quantiles operates on the signal window only — no noise window
        [rmsSignal, rmsNoise, noiseVar, methodData] = snrQuantiles( ...
            sigAudio, nfft, nOverlap, sampleRate, freq, calibration);

    case 'nist'
        [rmsSignal, rmsNoise, noiseVar, methodData] = snrHistogram( ...
            sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, calibration);

    case 'timeDomain'
        [rmsSignal, rmsNoise, noiseVar, methodData] = ...
            snrTimeDomain(sigAudio, noiseAudio, freq, sampleRate, calibration);

    case 'ridge'
        [rmsSignal, rmsNoise, noiseVar, methodData] = snrRidge( ...
            sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, ...
            calibration, ridgeParams);

    case 'momentumRidge'
        [rmsSignal, rmsNoise, noiseVar, methodData] = snrMomentumRidge( ...
            sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, ...
            calibration, ridgeParams);

    case 'kalmanRidge'
        [rmsSignal, rmsNoise, noiseVar, methodData] = snrKalmanRidge( ...
            sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, ...
            calibration, ridgeParams);

    case 'synchrosqueeze'
        [rmsSignal, rmsNoise, noiseVar, methodData] = snrSynchrosqueeze( ...
            sigAudio, noiseAudio, nfft, nOverlap, sampleRate, freq, ...
            calibration, ridgeParams);

    otherwise
        error('snrEstimate:unknownSnrType', ...
            'Unknown snrType ''%s''.', snrType);
end

end
