function [snr, rmsSignal, rmsNoise, noiseVar, fileInfo, resolvedParams] = snrEstimate(annot, varargin)
% Measure the signal-to-noise ratio (SNR) of one or more acoustic detections.
%
% Accepts either a params struct (legacy) or name-value pairs:
%
%   result = snrEstimate(annot)
%   result = snrEstimate(annot, 'snrType', 'spectrogramSlices', 'freq', [25 29])
%   result = snrEstimate(annot, params)   % legacy struct syntax
%
% Always returns a result table — even for a single annotation.
%
% OUTPUTS
%   snr            Result table with columns:
%                    snr, signalRMSdB, noiseRMSdB, noiseVar
%                  When calibration is provided, also:
%                    signalBandLevel_dBuPa, noiseBandLevel_dBuPa
%                  Always also (2026-07-24):
%                    t0, tEnd, duration, freq, boundsRefined
%                  t0/tEnd/duration/freq are the method's RECOVERED bounds
%                  for methods with a bounds-refinement concept
%                  (momentumRidge, kalmanRidge) when boundsRefined==true;
%                  otherwise these pass through the ORIGINAL annotation's
%                  own bounds unchanged (boundsRefined==false). Same
%                  output convention as trimAnnotation (t0/tEnd/duration/
%                  freq updated, a boolean flag column -- trimApplied
%                  there, boundsRefined here) so downstream tools that
%                  already consume trimAnnotation's output can consume
%                  this the same way.
%   rmsSignal      [] (use snr.signalRMSdB)
%   rmsNoise       [] (use snr.noiseRMSdB)
%   noiseVar       [] (use snr.noiseVar)
%   fileInfo       [] 
%   resolvedParams Parameter struct with all defaults and derived values
%                  filled in (including computed nfft). Record alongside
%                  results for reproducibility.
%
% For full parameter documentation:
%   help snrEstimateImpl
%
% See also snrEstimateImpl, trimAnnotation, bsnr

% Convert legacy struct input to name-value pairs
if numel(varargin) == 1 && isstruct(varargin{1})
    s        = varargin{1};
    fields   = fieldnames(s);
    vals     = struct2cell(s);
    nv       = [fields, vals]';
    varargin = nv(:)';
end

[snr, rmsSignal, rmsNoise, noiseVar, fileInfo, resolvedParams] = ...
    snrEstimateImpl(annot, varargin{:});
end
