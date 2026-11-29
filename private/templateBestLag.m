function [lag, score, scores] = templateBestLag(S, template, cropStart, maxLag)
% Lag (frames) that best matches a crop of S to a template.
%
% The crop is template-sized, starting at column cropStart + lag of S
% (columns outside S count as zero, as in callign/align.py crop). Every lag
% from -maxLag to maxLag is scored by Pearson correlation with the
% template; the first lag with the highest score is returned.
%
% INPUTS
%   S         band rows of the spectrogram (rows x frames)
%   template  rows x L
%   cropStart column of S where the crop starts at lag zero (1-based)
%   maxLag    largest lag searched either side (frames)
%
% See also templateAnnotation, templateSpectrogram

[nRows, L] = size(template);
if size(S, 1) ~= nRows
    error('bsnr:templateBestLag:rows', ...
        'Spectrogram band has %d rows; the template has %d.', size(S, 1), nRows);
end

b  = template(:) - mean(template(:));
bb = sum(b.^2);
lags   = -maxLag:maxLag;
scores = zeros(size(lags));
nCols  = size(S, 2);
for j = 1:numel(lags)
    first = cropStart + lags(j);
    C = zeros(nRows, L);
    lo = max(first, 1);
    hi = min(first + L - 1, nCols);
    if hi >= lo
        C(:, (lo:hi) - first + 1) = S(:, lo:hi);
    end
    a = C(:) - mean(C(:));
    d = sqrt(sum(a.^2) * bb);
    if d > 0
        scores(j) = sum(a .* b) / d;
    end
end
[score, k] = max(scores);
lag = lags(k);

end
