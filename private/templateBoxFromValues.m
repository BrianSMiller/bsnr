function box = templateBoxFromValues(values, freq_Hz, step_s, level)
% A template's box at a level, by callign's rule (callign/boxes.py).
%
% Time: first to last frame whose level summed over frequency is at least
% `level` of its peak. Frequency: the unbroken run of rows around the peak
% whose level summed over time is at least `level` of its peak, so energy
% at the band edge does not widen it.
%
% OUTPUT
%   box  [t0_s tEnd_s fLow fHigh]: seconds from the crop start (the centre
%        of its first frame), and Hz
%
% See also templateAnnotation, readTemplateFile

timeProfile = sum(values, 1);
on = timeProfile >= level * max(timeProfile);
i0 = find(on, 1, 'first');
i1 = find(on, 1, 'last');

freqProfile = sum(values, 2);
on = freqProfile >= level * max(freqProfile);
[~, k] = max(freqProfile);
lo = k;
hi = k;
while lo > 1 && on(lo - 1)
    lo = lo - 1;
end
while hi < numel(on) && on(hi + 1)
    hi = hi + 1;
end

box = [(i0 - 1) * step_s, i1 * step_s, freq_Hz(lo), freq_Hz(hi)];

end
