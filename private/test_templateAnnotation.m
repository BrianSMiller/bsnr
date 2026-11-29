function test_templateAnnotation()
% Tests for templateAnnotation.m (lives in private/ to build its template
% with templateSpectrogram, as test_snrMethods does).
%
% Fixture: a 10 min recording at 1 kHz with 63 sweeps (80 to 40 Hz, 1 s)
% at known times in white noise, each with an annotation box placed up to
% 0.6 s off the call. The template is the spectrogram of the same sweep,
% made at 250 Hz with callign's settings (32-point window, 2-point hop,
% 0.5 s lead, 3 s crop, 1.5 s largest lag, 3 s clip padding).
%
% Tests:
%   (1) New t0 against where the template box falls on the true call:
%       no bias (signed mean within one 8 ms frame), median error within
%       one frame, worst call within four. The scatter is real: a 0.128 s
%       window on 1 s sweeps gives a median near 5 ms and a worst call
%       near 20 ms, in a Python mirror of this test too. A bias of about a
%       frame would mean an off-by-one in the frame or clip timing.
%   (2) Every new box has the template box's duration and band
%   (3) originalT0/originalTEnd/originalFreq hold the input bounds
%   (4) A second run keeps the true originals, not the refined bounds,
%       and moves the boxes by no more than four frames
%   (5) Table in, table out; fLow/fHigh follow freq
%   (6) 'level' at the file's level gives the file's box; a higher level
%       gives a box no longer
%   (7) A box beyond the end of the recording keeps its bounds (NaN score)
%   (8) minScore above every score keeps every call's bounds
%   (9) A template whose settings and values disagree errors

fprintf('\n=== test_templateAnnotation ===\n');

fsFile = 1000;  fsT = 250;  nperseg = 32;  hop = 2;  step = hop / fsT;
pad = 3;  pre = 0.5;  len = 3;  maxLag = 1.5;  band = [25 125];
frames = @(s) round(s / step);
sweepAt = @(fs) sin(2*pi*(80*(0:fs-1)'/fs + 0.5*(40-80)*((0:fs-1)'/fs).^2)) ...
    .* hann(fs);

%% Template: the clean sweep, 3 s into an 8 s clip at 250 Hz
rng(7);
clip = 1e-3 * randn(8 * fsT, 1);
callStart = 3.0;
i0 = round(callStart * fsT) + 1;
clip(i0:i0 + fsT - 1) = clip(i0:i0 + fsT - 1) + sweepAt(fsT);
[f, t, S] = templateSpectrogram(clip, fsT, nperseg, hop);
rows = f >= band(1) & f <= band(2);
[~, k0] = min(abs(t - (callStart - pre)));
L = frames(len);
values = S(rows, k0:k0 + L - 1);
callInCrop = callStart - t(k0);        % sweep start, s after the crop start
box = templateBoxFromValues(values, f(rows), step, 0.25);

d = struct();
d.formatVersion = 1;
d.name = 'test_sweep';
d.callType = 'sweep';
d.clips = struct('fs_Hz', fsT, 'pad_s', pad);
d.spectrogram = struct('fs_Hz', fsT, 'nperseg', nperseg, 'hop', hop);
d.alignment = struct('band_Hz', band, 'pre_frames', frames(pre), ...
    'length_frames', L, 'maxLag_frames', frames(maxLag));
d.axes = struct('time_s', (0:L-1) * step, 'freq_Hz', f(rows)');
d.values = values;
d.box = struct('t0_s', box(1), 'tEnd_s', box(2), 'freq_Hz', box(3:4), ...
    'level', 0.25, 'rule', 'callign boxes.py');
d.mask = [];
templateFile = [tempname() '.json'];
fid = fopen(templateFile, 'w');
fprintf(fid, '%s', jsonencode(d));
fclose(fid);
cleanTemplate = onCleanup(@() delete(templateFile));

%% Recording and annotations
tmpDir = tempname();
mkdir(tmpDir);
cleanAudio = onCleanup(@() rmdir(tmpDir, 's'));
fileStart = datenum(2026, 1, 1);
x = 0.05 * randn(600 * fsFile, 1);
starts = 10:9:570;
for s = starts
    j = round(s * fsFile) + 1;
    x(j:j + fsFile - 1) = x(j:j + fsFile - 1) + 0.5 * sweepAt(fsFile);
end
audiowrite(fullfile(tmpDir, [datestr(fileStart, 'yyyy-mm-dd_HH-MM-SS') '.wav']), ...
    x / max(abs(x)) * 0.9, fsFile);

n = numel(starts);
offsets = 1.2 * rand(1, n) - 0.6;
annots = struct([]);
for i = 1:n
    annots(i).soundFolder = tmpDir;
    annots(i).t0       = fileStart + (starts(i) + offsets(i)) / 86400;
    annots(i).tEnd     = annots(i).t0 + 1.2 / 86400;
    annots(i).duration = 1.2;
    annots(i).freq     = [30 90];
    annots(i).channel  = 1;
end
expectedT0 = fileStart + (starts(:) - callInCrop + box(1)) / 86400;

%% (1) New t0 lands where the template box falls on the true call
fprintf('--- (1) t0 placed on the true call, without bias ---\n');
out = templateAnnotation(annots, templateFile, 'parallelThreshold', Inf);
err_s = ([out.t0]' - expectedT0) * 86400;
assert(all([out.boundsRefined]), 'Every call should be refined');
assert(abs(mean(err_s)) <= step, ...
    't0 biased by %.1f ms (more than one frame): check frame and clip timing', ...
    1000 * mean(err_s));
assert(median(abs(err_s)) <= step, ...
    'Median t0 error %.1f ms exceeds one frame', 1000 * median(abs(err_s)));
assert(max(abs(err_s)) <= 4 * step + 1e-9, ...
    'Largest t0 error %.1f ms exceeds four frames', 1000 * max(abs(err_s)));
fprintf('  [PASS] bias %+.1f ms, median %.1f ms, largest %.1f ms (frame %.0f ms)\n', ...
    1000 * mean(err_s), 1000 * median(abs(err_s)), 1000 * max(abs(err_s)), 1000 * step);

%% (2) Same box size for every call
fprintf('--- (2) every box has the template box''s duration and band ---\n');
assert(all(abs([out.duration] - (box(2) - box(1))) < 1e-4), 'Durations differ');
assert(all(reshape([out.freq], 2, [])' == box(3:4), 'all'), 'Bands differ');
fprintf('  [PASS] %.3f s, %g to %g Hz\n', box(2) - box(1), box(3), box(4));

%% (3) Originals kept
fprintf('--- (3) original bounds kept ---\n');
assert(isequal([out.originalT0], [annots.t0]), 'originalT0 should be the input t0');
assert(isequal([out.originalTEnd], [annots.tEnd]), 'originalTEnd should be the input tEnd');
assert(isequal(vertcat(out.originalFreq), vertcat(annots.freq)), 'originalFreq should be the input freq');
fprintf('  [PASS] originalT0/originalTEnd/originalFreq hold the input bounds\n');

%% (4) A second run does not replace the originals
fprintf('--- (4) second run keeps the true originals ---\n');
out2 = templateAnnotation(out, templateFile, 'parallelThreshold', Inf);
assert(isequal([out2.originalT0], [annots.t0]), 'Second run replaced originalT0');
assert(max(abs([out2.t0] - [out.t0])) * 86400 <= 4 * step + 1e-9, ...
    'Second run moved the boxes by more than four frames');
fprintf('  [PASS] originals unchanged after a second run\n');

%% (5) Table in, table out
fprintf('--- (5) table in, table out ---\n');
tab = struct2table(annots);
tab.fLow  = tab.freq(:, 1);
tab.fHigh = tab.freq(:, 2);
outTab = templateAnnotation(tab, templateFile, 'parallelThreshold', Inf);
assert(istable(outTab), 'Table input should give a table');
assert(max(abs(outTab.t0 - [out.t0]')) < 1e-12, 'Table and struct results differ');
assert(all(outTab.fLow == box(3)) && all(outTab.fHigh == box(4)), 'fLow/fHigh not in step with freq');
assert(all(ismember({'templateName', 'templateLag_s', 'templateScore'}, ...
    outTab.Properties.VariableNames)), 'Missing template columns');
fprintf('  [PASS] table out, fLow/fHigh follow freq\n');

%% (6) level option
fprintf('--- (6) level option ---\n');
outSame = templateAnnotation(annots, templateFile, 'level', 0.25, 'parallelThreshold', Inf);
assert(max(abs([outSame.t0] - [out.t0])) < 1e-12 && ...
    max(abs([outSame.tEnd] - [out.tEnd])) < 1e-12, 'level 0.25 should give the file''s box');
outHigh = templateAnnotation(annots, templateFile, 'level', 0.5, 'parallelThreshold', Inf);
assert(outHigh(1).duration <= out(1).duration + 1e-9, 'A higher level should not lengthen the box');
fprintf('  [PASS] file level reproduces the box; level 0.5 gives %.3f s\n', outHigh(1).duration);

%% (7) No audio: bounds kept
fprintf('--- (7) box beyond the recording keeps its bounds ---\n');
late = annots(1);
late.t0   = fileStart + 700 / 86400;
late.tEnd = late.t0 + 1.2 / 86400;
outLate = templateAnnotation(late, templateFile, 'parallelThreshold', Inf);
assert(~outLate.boundsRefined && isnan(outLate.templateScore), 'Should not be refined');
assert(outLate.t0 == late.t0 && outLate.tEnd == late.tEnd, 'Bounds should be unchanged');
fprintf('  [PASS] not aligned, bounds unchanged\n');

%% (8) minScore
fprintf('--- (8) minScore above every score ---\n');
outMin = templateAnnotation(annots, templateFile, 'minScore', 1.01, 'parallelThreshold', Inf);
assert(~any([outMin.boundsRefined]), 'No call should be refined');
assert(isequal([outMin.t0], [annots.t0]), 'Bounds should be unchanged');
assert(all(~isnan([outMin.templateScore])), 'Scores should still be reported');
fprintf('  [PASS] bounds kept, scores reported\n');

%% (9) Template mismatch errors
fprintf('--- (9) mismatched template errors ---\n');
bad = d;
bad.spectrogram.fs_Hz = 500;
threw = false;
try
    templateAnnotation(annots(1), bad, 'parallelThreshold', Inf);
catch e
    threw = strcmp(e.identifier, 'bsnr:templateAnnotation:templateMismatch');
end
assert(threw, 'Expected bsnr:templateAnnotation:templateMismatch');
fprintf('  [PASS] templateMismatch raised\n');

end
