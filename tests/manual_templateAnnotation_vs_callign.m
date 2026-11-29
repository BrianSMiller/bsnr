function cmp = manual_templateAnnotation_vs_callign(templateFile, runFolder, boxTable)
% Check templateAnnotation's lags against callign's, call by call.
%
% Manual (not in run_tests): it needs real recordings and a callign run.
% Run callign's align_clips.py with --template <composite.npz> --fixed, so
% every call is aligned once against the same template that
% export_template.py wrote to templateFile. Then each call should get the
% same lag here, within a frame.
%
% Lags can differ by a frame where the clips differ: callign's clips span
% the original and any redrawn box (t0New/tEndNew) plus padding, but here
% each clip spans only the box given (the starting-guess box) plus padding,
% so each frequency's median, and so the floor, can shift a little.
%
% INPUTS
%   templateFile  template file (JSON) from callign's export_template.py
%   runFolder     callign run folder of the --fixed run (aligned.csv,
%                 settings.json)
%   boxTable      the CSV of boxes the clips were cut from (cut_clips.py's
%                 input), with id and soundFolder columns
%
% OUTPUT
%   cmp  table: id, callign lag and score, bsnr lag and score, and the lag
%        difference in frames. A summary is printed.
%
% EXAMPLE
%   cmp = manual_templateAnnotation_vs_callign( ...
%       'S:\manuscripts\2026-callign-bluefin\templates\Bp-Downsweep_Kerguelen.json', ...
%       'S:\manuscripts\2026-callign-bluefin\runs\kerg_fin_fixed', ...
%       'S:\manuscripts\2026-callign-bluefin\data\kerguelen_boxes.csv');

settings = jsondecode(fileread(fullfile(runFolder, 'settings.json')));
if ~settings.template.fixed
    warning('manual_templateAnnotation_vs_callign:notFixed', ...
        ['%s was not a --fixed run, so its lags are against a template rebuilt ' ...
         'during the run; expect larger differences.'], runFolder);
end
step = settings.spectrogram.hop / settings.spectrogram.fs_Hz;

a = readtable(fullfile(runFolder, 'aligned.csv'), 'TextType', 'string', ...
    'Delimiter', ',');
b = readtable(boxTable, 'TextType', 'string', 'Delimiter', ',');
if ~ismember('id', a.Properties.VariableNames) || ~ismember('id', b.Properties.VariableNames)
    error('manual_templateAnnotation_vs_callign:noId', ...
        'Both aligned.csv and the box table need an id column to match calls.');
end

% The same starting guess as callign: its anchor column, from the clip start
anchorCol = settings.alignment.anchor;
endCol = strrep(anchorCol, 't0', 'tEnd');
if ~ismember(anchorCol, a.Properties.VariableNames)
    error('manual_templateAnnotation_vs_callign:noAnchor', ...
        'aligned.csv has no %s column (the run''s anchor).', anchorCol);
end
if ~ismember(endCol, a.Properties.VariableNames)
    endCol = 'tEnd_s';
end

keep = {'id', 'soundFolder'};
if ismember('channel', b.Properties.VariableNames), keep{end+1} = 'channel'; end
j = innerjoin(a, b(:, keep), 'Keys', 'id');
clipStart = j.clipStart;
if ~isdatetime(clipStart)
    clipStart = datetime(clipStart, 'InputFormat', 'yyyy-MM-dd HH:mm:ss.SSSSSS');
end
clip0 = datenum(clipStart);

annots = table();
annots.id          = j.id;
annots.soundFolder = cellstr(j.soundFolder);
annots.t0          = clip0 + j.(anchorCol) / 86400;
annots.tEnd        = clip0 + j.(endCol) / 86400;
annots.duration    = (annots.tEnd - annots.t0) * 86400;
annots.freq        = repmat(settings.alignment.band_Hz(:)', height(j), 1);
if ismember('channel', j.Properties.VariableNames)
    annots.channel = j.channel;
else
    annots.channel = ones(height(j), 1);
end

out = templateAnnotation(annots, templateFile);

cmp = table();
cmp.id           = j.id;
cmp.callignLag_s = j.lag_s;
cmp.callignScore = j.score;
cmp.bsnrLag_s    = out.templateLag_s;
cmp.bsnrScore    = out.templateScore;
cmp.lagDiff_frames = round((out.templateLag_s - j.lag_s) / step);

ok = ~isnan(cmp.lagDiff_frames);
d = cmp.lagDiff_frames(ok);
fprintf('\n%d of %d calls compared (%d not aligned by bsnr)\n', sum(ok), height(cmp), sum(~ok));
fprintf('  same lag:          %5.1f%%\n', 100 * mean(d == 0));
fprintf('  within one frame:  %5.1f%%\n', 100 * mean(abs(d) <= 1));
fprintf('  largest difference: %d frames (%.0f ms)\n', max(abs(d)), 1000 * step * max(abs(d)));
fprintf('  score difference: median %.4f, largest %.4f\n', ...
    median(abs(cmp.bsnrScore(ok) - cmp.callignScore(ok))), ...
    max(abs(cmp.bsnrScore(ok) - cmp.callignScore(ok))));

end
