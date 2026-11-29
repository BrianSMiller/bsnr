function cmp = manual_templateAnnotation_vs_callign(templateFile, runFolder, sites)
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
%   sites         struct array with siteCode and soundFolder: the folder of
%                 original recordings for each site in aligned.csv (the same
%                 struct the study's callSnr takes; extra fields are ignored)
%
% OUTPUT
%   cmp  table: id, callign lag and score, bsnr lag and score, and the lag
%        difference in frames. A summary is printed.
%
% EXAMPLE
%   W = 'W:\annotatedLibrary\SORP\';
%   kerg = struct('siteCode', {'Kerguelen2005', 'Kerguelen2014', 'Kerguelen2015'}, ...
%       'soundFolder', {[W 'kerguelen2005\wav'], [W 'kerguelen2014\wav'], [W 'kerguelen2015\wav']});
%   cmp = manual_templateAnnotation_vs_callign( ...
%       'templates\Bp-Downsweep_Kerguelen.json', 'runs\kerg_vsKDS_v2', kerg);

settings = jsondecode(fileread(fullfile(runFolder, 'settings.json')));
if ~settings.template.fixed
    warning('manual_templateAnnotation_vs_callign:notFixed', ...
        ['%s was not a --fixed run, so its lags are against a template rebuilt ' ...
         'during the run; expect larger differences.'], runFolder);
end
step = settings.spectrogram.hop / settings.spectrogram.fs_Hz;

a = readtable(fullfile(runFolder, 'aligned.csv'), 'TextType', 'string', ...
    'Delimiter', ',');
for col = {'id', 'siteCode', 'clipStart', 'lag_s', 'score'}
    if ~ismember(col{1}, a.Properties.VariableNames)
        error('manual_templateAnnotation_vs_callign:noColumn', ...
            'aligned.csv has no %s column.', col{1});
    end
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

% Each call's recording folder, from its site
j = a;
folder = strings(height(j), 1);
for k = 1:numel(sites)
    folder(j.siteCode == string(sites(k).siteCode)) = string(sites(k).soundFolder);
end
missing = unique(j.siteCode(folder == ""));
if ~isempty(missing)
    error('manual_templateAnnotation_vs_callign:noFolder', ...
        'No soundFolder given for site(s): %s', strjoin(missing, ', '));
end
j.soundFolder = folder;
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
annots.channel     = ones(height(j), 1);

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
