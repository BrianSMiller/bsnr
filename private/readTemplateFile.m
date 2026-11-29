function T = readTemplateFile(template)
% Read a callign template file (JSON, format version 1) into a flat struct.
%
% INPUT
%   template - path to the file, or the struct jsondecode returns for one
%
% OUTPUT (fields used by templateAnnotation)
%   name, values (rows x frames), freq_Hz (column), time_s (row), step_s,
%   fs_Hz, nperseg, hop, band_Hz, pre_frames, length_frames,
%   maxLag_frames, pad_s, box [t0_s tEnd_s fLow fHigh], level, file (the
%   decoded file, unchanged)
%
% Errors (bsnr:readTemplateFile:*) on a missing field, a different format
% version, or values whose size does not match the axes, so a bad file
% stops the run rather than giving wrong boxes.
%
% See also templateAnnotation

if isstruct(template)
    d = template;
    src = 'template struct';
else
    src = char(template);
    if ~isfile(src)
        error('bsnr:readTemplateFile:notFound', 'Template file not found: %s', src);
    end
    d = jsondecode(fileread(src));
end

need = {'formatVersion', 'name', 'values', 'axes', 'spectrogram', ...
        'alignment', 'clips', 'box'};
missing = need(~isfield(d, need));
if ~isempty(missing)
    error('bsnr:readTemplateFile:missingField', '%s has no %s field.', ...
        src, strjoin(missing, ', '));
end
if d.formatVersion ~= 1
    error('bsnr:readTemplateFile:version', ...
        '%s is format version %g; this bsnr reads version 1.', src, d.formatVersion);
end

T.name    = char(d.name);
T.values  = double(d.values);
T.freq_Hz = double(d.axes.freq_Hz(:));
T.time_s  = double(d.axes.time_s(:)');
if ~isequal(size(T.values), [numel(T.freq_Hz), numel(T.time_s)])
    error('bsnr:readTemplateFile:shape', ...
        '%s: values are %d x %d but the axes give %d frequencies and %d frames.', ...
        src, size(T.values, 1), size(T.values, 2), numel(T.freq_Hz), numel(T.time_s));
end

sp = d.spectrogram;
al = d.alignment;
T.fs_Hz         = double(sp.fs_Hz);
T.nperseg       = double(sp.nperseg);
T.hop           = double(sp.hop);
T.step_s        = T.hop / T.fs_Hz;
T.band_Hz       = double(al.band_Hz(:)');
T.pre_frames    = double(al.pre_frames);
T.length_frames = double(al.length_frames);
T.maxLag_frames = double(al.maxLag_frames);
T.pad_s         = double(d.clips.pad_s);
if T.length_frames ~= numel(T.time_s)
    error('bsnr:readTemplateFile:shape', ...
        '%s: alignment.length_frames is %d but the template has %d frames.', ...
        src, T.length_frames, numel(T.time_s));
end

b = d.box;
T.box   = [double(b.t0_s), double(b.tEnd_s), double(b.freq_Hz(1)), double(b.freq_Hz(2))];
T.level = double(b.level);
T.file  = d;

end
