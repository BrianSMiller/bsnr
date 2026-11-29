function annotsOut = templateAnnotation(annots, template, options)
% Place a box of fixed size on each call by aligning it to a template.
%
% Each annotation is cut as a clip (its box plus padding), turned into a
% spectrogram with the template's settings, and cross-correlated with the
% template over a range of time lags. The template's box is then placed
% where the call matches best. Every call aligned to one template gets a
% box of the same duration and frequency band, so SNR is measured over the
% same part of every call, whatever the size of the box an analyst or
% detector drew.
%
% Templates are made by callign (scripts/export_template.py) from a set of
% calls aligned and stacked into a composite. The template file records the
% spectrogram, clip and alignment settings the template was made with, and
% templateAnnotation uses those settings, so a call is aligned exactly as
% callign aligned the calls that built the template.
%
% USAGE
%   annotsOut = templateAnnotation(annots, 'Bp-Downsweep_Kerguelen.json')
%   annotsOut = templateAnnotation(annots, templateFile, 'minScore', 0.4)
%   annotsOut = templateAnnotation(annots, templateFile, 'level', 0.5)
%   snr = snrEstimate(annotsOut, 'snrType', 'spectrogram')
%
% INPUTS
%   annots     - Annotation table or struct array (soundFolder, t0, tEnd,
%                duration, freq, and optionally channel). The box start
%                t0 is the starting guess for the call, as in callign.
%   template   - Path to a template file (JSON, format version 1), or the
%                struct returned by jsondecode on one.
%
% NAME-VALUE OPTIONS
%   level      - Re-derive the template's box at this fraction of its peak
%                (see BOX below). Default: NaN, use the box in the file.
%   minScore   - Calls whose best fit score is below this keep their
%                original bounds (boundsRefined false). Default: -Inf,
%                every call that could be aligned gets the template box.
%   parallelThreshold - Minimum annotations to use parfor. Default: 100.
%
% OUTPUTS
%   annotsOut  - Same type as annots. Following the convention of
%                annotatedLibrary's qcAttachSnr:
%                  originalT0, originalTEnd, originalFreq
%                     the input bounds, copied before anything is
%                     overwritten; only added if not already present, so
%                     a second refinement cannot replace the true original
%                  t0, tEnd, duration, freq
%                     overwritten in place with the template box, where
%                     the call was aligned (and fLow/fHigh, if present,
%                     kept in step with freq)
%                  boundsRefined
%                     true where the template box was placed; otherwise
%                     any existing value is kept (false if none)
%                  templateName, templateLag_s, templateScore
%                     the template used, each call's lag from its starting
%                     guess (s), and its fit score (Pearson correlation
%                     with the template at the best lag). NaN where the
%                     call could not be aligned (no audio, too short, or a
%                     gap between files)
%
% BOX
%   The time extent runs from the first to the last frame whose level,
%   summed over frequency, is at least `level` of the peak sum. The
%   frequency extent is the unbroken run of rows around the peak whose
%   level, summed over time, is at least `level` of the peak sum. This is
%   callign's rule (callign/boxes.py), and the file states it.
%
% METHOD (matching callign/spectro.py and callign/align.py)
%   1. Read the box plus the template's clip padding either side, at the
%      template's sample rate (getAudioFromFiles resamples).
%   2. Spectrogram: periodic Hann window, segment mean removed, one-sided
%      power spectral density, frame times at frame centres; 10*log10;
%      each frequency's median over the clip subtracted; negatives set to
%      zero.
%   3. Starting guess: the frame centre nearest the box start. The crop
%      starts the template's lead (pre_frames) before it.
%   4. Every lag up to maxLag_frames either side: Pearson correlation of
%      the crop (template band rows; zero outside the clip) with the
%      template. The best lag places the crop, and the box sits at the
%      file's offsets from the crop start (the centre of its first frame).
%
% Clips are read from the annotation's own box, padded. callign's clips
% also span any redrawn box (t0New/tEndNew), so a clip here can be a few
% seconds shorter, which shifts each frequency's median a little. Expect
% lags within a frame of callign's, not always identical.
%
% See also trimAnnotation, snrEstimate

arguments
    annots
    template
    options.level             double = NaN
    options.minScore          double = -Inf
    options.parallelThreshold double = 100
end

T = readTemplateFile(template);
if ~isnan(options.level)
    T.box = templateBoxFromValues(T.values, T.freq_Hz, T.step_s, options.level);
end

% The template's frequency rows must be the rows this spectrogram gives in
% its band: a mismatch means the file's settings and values disagree.
fGrid = (0:floor(T.nperseg/2))' * T.fs_Hz / T.nperseg;
T.rows = fGrid >= T.band_Hz(1) & fGrid <= T.band_Hz(2);
if sum(T.rows) ~= numel(T.freq_Hz) || any(abs(fGrid(T.rows) - T.freq_Hz) > 1e-6)
    error('bsnr:templateAnnotation:templateMismatch', ...
        ['Template %s: its %d frequency rows do not match the %d rows of a ' ...
         '%d-point spectrogram at %g Hz in %g to %g Hz.'], T.name, ...
        numel(T.freq_Hz), sum(T.rows), T.nperseg, T.fs_Hz, T.band_Hz(1), T.band_Hz(2));
end

% Convert table to struct array if needed
wasTable = istable(annots);
if wasTable
    annotStruct = table2struct(annots);
else
    annotStruct = annots;
end
nAnnot = numel(annotStruct);

t0New   = nan(nAnnot, 1);
tEndNew = nan(nAnnot, 1);
freqNew = nan(nAnnot, 2);
lag_s   = nan(nAnnot, 1);
score   = nan(nAnnot, 1);
failure = cell(nAnnot, 1);

hasParallel = ~isempty(ver('parallel'));
useParfor   = hasParallel && ...
    (nAnnot >= options.parallelThreshold || ~isempty(gcp('nocreate')));
if useParfor && isempty(gcp('nocreate'))
    parpool('Processes', max(1, feature('numcores') - 1));
end

if useParfor
    parfor i = 1:nAnnot
        [t0New(i), tEndNew(i), freqNew(i,:), lag_s(i), score(i), failure{i}] = ...
            alignOne(annotStruct(i), T); %#ok<PFBNS>
    end
else
    for i = 1:nAnnot
        [t0New(i), tEndNew(i), freqNew(i,:), lag_s(i), score(i), failure{i}] = ...
            alignOne(annotStruct(i), T);
    end
end

refined = ~isnan(score) & score >= options.minScore;

% Summary, rather than a warning per call
nFailed = sum(isnan(score));
nLow    = sum(~isnan(score) & ~refined);
fprintf('templateAnnotation: %d of %d calls given the %s box', ...
    sum(refined), nAnnot, T.name);
if nLow > 0
    fprintf('; %d below minScore %.2f kept their bounds', nLow, options.minScore);
end
if nFailed > 0
    reasons = failure(isnan(score));
    [u, ~, k] = unique(reasons);
    counts = accumarray(k(:), 1);
    parts = arrayfun(@(j) sprintf('%d %s', counts(j), u{j}), 1:numel(u), ...
        'UniformOutput', false);
    fprintf('; %d not aligned (%s)', nFailed, strjoin(parts, ', '));
end
fprintf('\n');

%% Write results back, keeping the original bounds (qcAttachSnr convention)
if wasTable
    annotsOut = annots;
    vn = annotsOut.Properties.VariableNames;
    if ~ismember('originalT0', vn)
        annotsOut.originalT0   = annotsOut.t0;
        annotsOut.originalTEnd = annotsOut.tEnd;
        annotsOut.originalFreq = annotsOut.freq;
    end
    if ~ismember('boundsRefined', vn)
        annotsOut.boundsRefined = false(nAnnot, 1);
    end
    t0   = toDatenum(annotsOut.t0);
    tEnd = toDatenum(annotsOut.tEnd);
    freq = annotsOut.freq;
    if iscell(freq), freq = cell2mat(freq(:)); end
    t0(refined)     = t0New(refined);
    tEnd(refined)   = tEndNew(refined);
    freq(refined,:) = freqNew(refined,:);
    if isdatetime(annotsOut.t0)
        annotsOut.t0   = datetime(t0,   'ConvertFrom', 'datenum');
        annotsOut.tEnd = datetime(tEnd, 'ConvertFrom', 'datenum');
    else
        annotsOut.t0   = t0;
        annotsOut.tEnd = tEnd;
    end
    annotsOut.duration = (tEnd - t0) * 86400;
    annotsOut.freq     = freq;
    annotsOut.boundsRefined(refined) = true;
    annotsOut.templateName  = repmat({T.name}, nAnnot, 1);
    annotsOut.templateLag_s = lag_s;
    annotsOut.templateScore = score;
    if all(ismember({'fLow','fHigh'}, vn))
        annotsOut.fLow  = freq(:,1);
        annotsOut.fHigh = freq(:,2);
    end
else
    annotsOut = annotStruct;
    hasOriginal  = isfield(annotStruct, 'originalT0');
    hasRefined   = isfield(annotStruct, 'boundsRefined');
    hasFLowFHigh = all(isfield(annotStruct, {'fLow','fHigh'}));
    for i = 1:nAnnot
        if ~hasOriginal
            annotsOut(i).originalT0   = annotStruct(i).t0;
            annotsOut(i).originalTEnd = annotStruct(i).tEnd;
            annotsOut(i).originalFreq = annotStruct(i).freq;
        end
        if ~hasRefined || isempty(annotsOut(i).boundsRefined)
            annotsOut(i).boundsRefined = false;
        end
        if refined(i)
            if isdatetime(annotStruct(i).t0)
                annotsOut(i).t0   = datetime(t0New(i),   'ConvertFrom', 'datenum');
                annotsOut(i).tEnd = datetime(tEndNew(i), 'ConvertFrom', 'datenum');
            else
                annotsOut(i).t0   = t0New(i);
                annotsOut(i).tEnd = tEndNew(i);
            end
            annotsOut(i).duration      = (tEndNew(i) - t0New(i)) * 86400;
            annotsOut(i).freq          = freqNew(i,:);
            annotsOut(i).boundsRefined = true;
            if hasFLowFHigh
                annotsOut(i).fLow  = freqNew(i,1);
                annotsOut(i).fHigh = freqNew(i,2);
            end
        end
        annotsOut(i).templateName  = T.name;
        annotsOut(i).templateLag_s = lag_s(i);
        annotsOut(i).templateScore = score(i);
    end
end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% One call
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [t0New, tEndNew, freqNew, lag_s, score, failure] = alignOne(annot, T)
% Align one call to the template. On any failure the outputs are NaN and
% failure names the reason; nothing is thrown, so one bad call cannot stop
% a batch.

t0New = NaN; tEndNew = NaN; freqNew = [NaN NaN]; lag_s = NaN; score = NaN;
failure = '';

% Unwrap cell fields from table2struct
if iscell(annot.soundFolder), annot.soundFolder = annot.soundFolder{1}; end
if iscell(annot.t0),          annot.t0          = annot.t0{1};          end
if iscell(annot.tEnd),        annot.tEnd        = annot.tEnd{1};        end
t0   = toDatenum(annot.t0);
tEnd = toDatenum(annot.tEnd);
channel = 1;
if isfield(annot, 'channel') && ~isempty(annot.channel) && isfinite(annot.channel)
    channel = annot.channel;
end

try
    sf = wavFolderInfo(annot.soundFolder, '', false, false);
    pad = T.pad_s / 86400;
    [x, ~, fi, startSample, endSample] = getAudioFromFiles(sf, t0 - pad, tEnd + pad, ...
        channel=channel, newRate=T.fs_Hz);
    if isempty(x)
        failure = 'no audio'; return
    end

    % getAudioFromFiles drops files that give no samples (e.g. the
    % padding reaches back into a duty-cycle gap) from startSample but not
    % from fi, so keep only the files that overlap the request.
    overlaps = [fi.endDate] > t0 - pad & [fi.startDate] < tEnd + pad;
    fi = fi(overlaps);
    if numel(fi) ~= numel(startSample)
        failure = 'unexpected file layout'; return
    end

    % The clip's start time, from the first sample actually read. The
    % original rate comes from the folder listing: getAudioFromFiles
    % reports the new rate after resampling.
    k = find(strcmp({sf.fname}, fi(1).fname), 1);
    fsIn = sf(k).sampleRate;
    clipStart = fi(1).startDate + (startSample(1) - 1) / fsIn / 86400;

    % Audio from more than one file is only one clip if the files abut
    for j = 2:numel(fi)
        gap_s = (fi(j).startDate - fi(j-1).endDate) * 86400;
        if abs(gap_s) > 2 / fsIn || startSample(j) ~= 1 || ...
                endSample(j-1) ~= fi(j-1).numberOfSamples
            failure = 'gap between files'; return
        end
    end

    if numel(x) < T.nperseg
        failure = 'clip too short'; return
    end
    [~, t, S] = templateSpectrogram(x, T.fs_Hz, T.nperseg, T.hop);

    [~, anchor] = min(abs(t - (t0 - clipStart) * 86400));
    cropStart = anchor - T.pre_frames;
    [lag, score] = templateBestLag(S(T.rows, :), T.values, cropStart, T.maxLag_frames);

    % Centre of the crop's first frame, in seconds from the clip start
    cropStart_s = t(1) + (cropStart + lag - 1) * T.step_s;
    t0New   = clipStart + (cropStart_s + T.box(1)) / 86400;
    tEndNew = clipStart + (cropStart_s + T.box(2)) / 86400;
    freqNew = T.box(3:4);
    lag_s   = lag * T.step_s;
catch err
    failure = ['error: ' err.message];
end

end

function d = toDatenum(t)
if isdatetime(t)
    d = datenum(t);
else
    d = t;
end
end
