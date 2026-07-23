function plotRidgeTrack(T, freqTrack, presentMask, bounds, varargin)
% plotRidgeTrack  Visualise a presence-aware ridge-tracking result.
%
% CHANGED (2026-07-23): now displays the EMISSION matrix (the actual
% within-frame peakiness scores the Viterbi DP is choosing between) by
% default, not the raw spectrogram -- this shows what the algorithm is
% actually looking at, which is far more useful for debugging than the
% raw data (a real call may be visually obvious in the raw spectrogram
% but the emission matrix is what determines tracker behaviour). Raw
% spectrogram display is still available via 'displayMode', 'raw'.
%
% USAGE:
%   plotRidgeTrack(T, freqTrack, presentMask, bounds, 'emissionMatrix', E, 'Fband', Fband)
%   plotRidgeTrack(..., 'title', 'Bm-D example 3')
%   plotRidgeTrack(..., 'displayMode', 'raw', 'S', S, 'F', F)   % old raw-spectrogram view
%
% INPUT
%   T            time vector (s), from computeSpectrogramWindow
%   freqTrack    from viterbiRidgeTrackWithPresence (NaN where absent)
%   presentMask  from viterbiRidgeTrackWithPresence
%   bounds       from deriveBoundsFromPresenceTrack
%
% REQUIRED NAME-VALUE ARGUMENTS (one of the two display modes)
%   For 'displayMode','emission' (default):
%     'emissionMatrix' - from viterbiRidgeTrackWithPresence's 4th output
%     'Fband'           - from viterbiRidgeTrackWithPresence's 5th output
%   For 'displayMode','raw':
%     'S', 'F' - from computeSpectrogramWindow
%
% OPTIONAL NAME-VALUE ARGUMENTS
%   'title' - string, plot title (default '')
%   'displayMode' - 'emission' (default) or 'raw'
%
% What to check in the resulting figure (emission mode):
%   - in a genuinely noise-only region, the emission matrix should look
%     close to flat/unstructured (values hovering near 0 dB-equivalent
%     everywhere) -- if it shows strong, coherent diagonal structure with
%     NO real signal present, something upstream (normalisation) is wrong
%   - a real call should show a clear, visually obvious diagonal streak
%     of elevated (dark/bright per colormap) values -- if the tracked
%     green dots don't follow that streak, the momentum/acceleration
%     penalty is likely misconfigured for this call's actual sweep rate
%
% B. Miller, AAD, 2026

p = inputParser;
addParameter(p, 'title', '', @ischar);
addParameter(p, 'displayMode', 'emission', @(x) any(strcmpi(x, {'emission','raw'})));
addParameter(p, 'emissionMatrix', [], @isnumeric);
addParameter(p, 'Fband', [], @isnumeric);
addParameter(p, 'S', [], @isnumeric);
addParameter(p, 'F', [], @isnumeric);
parse(p, varargin{:});
opt = p.Results;

switch lower(opt.displayMode)
    case 'emission'
        if isempty(opt.emissionMatrix) || isempty(opt.Fband)
            error('plotRidgeTrack:missingEmissionInputs', ...
                'displayMode=''emission'' requires ''emissionMatrix'' and ''Fband'' (viterbiRidgeTrackWithPresence''s 4th/5th outputs).');
        end
        imagesc(T, opt.Fband, opt.emissionMatrix);
        cbLabel = 'Within-frame peakiness (dB-equivalent)';
    case 'raw'
        if isempty(opt.S) || isempty(opt.F)
            error('plotRidgeTrack:missingRawInputs', ...
                'displayMode=''raw'' requires ''S'' and ''F'' (computeSpectrogramWindow''s outputs).');
        end
        imagesc(T, opt.F, 10*log10(opt.S + eps));
        cbLabel = 'Power (dB)';
end

axis xy;
colormap(flipud(gray));  % matches Brian's own preference from earlier session
cb = colorbar;
cb.Label.String = cbLabel;
xlabel('Time (s)');
ylabel('Frequency (Hz)');
hold on;

plot(T(~presentMask), nan(1, sum(~presentMask)), 'r.', 'MarkerSize', 1);  % keeps legend entry even if empty
plot(T(presentMask), freqTrack(presentMask), 'g.', 'MarkerSize', 10);

if ~isnan(bounds.t0)
    rectangle('Position', [bounds.t0, bounds.fLow, bounds.tEnd - bounds.t0, bounds.fHigh - bounds.fLow], ...
        'EdgeColor', 'g', 'LineStyle', '--', 'LineWidth', 1.5);
end

title(p.Results.title, 'Interpreter', 'none');
legend({'absent (no track)', 'present (tracked)', 'derived bounds'}, ...
    'Location', 'best');

hold off;

end
