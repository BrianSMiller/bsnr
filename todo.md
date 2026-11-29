# bsnr — Roadmap and Todo

bsnr is a working tool in active use, not a finished standard. This file tracks planned features, known issues, and future work.

---

## Known issues

### Test output suppression via fprintf redirection
Currently `run_tests` uses `evalc('fn()')` to suppress test output in quiet
mode. This causes several problems: breakpoints are unreachable inside `evalc`,
figure handles created inside `evalc` are not visible to the caller, and
`evalc` can trigger implicit parallel pool initialisation in some MATLAB
versions (work around: `test_trimAnnotation` explicitly closes any open pool
at startup).

The proper fix: add a `verbose` parameter to each test function and redirect
`fprintf` calls to a no-op when `verbose=false`. This keeps output suppression
in the test functions rather than the runner, and eliminates all `evalc` usage
from `run_tests`.

---

## Planned features

### Parallel processing for `trimAnnotation`
`trimAnnotation` currently runs serially. Add `parfor` support matching
`snrEstimate`'s parallel threshold logic.

### Auto-trim algorithms
Investigate automated methods for tightening annotation boxes beyond the
current energy percentile approach — e.g. onset/offset detection, adaptive
thresholding, or spectrogram-based segmentation.

### Auto-segmentation of signal and noise
Algorithms for separating signal and noise regions without manual annotation
boxes. Reference: Hory, Martin & Chehikian (2002), "Spectrogram segmentation
by means of statistical features for non-stationary signal interpretation."
IEEE Trans. Signal Processing 50(12), 2915–2925.

### templateAnnotation follow-ups
- Run `tests/manual_templateAnnotation_vs_callign.m` on the Kerguelen
  templates and calls; expect lags within a frame of callign's.
- Diagnostic plot (crop, template and placed box), like
  `plotTrimDiagnostic`.
- If batches are slow, replace the loop over lags in `templateBestLag.m`
  with callign's running-sum form (one FFT cross-correlation per call).
- The template file reserves a `mask` field: the template's bright cells
  as a time-frequency mask, the natural next step for the TF mask input
  below.
- Test whether template boxes give more consistent SNR than analysts' or
  detectors' boxes: in a multi-observer capture history, the SNRs that two
  observers' boxes give for the same call should agree more closely.

### Contour and non-rectangular annotation support
Accept richer annotation formats from contour-based detectors (e.g. silbido
profundo — Conant et al. 2022, JASA 152(6)) and mask-based deep learning
outputs, in addition to the current rectangular box (t0, tEnd, freq[lo hi]).

Two natural extensions:
- **Contour input** — pre-computed instantaneous frequency track (time × Hz).
  `snrRidge` could accept a contour directly, skipping `tfridge` entirely.
  Strictly better SNR for any detector that outputs contours.
- **TF mask input** — binary mask of signal cells in a spectrogram.
  Signal power = mean PSD of masked cells; noise = unmasked cells.
  No frequency band or ridge tracking needed.

Rectangular box remains the fallback. Implementation deferred until real
contour/mask data and a target format (PAMGuard, Tethys, silbido) are
available for testing.

Note: Conant et al. (2022) implemented a pure MATLAB version of silbido
profundo — worth checking whether its contour output format could serve
as a reference implementation for the contour input interface.

**Why not LOESS smoothing of tfridge output?**
LOESS smoothing of the raw `tfridge` track (implemented, default off) helps
on synthetic audio with tight annotation bounds. On real data with loose
analyst-drawn boxes, the energy-trim heuristic selects noise-dominated edge
slices and the smooth fits the noise rather than the signal. The fundamental
problem is that simple energy heuristics cannot reliably distinguish call
energy from broadband noise — a learned contour tracker (silbido profundo)
is the right solution for general FM calls at low SNR.
Apply smoothing to the instantaneous frequency estimates from `snrRidge` and
`snrSynchrosqueeze` to reduce jitter. Candidate approaches: LOESS, GAM,
spline, or polynomial fits. Smoothed track would be stored in
`methodData.ridgeFreqSmooth` alongside the raw track.

### Selective publishDocs rebuild
`publishDocs` reruns all example scripts including `snr_parallel_guide_casey2019.m`
which takes several minutes due to pool startup and large batch processing.
Consider adding a mechanism to skip republishing examples that haven't changed —
either a timestamp check, a flag argument to `publishDocs`, or simply a comment
listing which scripts are expensive and can be skipped unless their code has changed.
`examples/snr_dcalls_casey2019_trimmed.m` is a partial example applying
`trimAnnotation` to the D-call dataset before SNR estimation. Complete this
as a companion to `snr_dcalls_casey2019.m` showing the effect of trimming
on SNR distributions and paper correlation. Deferred pending prioritisation.
NOAA is developing Makara as a US-centric successor to Tethys, using CSV
templates. Add `writeMakaraDetections()` once the format stabilises (tracked
at NOAA Fisheries passive acoustics). Currently `writeTethysXml` covers the
NCEI submission path.

### ASA passive acoustic metadata alignment
Align `snrEstimate` inputs and outputs with the ASA specification for passive
acoustic metadata (detections, recordings, and output), to improve
interoperability with PAMGuard, Raven Pro, and related tools.

### `writeBsnrResults()` — CSV + XML writer
Write bsnr result tables to CSV and/or XML with full provenance
(resolvedParams, software version, datetime).

### AADC metadata record
Formal AADC metadata record for the Casey 2019 data subset used in the
published-data examples (downsampled FLAC).

---

## Pending documentation

### Common Ground example (`snr_abw_casey2019_commonground.m`)
Add to `docs/index.html` and `examples/publishDocs.m` once Miller et al.
(in press, *Methods in Ecology and Evolution*) is published.

### Illustrated parameter guide for kalmanRidge / viterbiKalmanPresenceTrack
A runnable example script (added to `examples/publishDocs.m`'s list, matching
the existing `publish()`-generated `docs/*.html` convention), showing one
`%%` section per parameter with low/default/high settings side by side on a
consistent synthetic fixture:
- `globalReferencePercentile` — noise-floor strictness
- `processNoiseVel_bins2` — sweep-rate persistence ("momentum")
- `meanPresentDuration_frames` / `meanAbsentDuration_frames` — as a pair
  (they trade off together)
- `measNoiseFreq_bins2` — worth including specifically because of a
  2026-07-24 finding that it has NO effect on emission-driven dropout (it
  only appears in the PRESENT-continuing branch, never ABSENT) — useful to
  show visually so this isn't rediscovered by confusion later
- A closing section on the known fade-tracking limitation: as a real call's
  amplitude decays, the tracker's recovered bounds end while the call is
  still audibly present but below trackable confidence — observed on real
  Casey2019 D-calls (2026-07-24), and neither `measNoiseFreq_bins2` nor
  `meanPresentDuration_frames` alone fixed it. Likely closer to a
  fundamental limit (emission genuinely approaching the noise floor) than
  a mistunable behaviour -- worth documenting as a known characteristic
  rather than continuing to chase via parameter search.

### Interactive visual parameter tuning tool ("1-up-1-down" staircase)
Idea from real-data kalmanRidge tuning (2026-07-24): scalar summary
statistics (detect rate, median SNR) were too coarse to distinguish
parameter settings that visibly did matter once inspected as spectrograms
directly — a joint numeric sweep across globalReferencePercentile and
meanAbsentDuration_frames showed essentially no movement in aggregate
detect rate, while a visual crawl across the same ranges was what actually
found a working combination. A dedicated tool built around visual
comparison rather than aggregate stats:
- Start from a baseline parameter setting, rendered as a spectrogram grid
  (same convention as `snr_dcalls_casey2019_kalmanBatch.m`'s bounds grid) —
  probably defaulting to the FAINT/marginal calls specifically, since easy
  calls won't discriminate between settings.
- Show 4 perturbed candidates (2 parameters × ±1 step, a small diamond
  around baseline) alongside the baseline render.
- Person picks "better than baseline" (which becomes the new centre) or
  "baseline wins" (shrink the step size) — same convergence logic as a
  1-up-1-down psychophysical staircase, repeated until diminishing returns.
- Keep the interaction mechanism lightweight (e.g. a numbered command-line
  prompt referencing figure numbers) rather than building a full GUI —
  matches this repo's existing preference for simple, composable tools
  over heavier infrastructure.

### Perceptual validation of bsnr's SNR estimates (CDE pipeline QC step)
Idea from CDE pipeline discussion (2026-07-24): part of step 2 QC
(`callDensitySupport`/`qcPageDetections.m`) should test whether bsnr's SNR
estimates actually track human perception of SNR, not just internal
consistency. Different shape from the staircase tool above — a PAIRWISE
comparison / 2AFC design, not parameter tuning:
- Show two detections' spectrograms side by side (no SNR values displayed).
- Person picks which one has the perceptually louder/clearer call.
- Repeat over a sample of pairs (random, or deliberately spanning bsnr's
  full SNR range to test discrimination near the margins specifically).
- Compare the resulting human rank order against bsnr's own SNR-based rank
  order for the same pairs (e.g. Kendall's tau, or simple fraction of
  concordant pairs) — a concordance/discordance summary, not a correlation
  on raw values, since the point is whether the ORDERING matches, not
  whether the dB numbers themselves mean anything perceptually.
- Same "hearing test" spirit as the staircase idea above (2AFC is the
  standard psychophysics primitive both are built from), but validating
  the metric itself here, rather than tuning a parameter against it.

---

## Longer term

### Port to R (`BSnR`)
Best package name: `BSnR` (self-deprecating; not a jab at R). Alternatively
`bsnr` in R, which works fine without the capitalisation joke.
