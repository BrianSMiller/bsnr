# Changelog

## Unreleased

### New — templateAnnotation (fixed-size boxes from a callign template)

- `templateAnnotation(annots, templateFile)` aligns each call to a template
  made by callign (`scripts/export_template.py`, template file format
  version 1, JSON) and gives it the template's box: the same duration and
  band for every call of a type, placed where the call matches best. Meant
  for per-call SNR of stereotyped calls without trimming loose boxes.
- Follows annotatedLibrary's `qcAttachSnr` convention for box updates:
  `originalT0`/`originalTEnd`/`originalFreq` copied once (never replaced
  by a later pass), `t0`/`tEnd`/`duration`/`freq` overwritten in place,
  `boundsRefined` set; adds `templateName`, `templateLag_s`,
  `templateScore`. Calls that cannot be aligned keep their bounds and are
  counted in one summary line rather than warned about one by one.
- The spectrogram matches callign's (`private/templateSpectrogram.m`:
  periodic Hann, segment mean removed, frame-centre times) rather than
  MATLAB's `spectrogram`. `tests/manual_templateAnnotation_vs_callign.m`
  compares lags with callign's call by call on real data.
- Not yet: a diagnostic plot, and a faster (FFT-based) lag search; the lag
  search is a plain loop over lags.

## v0.4.0-beta — 2026-07-24

### New method — kalmanRidge (RECOMMENDED for loose-bounds refinement)

- `kalmanRidge` (`snrKalmanRidge.m` / `viterbiKalmanPresenceTrack.m`) — a
  genuine 2-state switching-Kalman-filter presence/absence ridge tracker,
  replacing `momentumRidge` (the grid-Viterbi momentum tracker) as the
  recommended method for the same problem: recovering tight bounds from
  a loose detection window (e.g. Koogu's fixed-band, fixed-duration
  output) without `trimAnnotation` as a prerequisite.
  `sweep_leakageParams.m` showed `momentumRidge`'s noise/high-SNR
  separation could not be fixed by tuning `globalReferencePercentile`,
  `onsetCost_dB`/`offsetCost_dB`, or STFT overlap -- every lever moved
  both conditions together, the signature of a structural gap (a
  sustained constant-velocity path costs nothing regardless of whether
  real emission backs it). `kalmanRidge`'s emission is a genuine
  log-likelihood ratio (extreme-value corrected for peak-of-nBins
  selection bias), which resolved this on synthetic fixtures:
  `sweep_snrBreakdown.m` (N=15 draws/level) showed clean bound recovery
  down to about -4dB broadband SNR, degrading through -8/-6dB, going
  mostly silent (not wrong) below about -10dB -- versus `momentumRidge`'s
  mediocre-but-nonzero accuracy across its entire tested range, never
  reaching `kalmanRidge`'s precision even at high SNR.
  `momentumRidge` is kept for comparison/fallback, not removed.
- Dropout handling: a real, calibrated "no call here" at very low SNR is
  correct behaviour, not a bug. `snrKalmanRidge.m` returns NaN on dropout
  by DEFAULT (no guessing unless asked) -- set
  `params.ridgeParams.fallbackMode` to the name of any other `snrType`
  (e.g. `'spectrogram'`, `'momentumRidge'`) to opt into a fallback,
  dispatched through the same method table `snrEstimateImpl` itself uses
  (`dispatchSnrMethod.m`, extracted so this isn't a second, bespoke
  reimplementation) with that method's own default parameters.
  `methodData.dropoutTriggered` flags this for downstream counting/audit
  either way. (Revised from an earlier version of this change that
  defaulted to an always-on whole-window fallback -- decided that
  guessing should be opt-in, not automatic.)
- New diagnostic/validation scripts: `sweep_snrBreakdown.m` (fine SNR
  sweep, repeated draws, both trackers, reporting dropout rate + bound
  accuracy rather than just presence fraction -- matches the actual
  use case of refining bounds for an already-flagged detection, not
  general presence detection), `compareTrackers_synthetic.m` (both
  trackers side by side on identical fixtures),
  `buildSyntheticSweepFixture.m` (fixture-building extracted out of
  `runSyntheticRidgeTest.m` so both tracker architectures share one
  source of truth for the synthetic fixture).
- Corrected `snrMomentumRidge.m`'s docstring, which had claimed real-data
  (Kerguelen2015 Bm-D) validation that had not actually happened --
  neither method has yet been validated against real audio, only
  synthetic chirp-in-noise fixtures with known ground truth.
- `examples/bsnr_gallery.m`: added `momentumRidge` and `kalmanRidge` to
  the method-comparison gallery (both were previously missing from the
  method-name list used there).

### Earlier entries this cycle

### New method

- `momentumRidge` (`snrMomentumRidge.m`) — switching-state presence/absence
  ridge tracker (Viterbi DP over sweep dynamics). Infers PRESENT/ABSENT per
  time slice by penalising acceleration in the tracked frequency, rather
  than assuming the call occupies the whole window (as `ridge`/`tfridge`
  does) or thresholding raw power. Runs directly on loose bounds (e.g.
  Koogu fixed-band output) without `trimAnnotation` as a prerequisite.
  Wired into `snrEstimateImpl`'s method dispatch and `params.ridgeParams`.
  Depends on `viterbiRidgeTrackWithPresence.m` and
  `deriveBoundsFromPresenceTrack.m` (both now present in `private/`),
  plus the diagnostic/validation harness `runSyntheticRidgeTest.m`,
  `plotRidgeTrack.m`, `test_viterbiRidgeTrackWithPresence_synthetic.m`,
  `sweep_accelPenalty.m`, `computeSpectrogramWindow.m`.
- `plotBandSlicePower.m`/`plotBandHistogram.m` — updated to treat NaN
  slice powers (ABSENT frames) as missing rather than flooring them to
  `eps`, so `momentumRidge` results display as gaps/exclusions rather than
  spurious low-power spikes.

### Bug fix — momentumRidge noise leakage

- `viterbiRidgeTrackWithPresence.m` — the initial emission calculation
  (per-bin percentile, then per-frame mean-centred) had no absolute
  reference to actual noise power: roughly half the bins in every frame
  were positive by construction, present or not. Combined with the
  acceleration penalty only costing *changes* in sweep rate (a sustained
  constant velocity, including v=0, is free forever), this let the
  tracker ride a free path through pure noise —
  `test_viterbiRidgeTrackWithPresence_synthetic.m` showed
  `fracFramesPresent` ~0.88 for a noise-only clip vs. ~0.93 for a real
  high-SNR sweep, i.e. barely discriminating at all. Fixed: emission is
  now dB above a single clip-wide (`globalReferencePercentile`, default
  75th percentile of all bins x all frames in the search band) noise
  floor, not a per-frame-relative quantity. Renamed
  `binReferencePercentile` → `globalReferencePercentile` throughout
  (`snrMomentumRidge.m`, `snrEstimateImpl.m` docs). Real-data
  `accelPenalty` range (previously 5-10) may need re-tuning against the
  new emission via `sweep_accelPenalty.m`.

## v0.3.0-beta — 2026-04-24

Substantial API stabilisation. Establishes consistent conventions throughout.
Save v1.0.0 for after real-world deployment validation.

### Public API

- `snrEstimate` — name-value input via `arguments` block; always returns a
  result table (even for scalar input); `resolvedParams` as 6th output
- `trimAnnotation` — name-value input; NaN sentinels replace -1 in
  percentile hierarchy
- `removeClicks` — unchanged
- `readTethysDetections` — new; converts Tethys Detections XML or struct
  to bsnr annotation array
- `writeTethysXml` — new; writes bsnr result table as Tethys-compatible
  Detections XML (no Nilus/server required)

### Method standardisation

- All `snr*.m` methods now return `[rmsSignal, rmsNoise, noiseVar, methodData]`
  where `methodData` is a consistent struct with `.method`, `.sigSlicePowers`,
  `.noiseSlicePowers`, plus method-specific fields
- `snrTimeDomain`: removed unused `nfft`/`nOverlap` inputs (time-domain by design)
- `snrQuantiles`: removed `noiseAudio` input (single-window method; no noise window)
- `applyCalibration` extracted to `private/applyCalibration.m` (was duplicated 5×)

### Architecture

- `processOne` removed — `processBatch` now handles n=1 and n>1 uniformly
- `processOne` renamed `processAnnotation` (internal loop body)
- `snrEstimateImpl` moved to `private/`; `snrEstimate.m` is a thin wrapper
- `sliceDataSig`/`sliceDataNoise` helpers removed (superseded by `methodData`)
- `applyParamDefaults` removed (superseded by `arguments` block)
- `resolveDisplayType` updated for flat `methodData` structure

### Tests

- 12 test files, all passing
- Quiet by default (`evalc` suppresses pass output); verbose mode on request
- Test order: unit tests first, integration tests last
- `test_tethys` — 8 tests covering read, write, round-trip, struct input

### Docs

- `docs/getting_started.md` — installation, first estimate, annotation format,
  Tethys workflow, method selection, batch processing, calibration, troubleshooting
- Design philosophy added to `README.md`, `bsnr.m`, `docs/index.html`
- `examples/tethys_example.xml` — bundled Tethys Detections XML for gallery demo

### Compatibility

- Struct input to `snrEstimate` still supported (backward compatible)
- `datenum` and `datetime` both accepted for `t0`/`tEnd`
