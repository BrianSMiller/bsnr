# Changelog

## Unreleased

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
