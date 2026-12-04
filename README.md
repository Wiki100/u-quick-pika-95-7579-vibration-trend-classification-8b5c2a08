# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Wiki100/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Wiki100/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A vibration-series classifier for the make.fun bounty
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).
One run of `main.py` (Python 3.13 stdlib only) reads a JSON line
(`timestamps`, `values`) and writes `{"label", "onset_time"}`.
Dev examples: 100/100. Synthetic stress tests (59 generated cases):
55/59 label+onset correct.

## Method

- **Floor removal.** Low inactive readings are found by the best Otsu
  split over log values, accepted only when the split is a genuine
  level change (large jump or a near-zero lower median, and a time
  prefix test that tolerates a few stray glitches).
- **Insufficient data (rules A/B).** Fewer than 15 active readings, or
  an active span under 14 days, is `insufficient_data`.
- **Change-point search.** Whole-series L1 search over flat-flat and
  anchored-line models; near-minimal splits are ranked and tried in
  order, each confirmed against the 6-pre / 7-post / 10-day / 14-day
  spans the rules require.
- **Labels.** A spike is a multi-reading elevation that returns to the
  earlier baseline (onset by walking back from the peak); a rise is a
  line fit that beats a flat fit, with onset from the first persistent
  crossing of a wide-window median above the pre level; otherwise a
  confirmed change is a `step_stable`.
- **Rule C.** A tail-only elevation (2–5 readings at the very end) is
  `insufficient_data`, not a change.
