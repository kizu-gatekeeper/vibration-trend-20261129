# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/kizu-gatekeeper/vibration-trend-20261129/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/kizu-gatekeeper/vibration-trend-20261129/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

An entry for make.fun's [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty ($20 in USDC). It reads an irregularly sampled vibration series and classifies its trend — `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data` — and estimates the onset time of any change.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

For each `<id>.in` in the input directory (one JSON line with `timestamps` and `values`), it writes `<id>.out` with one JSON line, e.g. `{"label":"step_stable","onset_time":74.15}`. Python 3.13, standard library only, runs in well under the 1.2 s per-case cap even at 30,000 readings.

## Approach

All work is done in log10 amplitude space, where multiplicative changes become additive shifts.

1. **Active readings.** Inactive floor readings are split off by the largest gap in the sorted log-values, accepted only when the low/high clusters' time ranges overlap or the gap ratio is extreme (so a genuine step is never mistaken for a floor). Rules A/B then apply: fewer than 15 active readings, or an active span under 14 days, means `insufficient_data`.
2. **Robust envelopes.** A trailing 7-point median and centered/trailing 75th-percentile envelopes track the baseline while suppressing glitches, daily/weekly cycles, and heavy-tailed noise; a robust noise scale sets the detection threshold (floor 0.07 dex).
3. **Departure search.** A scan finds the first sustained crossing of the baseline plus a level-jump test (pre/post 15-day windows) that distinguishes a real level move from a change in the mix of recurring operating levels. A separate scan catches spikes, which require both elevation and recovery evidence.
4. **Classification.** A spike is recognised when the peak far exceeds the recovered late level; a rise is separated from a step by comparing the thirds of the post-onset level (a step flattens, a rise keeps climbing). Restart transients after long gaps and returns to an earlier high regime are rejected as departures.
5. **Drift check.** A steady climb from the very start of the series is drift, not a departure: the least-squares climb rate before the onset is compared with the rate after it, and the case is reclassified as `no_change` when the pre-onset rate already runs at most of the post-onset rate, the pre-onset climb over the whole pre window exceeds the detection threshold, and the post-onset window also climbs by more than the threshold (so a step's flat post-plateau, where a ratio of two near-zero rates would be meaningless, is exempt). A genuine rise or step has a flat baseline, so its pre-onset rate is ~0 and the check leaves it alone. This fixes pure linear drift of 0.002 dex/day and above being misclassified as `sustained_rise`/`step_stable`.
6. **Onset refinement.** Steps use a grid step-fit (SSE in log space), rises use the first sustained crossing of the trailing envelope above the pre-change level, spikes use the first mid-level crossing; the result is checked against the confirmation rules (≥6 pre-onset readings spanning ≥10 days, ≥7 post-onset readings spanning ≥14 days) or the case falls back to `insufficient_data`.

## Local score

**8/8** on the public examples, scored with the kit's house scorer (onsets within a day of the references in all change cases).
