[![u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/oliversmith74928-oss/vibration-trend-20261129/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/oliversmith74928-oss/vibration-trend-20261129/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Classifies a vibration amplitude series into `sustained_rise`,
`step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`,
and estimates the onset time of a confirmed change.

## Approach

All work is done in log10 space, using only the Python standard library.

- **Inactive floor separation:** low floor readings are isolated by the
  largest log-gap in the value distribution, accepted only with
  supporting evidence (interleaving with active readings, or a huge
  ratio) and vetoed when the low cluster persists after the high one,
  so a genuine low baseline is never mistaken for floor.
- **Glitch filtering:** a reading that deviates from both neighbours is
  dropped from the trend, unless it belongs to a recurring operating
  level (then it is real, not a glitch).
- **Change scan:** split points are tested with the 85th percentile of
  the 20 readings before vs the 8 after. The upper quantile tracks the
  operating level, so daily/weekly cycles and recurring levels do not
  fake a rise; a robust scale test keeps the false-positive rate low.
- **Onset refinement:** the first crossing of a smoothed
  (trailing 2nd-highest of 5) level past 35% of the way from the pre
  level to the early post level, walked back to the first reading of
  the elevated run.
- **Confirmation:** follows the brief — at least 6 readings strictly
  before onset spanning 10 days and at least 7 at/after onset spanning
  14 days. A clear departure only at the very end with 2–5 elevated
  readings is rule C `insufficient_data`; brief transients and returns
  to an earlier high regime are `no_change`.
- **Shape:** a peak well above a mostly-recovered late level is a
  spike; a late level still clearly rising is a sustained rise;
  otherwise a step to a persistent plateau.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Dev examples: 8/8 with the provided checker.
