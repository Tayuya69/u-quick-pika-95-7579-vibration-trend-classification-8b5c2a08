[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Tayuya69/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Tayuya69/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

A Python 3.13 standard-library-only classifier for irregularly sampled
vibration series. It reads a `.in` JSON line (`timestamps` / `values`) from
`MAKEFUN_INPUT_DIR` and writes `{"label", "onset_time"}` to the matching
`.out` file under `MAKEFUN_OUTPUT_DIR`.

## Method

Work in log-amplitude space, where ratios matter:

1. **Floor split** — a two-class split of the log values separates low
   inactive floor readings from active ones, guarded by time-interleaving
   and absolute-level evidence so a genuine low plateau is not mistaken
   for a floor.
2. **Deglitching** — isolated readings out of line with both neighbours
   are dropped (multi-reading elevations survive); glitches still count
   for the insufficient-data rules.
3. **Rules A / B** — fewer than 15 active readings, or an active span
   under 14 days, means `insufficient_data`.
4. **Change search** — 7-day block medians (cycles average out) are
   compared with a robust baseline; the first sustained departure is a
   candidate change, confirmed only with ≥6 pre-onset readings spanning
   ≥10 days and ≥7 post-onset readings spanning ≥14 days.
5. **Shape** — a recovered elevation is `spike_recovery`; a post-onset
   level that keeps climbing is `sustained_rise`; a settled higher level
   is `step_stable`. Onset is the kink between a flat pre-level and the
   post trend, found by least-squares search (a change inside a sampling
   gap lands at the gap midpoint).
6. **Rule C** — a late-only departure with 2–5 elevated tail readings
   inside 7 days is `insufficient_data`; decaying restart transients and
   returns to an earlier high regime are `no_change`.

## Verification

- 8/8 dev examples pass the kit's reference checker.
- Deterministic: repeated runs are byte-identical.
- 28/29 synthetic stress cases pass (labels + onset within 4 days),
  covering gaps, floor readings, glitches, restart transients, ramps,
  two-stage rises, rules A/B/C, cycles and heavy-tailed noise.
- A 30,000-element case runs in ~0.23 s (cap 1.2 s).

Bounty: https://make.fun/competitions/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08
