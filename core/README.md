# Coordinate entry, slowing and stopping margins

From the repository root, run the following with Python 3.10 or later. Only the standard library is required.

```sh
python3 core/analyze.py --input data/trajectories.csv --output results/core
```

The command creates the output folder and replaces the seven named CSV files on each run. It accepts the pinned, rounded public trajectories. It checks the SHA-256 digest after normalizing line endings and removing any UTF-8 byte-order mark, then checks 32 approaches, 7,151 observations and a continuous 10 Hz grid starting at zero for each approach. All output is aggregate.

## Measurement rules

The first retained sample sets time zero. The first longitudinal position at or below 1,074 ft marks sampled entry. Linear entry interpolates between this sample and the preceding one. The data do not supply the preceding trigger bracket or signal phase. Entry before a cutoff is a strict time comparison.

The event search uses the speed record to choose an inclusive endpoint. The window ends at the earliest of the following indices.

- The first sample with speed below 3 mph and absolute speed derivative below 0.5 mph/s. The derivative uses a centered difference, or a one-sided difference at either endpoint.
- The latest running minimum after a drop of at least 5 mph from initial speed, if speed then remains at least 2 mph above the running minimum for six consecutive samples.
- The last recorded sample.

Each rule starts testing at index 11. Slowing equals minus the recorded acceleration in ft/s² multiplied by 15/22. At a candidate index, compute the median slowing of the previous R samples and add the contrast. The preceding sample must fail the criterion, and every sample from the candidate through index + m must pass it. Passing requires positive slowing at or above that fixed threshold. The first qualifying index marks the event. Confirmation occurs m samples later. After a confirmed run, searching resumes at the first sample past its end. After a short run, the next candidate starts one sample later. The window uses subsequent observations, so this is a retrospective measurement.

| Rule | R | Contrast (mph/s) | m | Persistence (s) |
|---|---:|---:|---:|---:|
| P | 11 | 0.50 | 5 | 0.5 |
| R7 | 7 | 0.50 | 5 | 0.5 |
| D075 | 11 | 0.75 | 5 | 0.5 |
| M8 | 11 | 0.50 | 8 | 0.8 |

For positive speed u (ft/s) and remaining distance d (ft) before entry, projected time to the stop line (TTSL) is d/u and required deceleration is u²/(2d). This is calculated demand. The input gives no calibrated braking capacity. A missing event stays unavailable.

## Output guide

| File | Rows | Interpretation |
|---|---:|---|
| `entry_counts.csv` | 2 | Sampled and interpolated counts before 12 and 13 seconds. Disagreements compare classifications within drivers. |
| `entry_order.csv` | 4 | Counts for each rule. Post includes a reading at or beyond first entry. |
| `event_timing.csv` | 4 | Times in seconds, counts of drivers with multiple qualifying episodes and absolute time shifts among drivers with events under both rules. |
| `summaries.csv` | 670 | Keyed by rule, cohort, comparison and metric. Includes states, paired changes, equal-duration contrasts and primary-to-alternative comparisons. |
| `table_vi.csv` | 27 | Primary rule. Panel A has initial and event summaries, including demand divided by standard gravity (9.80665 m/s²). Panel B uses 31 matched drivers. Panel C uses 29 pre-entry confirmations and reports **confirmation minus event** for every change. Read median, q1 and q3 for Panel C. |
| `extra_delay.csv` | 5 | Within-driver changes between the 0.5 and 0.8 s confirmations for the same 28 drivers. The code verifies that the event times coincide. |
| `sensitivity.csv` | 68 | Seventeen scenarios per rule. Full counts, paired medians and maximum pre-entry demands at the two readings. |

**Cohorts.** `all_initial` includes all 32 drivers. The `eligible_event` and `eligible_confirm` cohorts require the named pre-entry state under that rule. The `common_event` and `common_confirm` cohorts require it under every rule (31 and 28 drivers). The prior state is m samples before the event. Use `eligible_confirm` for the two adjacent equal-duration intervals. The comparison `post_minus_prior_change` subtracts each driver's prior-to-event change from their event-to-confirmation change. Primary-to-rule comparisons use the common cohort at that state.

**Signs and precision.** Distance used and TTSL loss are earlier minus later. Percentage loss divides by the earlier TTSL. Speed and demand changes are later minus earlier. For rule comparisons the primary rule provides the starting value. Panel C uses the signed convention above. Measurements use exact fractions of the input decimals. Counts of positive, negative and zero values precede rounding. Quartiles interpolate at (n − 1)p and sample standard deviations use n − 1. Decimal output retains extra digits for comparison.

**Sensitivity.** Shift both readings together by −1, 0 or +1 sample, crossed with illustrative distance offsets of −3, −1, 0, +1 and +3 ft. The remaining two scenarios move confirmation alone by one sample either way at zero offset. Positive offsets add remaining distance. Recompute entry after each offset and hold the detector fixed. An earlier reading tests alignment only. A grid tie counts a confirmation reading at the first sampled entry index, which may already be beyond the line.

## Checks against the original analysis

Both entry measures identify seven approaches before each cutoff. The primary rule finds 31 events, with 29 confirmations before entry and two after. Demand increases during confirmation for 19 of the 29, compared with 28 of 29 when both readings shift one sample earlier. The 28 drivers common to all four confirmation rules travel a median 10.9625 ft during the extra 0.3 s.

The public trajectories are rounded. Event availability, timing and order agree for all 128 driver–rule combinations. The counts and signs in the summary and sensitivity files agree with the original analysis. At three decimal places, 34 of 148 selected medians differ across the four rules. For example, the median primary speed at confirmation is 37.195 ft/s here and 37.194 ft/s in the paper. Rounding can have larger effects on demand very near the line.
