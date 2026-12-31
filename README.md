# Driver slowing under a deceptive red-light countdown

Research materials for *Cyber-Physical Deception in Connected Driving: Critical Reaction Windows and Safety Margin Collapse*.

A driver can start to slow before the stop line and cross it before a warning system has enough observations to confirm sustained slowing. This analysis measures speed, distance, projected time to the stop line and required deceleration at both moments. It compares the same approaches under four definitions of slowing.

## Reproduce the trajectory analysis

From the repository root, run the following command with Python 3.10 or later. The main analysis runs offline with the standard library and the included [rounded trajectories](data/README.md).

```sh
python3 reproduce.py
```

The command validates all 7,151 samples, recomputes seven aggregate tables and checks 780 rows against [the expected results](expected/). It writes the verified CSV files to `results/core/`. A repeat run replaces only those seven files. Run `python3 reproduce.py --check-only` for a temporary comparison, or `python3 -m unittest discover -s tests -v` for the boundary and consistency tests.

## Reading the results

All 32 drivers approached the same simulated intersection under a false countdown. The event is the first sample of an increase in slowing that persists. Confirmation is the last sample required by the rule. Entry is the first observation at or beyond the stop-line coordinate.

| Rule | Events before entry | Confirmed before entry | Confirmed after entry | No event |
|---|---:|---:|---:|---:|
| Primary, 0.5 s persistence | 31 | 29 | 2 | 1 |
| Shorter reference period | 32 | 30 | 2 | 0 |
| Higher slowing threshold | 32 | 30 | 2 | 0 |
| Longer persistence, 0.8 s | 31 | 28 | 3 | 1 |

Under the primary rule, all 29 drivers confirmed before entry lost projected time during confirmation. The deceleration required to stop rose for 19 and fell for 10. Requiring 0.8 s of persistence preserved the event times and moved one more confirmation past the line. The 28 drivers confirmed before entry under every rule traveled a median additional 11.0 ft between the two confirmations.

| Question | Outputs and manuscript locations |
|---|---|
| How often does the rule find slowing? | [Event timing](expected/event_timing.csv) and [entry order](expected/entry_order.csv) cover Table II and the event counts in Figs. 3 and 5. |
| How many drivers crossed before each nominal cutoff? | [Sampled and interpolated entry](expected/entry_counts.csv) covers the first-sample origin in Table IV. Crossing a coordinate alone leaves signal phase unverified. |
| What changed as the drivers slowed? | [Stopping indicators](expected/table_vi.csv) gives the three panels of Table VI. [Paired summaries](expected/summaries.csv) includes equal-duration comparisons and the common-driver cohorts for Figs. 5–6. |
| What does waiting longer cost? | [Extra delay](expected/extra_delay.csv) compares both confirmations for the same 28 drivers. |
| How sensitive are the results near the line? | [Position and timing shifts](expected/sensitivity.csv) covers 17 scenarios per rule. |

See [measurement definitions, units and sign conventions](core/README.md). The detection window depends on the completed speed record. The results describe the observed approaches. Testing a real-time warning would require prospective evaluation.

## Precision and scope

The included [trajectory file](data/README.md) comes from a related study of these approaches. This study uses a separate event definition and matched stopping comparisons. The original analyses used higher-precision simulator records. Timing, availability and order relative to entry agree across all 128 driver and rule combinations. Rounding changes 34 of 148 checked medians at three decimal places. For example, the median primary confirmation speed is 37.195 ft/s here and 37.194 ft/s in the paper. The expected tables use the included data.

The following analyses have separate environments and access requirements.

- [Conditional timing models](timing/README.md) use the included data. The module checks both likelihoods and supports fresh full-data fits and predictive checks. Original sampling records, leave-one-driver-out refits and the additional reparameterized fit are outside the package.
- [Early-entry reconstruction](label_model/README.md) supplies the Appendix B estimator, resampling procedure and diagnostic checks. Running it requires authorized access to separately held labels, fitted speed hinges and questionnaire inputs.
- The package excludes private survey responses, participant linkage files, original simulator logs and the archived exploratory survey fits. The public trajectory data support the coordinate-entry analysis independently of those records.

The [data credit and license](data/README.md) apply to the included trajectory file.
